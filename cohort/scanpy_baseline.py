"""Run the full-cohort shared-ortholog Scanpy baseline."""
import fcntl
from hashlib import sha256
from importlib.util import find_spec
from io import StringIO
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from urllib.parse import urlencode
from urllib.request import urlopen

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import IncrementalPCA
from threadpoolctl import threadpool_limits

from .config import LEGACY_SCANPY, MASTER, ORTHOLOG_CACHE, SPECIES

BIOMART = "https://sep2025.archive.ensembl.org/biomart/martservice"

SEED = 42
N_PCS = 50
BATCH_SIZE = 512
NORMALIZE_TO = 10_000
N_NEIGHBORS = 15
LEIDEN_RESOLUTION = 1.0
N_THREADS = 4

SPECIES_TO_GENE = {species: gene for species, (_, gene) in SPECIES.items()}


def source_signature(source):
    stat = source.stat()
    return f"{source.name}:{stat.st_size}:{stat.st_mtime_ns}"


def checkpoint_status(target, signature=None):
    if not target.exists():
        return None
    with h5py.File(target, "r") as handle:
        key = "uns/scanpy_master"
        if key not in handle:
            raise ValueError(f"Missing Scanpy checkpoint metadata in {target}")
        state = handle[key]
        if signature is not None and state["source_signature"].asstr()[()] != signature:
            raise ValueError(f"Checkpoint source mismatch in {target}")
        stage = state["stage"].asstr()[()]
        n_obs = int(handle["X"].attrs["shape"][0])
        if (stage not in {"pca", "complete"}
                or handle["obsm/X_pca"].shape != (n_obs, N_PCS)
                or handle["obs/scanpy_eligible"].shape != (n_obs,)):
            raise ValueError(f"Invalid PCA checkpoint in {target}")
        if stage == "complete" and (
                handle["obsm/X_umap"].shape != (n_obs, 2)
                or any(tuple(handle[f"obsp/{key}"].attrs["shape"]) != (n_obs, n_obs)
                       for key in ("connectivities", "distances"))
                or "leiden" not in handle["obs"]):
            raise ValueError(f"Incomplete graph checkpoint in {target}")
        return stage


def select_checkpoint(source, legacy=LEGACY_SCANPY):
    signature = source_signature(source)
    digest = sha256(f"{source.resolve()}:{signature}".encode()).hexdigest()[:16]
    target = source.with_name(f"{source.stem}.scanpy-{digest}.h5ad")
    if target.exists():
        return target, checkpoint_status(target, signature)
    if legacy.exists():
        with h5py.File(legacy, "r") as handle:
            key = "uns/scanpy_master/source_signature"
            matches = key in handle and handle[key].asstr()[()] == signature
        if matches:
            return legacy, checkpoint_status(legacy, signature)
    return target, None


def write_obs_field(handle, name, values):
    obs = handle["obs"]
    order = [entry.decode() if isinstance(entry, bytes) else entry
             for entry in obs.attrs["column-order"]]
    ad.io.write_elem(obs, name, values)
    if name not in order:
        order.append(name)
        obs.attrs["column-order"] = np.asarray(order, dtype=h5py.string_dtype())
def fetch_ortholog_pairs(mart_species):
    attrs = ["ensembl_gene_id", f"{mart_species}_homolog_ensembl_gene",
             f"{mart_species}_homolog_orthology_type"]
    attr_xml = "".join(f'<Attribute name="{attr}"/>' for attr in attrs)
    query = (
        '<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>'
        '<Query virtualSchemaName="default" formatter="TSV" header="0" '
        'uniqueRows="1" completionStamp="1" datasetConfigVersion="0.6">'
        f'<Dataset name="hsapiens_gene_ensembl" interface="default">{attr_xml}</Dataset></Query>'
    )
    with urlopen(BIOMART + "?" + urlencode({"query": query}), timeout=90) as response:
        lines = response.read().decode("utf-8").strip().splitlines()
    if not lines or lines[-1].strip() != "[success]":
        raise RuntimeError(f"BioMart did not complete the query for {mart_species}.")

    pairs = pd.read_csv(
        StringIO("\n".join(lines[:-1])), sep="\t", header=None,
        names=["human", mart_species, "type"], dtype=str,
    )
    return pairs.loc[
        pairs["type"].eq("ortholog_one2one"), ["human", mart_species]
    ].dropna().drop_duplicates()

def get_orthologs():
    if ORTHOLOG_CACHE.is_file():
        orthologs = pd.read_csv(ORTHOLOG_CACHE, sep="\t", dtype=str)
    else:
        orthologs = fetch_ortholog_pairs("mmusculus").merge(
            fetch_ortholog_pairs("mmulatta"), on="human", validate="one_to_one",
        )
        ORTHOLOG_CACHE.parent.mkdir(parents=True, exist_ok=True)
        temporary = ORTHOLOG_CACHE.with_suffix(".tmp")
        orthologs.to_csv(temporary, sep="\t", index=False)
        temporary.replace(ORTHOLOG_CACHE)

    orthologs = orthologs[list(SPECIES_TO_GENE.values())]
    if (orthologs.empty or orthologs.isna().any().any()
            or any(not orthologs[c].is_unique for c in orthologs)):
        raise ValueError("The ortholog table must have a unique nonmissing ID in each species.")
    return orthologs.sort_values("human").reset_index(drop=True)

def full_cohort_features(adata, orthologs):
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("The joined H5AD needs unique cell IDs and native gene IDs.")
    if adata.obs[["species", "library_id"]].isna().any().any():
        raise ValueError("Some cells are missing species or library IDs.")
    rows_by_species = adata.obs.groupby("species", observed=True).indices
    if set(rows_by_species) != set(SPECIES_TO_GENE):
        raise ValueError("The input species do not match the ortholog table.")

    library_order = pd.Index(adata.uns["feature_library_order"])
    availability = adata.varm["feature_present_by_library"]
    if not library_order.is_unique or availability.shape != (adata.n_vars, len(library_order)):
        raise ValueError("The feature mask and library order disagree.")
    keep = np.ones(len(orthologs), dtype=bool)
    for species, gene_column in SPECIES_TO_GENE.items():
        rows = rows_by_species[species]
        libraries = adata.obs["library_id"].iloc[rows].unique()
        library_idx = library_order.get_indexer(libraries)
        if (library_idx < 0).any():
            raise ValueError(f"{species}: library ID missing from the feature mask.")

        gene_idx = adata.var_names.get_indexer(orthologs[gene_column])
        found = gene_idx >= 0
        measured = np.zeros(len(orthologs), dtype=bool)
        coverage = availability[gene_idx[found], :][:, library_idx]
        measured[found] = np.asarray(coverage.sum(axis=1)).ravel() == len(library_idx)
        keep &= measured
        print(f"{species}: {len(rows):,} cells in {len(libraries):,} libraries; "
              f"{measured.sum():,} triplets measured in all those libraries")

    shared = orthologs.loc[keep].reset_index(drop=True)
    if len(shared) <= N_PCS:
        raise ValueError(f"Only {len(shared):,} all-library orthologs passed coverage.")
    return shared, rows_by_species
def fit_full_pca(adata, shared, rows_by_species):
    import scanpy as sc

    if BATCH_SIZE < N_PCS:
        raise ValueError("BATCH_SIZE must be at least N_PCS.")
    backed = adata.X
    col_indices = {
        species: adata.var_names.get_indexer(shared[gene])
        for species, gene in SPECIES_TO_GENE.items()
    }
    batches = [
        (species, rows[start:start + BATCH_SIZE])
        for species, rows in rows_by_species.items()
        for start in range(0, len(rows), BATCH_SIZE)
    ]
    np.random.default_rng(SEED).shuffle(batches)

    def normalized_batch(species, rows):
        contiguous = rows[-1] - rows[0] + 1 == len(rows)
        selector = slice(rows[0], rows[-1] + 1) if contiguous else rows
        counts = sparse.csr_matrix(backed[selector, :][:, col_indices[species]], dtype=np.float32)
        if not np.isfinite(counts.data).all() or (counts.data < 0).any():
            raise ValueError(f"Nonfinite or negative counts for {species}, starting at row {rows[0]}.")
        valid = np.asarray(counts.sum(axis=1)).ravel() > 0
        block = counts if valid.all() else counts[valid]
        if block.shape[0]:
            batch = ad.AnnData(X=block)
            sc.pp.normalize_total(batch, target_sum=NORMALIZE_TO)
            sc.pp.log1p(batch)
            block = batch.X
        return rows[valid], block

    model = IncrementalPCA(n_components=N_PCS)
    eligible = np.zeros(adata.n_obs, dtype=bool)
    pending, n_pending = [], 0

    with threadpool_limits(limits=N_THREADS, user_api="blas"):
        for i, (species, rows) in enumerate(batches, 1):
            valid_rows, block = normalized_batch(species, rows)
            eligible[valid_rows] = True
            if block.shape[0]:
                pending.append(block)
                n_pending += block.shape[0]
            # Hold N_PCS rows back so the last partial_fit can never be too short.
            if n_pending >= BATCH_SIZE + N_PCS:
                pending_csr = sparse.vstack(pending, format="csr")
                model.partial_fit(pending_csr[:-N_PCS].toarray())
                pending = [pending_csr[-N_PCS:]]
                n_pending = N_PCS
            if i % 500 == 0 or i == len(batches):
                print(f"Fitting PCA · {i:,}/{len(batches):,} batches", flush=True)

        if n_pending < N_PCS:
            raise ValueError("Too few PCA-eligible cells.")
        model.partial_fit(sparse.vstack(pending, format="csr").toarray())
        if model.n_samples_seen_ != eligible.sum():
            raise RuntimeError("PCA fit count does not match the eligibility mask.")

        scores = np.full((adata.n_obs, N_PCS), np.nan, dtype=np.float32)
        loadings = model.components_.T.astype(np.float32)
        offset = (model.mean_ @ model.components_.T).astype(np.float32)
        for i, (species, rows) in enumerate(batches, 1):
            valid_rows, block = normalized_batch(species, rows)
            projected = block @ loadings - offset
            if not np.array_equal(valid_rows, rows[eligible[rows]]) or not np.isfinite(projected).all():
                raise ValueError("PCA projection failed the eligibility or finite-value check.")
            scores[valid_rows] = projected
            if i % 500 == 0 or i == len(batches):
                print(f"Projecting PCA · {i:,}/{len(batches):,} batches", flush=True)

    return scores, eligible, model

def build_pca_checkpoint(source, target, signature):
    if checkpoint_status(target, signature) is not None:
        print(f"Reusing {target}")
        return

    source_size = source.stat().st_size
    if shutil.disk_usage(target.parent).free < source_size:
        raise OSError("Free disk space is smaller than the joined H5AD copy.")

    orthologs = get_orthologs()
    adata = ad.read_h5ad(source, backed="r")
    try:
        shared, rows_by_species = full_cohort_features(adata, orthologs)
        print(f"PCA input: {adata.n_obs:,} cells, {len(shared):,} shared orthologs")
        scores, eligible, model = fit_full_pca(adata, shared, rows_by_species)
        n_obs = adata.n_obs
    finally:
        adata.file.close()
    if source_signature(source) != signature:
        raise RuntimeError("The joined source changed during the run.")

    provenance = {
        "stage": "pca",
        "source_signature": signature,
        "pca_method": "IncrementalPCA",
        "random_seed": SEED,
        "batch_size": BATCH_SIZE,
        "normalize_to": NORMALIZE_TO,
        "ensembl_release": "115",
        "pca_fit_cells": int(eligible.sum()),
        "ortholog_ids_in_pca_order": {
            column: shared[column].to_numpy(dtype=str) for column in shared
        },
        "loadings": model.components_.T.astype(np.float32),
        "mean": model.mean_,
    }
    with TemporaryDirectory(dir=target.parent) as temp:
        draft = Path(temp) / target.name
        shutil.copyfile(source, draft)
        with h5py.File(draft, "r+") as handle:
            write_obs_field(handle, "scanpy_eligible", eligible)
            ad.io.write_elem(handle["obsm"], "X_pca", scores, dataset_kwargs={"compression": "lzf"})
            ad.io.write_elem(handle["uns"], "pca", {
                "variance": model.explained_variance_,
                "variance_ratio": model.explained_variance_ratio_,
                "params": {"zero_center": True},
            })
            ad.io.write_elem(handle["uns"], "scanpy_master", provenance)
            if handle["obsm/X_pca"].shape != (n_obs, N_PCS):
                raise RuntimeError("Saved PCA dimensions do not match the source.")
        if source_signature(source) != signature:
            raise RuntimeError("The source changed while copying the PCA checkpoint.")
        target.hardlink_to(draft)
    print(f"Saved PCA checkpoint · {eligible.sum():,}/{n_obs:,} cells eligible · {target}")
def add_full_graph(target, signature):
    import scanpy as sc

    stage = checkpoint_status(target, signature)
    if stage is None:
        raise FileNotFoundError("Run the full-cohort PCA cell first.")
    if stage == "complete":
        print(f"Scanpy master is complete · {target}")
        return

    missing = [name for name in ("pynndescent", "igraph") if find_spec(name) is None]
    if missing:
        raise ModuleNotFoundError(f"Missing graph dependencies: {', '.join(missing)}")

    with h5py.File(target, "r") as handle:
        obs = handle["obs"]
        cell_ids = pd.Index(ad.io.read_elem(obs[obs.attrs["_index"]]))
        eligible = handle["obs/scanpy_eligible"][:]
        scores = handle["obsm/X_pca"][:]
    rows = np.flatnonzero(eligible)
    n_obs = len(cell_ids)
    if len(rows) <= N_NEIGHBORS:
        raise ValueError("The cohort needs more eligible cells than N_NEIGHBORS.")

    work = ad.AnnData(obs=pd.DataFrame(index=cell_ids[rows]))
    work.obsm["X_pca"] = scores if eligible.all() else scores[rows]
    del scores

    from pynndescent import PyNNDescentTransformer

    class CSRNeighborTransformer(PyNNDescentTransformer):
        def fit_transform(self, X, y=None, **fit_params):
            self.fit(X, y, **fit_params)
            indices, distances = self.index_.neighbor_graph
            n_cells, k = X.shape[0], self.n_neighbors
            columns = np.empty((n_cells, k), dtype=np.int32)
            weights = np.zeros((n_cells, k), dtype=np.float32)

            # Scanpy needs a CSR matrix with k sorted entries and self first.
            # Build it in chunks to avoid making a full-sized sorting array.
            for start in range(0, n_cells, 16_384):
                stop = min(start + 16_384, n_cells)
                rows = np.arange(start, stop)
                candidates = indices[start:stop]
                costs = distances[start:stop]
                other = (candidates >= 0) & (candidates != rows[:, None])
                order = np.argsort(np.where(other, costs, np.inf), axis=1, kind="stable")[:, :k - 1]
                if not np.take_along_axis(other, order, axis=1).all():
                    raise ValueError("Neighbor search returned too few valid neighbors.")
                columns[start:stop, 0] = rows
                columns[start:stop, 1:] = np.take_along_axis(candidates, order, axis=1)
                weights[start:stop, 1:] = np.take_along_axis(costs, order, axis=1)

            indptr = np.arange(n_cells + 1, dtype=np.int64) * k
            return sparse.csr_matrix(
                (weights.ravel(), columns.ravel(), indptr), shape=(n_cells, n_cells),
            )

    transformer = CSRNeighborTransformer(
        n_neighbors=N_NEIGHBORS, metric="euclidean", random_state=SEED, n_jobs=N_THREADS,
    )
    previous_jobs = sc.settings.n_jobs
    try:
        sc.settings.n_jobs = N_THREADS
        with threadpool_limits(limits=N_THREADS, user_api="blas"):
            print(f"Building neighbors for {len(rows):,} cells", flush=True)
            sc.pp.neighbors(work, n_neighbors=N_NEIGHBORS, use_rep="X_pca",
                            transformer=transformer, random_state=SEED)
            print("Running UMAP", flush=True)
            sc.tl.umap(work, init_pos="random", random_state=SEED)
            print("Running Leiden", flush=True)
            sc.tl.leiden(work, resolution=LEIDEN_RESOLUTION, flavor="igraph",
                         directed=False, n_iterations=2, random_state=SEED, key_added="leiden")
    finally:
        sc.settings.n_jobs = previous_jobs

    if not np.isfinite(work.obsm["X_umap"]).all():
        raise ValueError("UMAP produced nonfinite coordinates for eligible cells.")
    umap = np.full((n_obs, 2), np.nan, dtype=np.float32)
    umap[rows] = work.obsm["X_umap"]
    labels = work.obs["leiden"].reindex(cell_ids).array

    def align_graph(graph):
        graph = sparse.csr_matrix(graph)
        if len(rows) == n_obs:
            return graph
        # Reindex edges and insert empty rows for ineligible cells in CSR form.
        row_counts = np.zeros(n_obs, dtype=graph.indptr.dtype)
        row_counts[rows] = np.diff(graph.indptr)
        indptr = np.zeros(n_obs + 1, dtype=graph.indptr.dtype)
        np.cumsum(row_counts, out=indptr[1:])
        indices = rows[graph.indices].astype(graph.indices.dtype, copy=False)
        return sparse.csr_matrix((graph.data, indices, indptr), shape=(n_obs, n_obs))

    with h5py.File(target, "r+") as handle:
        # Remove artifacts left by an interrupted graph write while retaining PCA.
        for group, keys in {
            "obsm": ("X_umap",), "obsp": ("distances", "connectivities"),
            "uns": ("neighbors", "umap", "leiden"), "obs": ("leiden",),
        }.items():
            for key in keys:
                if key in handle[group]:
                    del handle[group][key]
        write_obs_field(handle, "leiden", labels)
        ad.io.write_elem(handle["obsm"], "X_umap", umap, dataset_kwargs={"compression": "lzf"})
        for key in ("distances", "connectivities"):
            ad.io.write_elem(handle["obsp"], key, align_graph(work.obsp[key]),
                             dataset_kwargs={"compression": "lzf"})
            if tuple(handle["obsp"][key].attrs["shape"]) != (n_obs, n_obs):
                raise RuntimeError(f"Saved {key} graph has the wrong shape.")
        for key in ("neighbors", "umap", "leiden"):
            ad.io.write_elem(handle["uns"], key, dict(work.uns[key]))
        handle.flush()
        ad.io.write_elem(handle["uns/scanpy_master"], "stage", "complete")
    print(f"Saved Scanpy master · {n_obs:,} cells · {target}")


def run(source=MASTER, *, pca_only=False, inspect=False):
    signature = source_signature(source)
    target, stage = select_checkpoint(source)
    print(f"{target} · {stage or 'pending'}")
    if inspect:
        adata = ad.read_h5ad(source, backed="r")
        try:
            shared, _ = full_cohort_features(adata, get_orthologs())
            print(f"PCA input: {adata.n_obs:,} cells, {len(shared):,} shared orthologs")
        finally:
            adata.file.close()
        return stage
    with target.with_suffix(".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if source_signature(source) != signature:
            raise RuntimeError("The source changed during checkpoint selection.")
        build_pca_checkpoint(source, target, signature)
        if not pca_only:
            add_full_graph(target, signature)
        return checkpoint_status(target, signature)
