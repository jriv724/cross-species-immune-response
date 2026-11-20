"""Stream staged raw RNA counts onto the species-native feature axis."""
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from .config import (
    AUDIT, BASE, CONDITIONS, FEATURE_MAPS, MAPPED_STUDIES, MASTER, MOUSE,
    MOUSE_CELLS, MOUSE_FIELDS, MOUSE_SPECIES, MOUSE_STUDY, SPECIES,
    STANDARD_STUDIES,
)
from .mouse import map_mouse_genes, verify_mouse_rows

def plan_features(staged, maps, output_dir=BASE):
    by_library = {
        path: frame.sort_values("feature_position")
        for path, frame in maps.groupby("h5ad_file", sort=False)
    }
    unknown = set(by_library) - set(staged["h5ad_file"])
    if unknown:
        raise ValueError(f"Saved maps refer to unknown libraries: {sorted(unknown)}")
    requires_map = staged["gse"].isin(MAPPED_STUDIES)
    missing = set(staged.loc[requires_map, "h5ad_file"]) - set(by_library)
    if missing:
        raise ValueError(f"Export the missing feature maps: {sorted(missing)}")

    plans, identities = {}, {}
    symbols = defaultdict(set)
    stored_entries = 0
    staged_libraries = (output_dir / "libraries").resolve()

    for row in staged.itertuples(index=False):
        path = (output_dir / row.h5ad_file).resolve()
        if not path.is_relative_to(staged_libraries) and path != MOUSE.resolve():
            raise ValueError(f"Unexpected staged library path: {path}")
        with h5py.File(path, "r") as source:
            var = ad.io.read_elem(source["var"])
            matrix = source["X"]
            if matrix.attrs.get("encoding-type") != "csr_matrix":
                raise ValueError(f"{path.name}: expected sparse CSR RNA counts in X")
            if tuple(matrix.attrs["shape"]) != (row.cells, len(var)):
                raise ValueError(f"{path.name}: staged metadata disagree with count shape")
            stored_entries += len(matrix["data"])

        if not var.index.is_unique:
            raise ValueError(f"{path.name}: duplicate staged feature names")
        prefix = SPECIES[row.species][0]
        pattern = prefix + r"\d+"
        original = var["gene_id_original"].astype("string").str.strip()
        native_ids = original.str.replace(r"\.\d+$", "", regex=True)

        if row.gse == MOUSE_STUDY:
            gene_ids, original_symbols = map_mouse_genes(var)
        elif row.h5ad_file in by_library:
            saved = by_library[row.h5ad_file]
            if (
                not np.array_equal(saved["feature_position"].to_numpy(), np.arange(len(var)))
                or not np.array_equal(saved["staged_var_name"].to_numpy(), var.index.to_numpy())
            ):
                raise ValueError(f"{path.name}: saved feature map is out of order or stale")
            gene_ids = pd.Series(saved["ensembl_id"].to_numpy(), index=var.index, dtype="string")
            gene_ids = gene_ids.mask(gene_ids.eq(""))
        else:
            gene_ids = native_ids.where(native_ids.str.fullmatch(pattern, na=False))

        mapped = gene_ids.dropna()
        if mapped.empty or not mapped.str.fullmatch(pattern).all() or mapped.duplicated().any():
            raise ValueError(f"{path.name}: empty, invalid, or duplicate mapped Ensembl IDs.")
        plans[row.library_id] = gene_ids.fillna("").to_numpy()
        identities.update(dict.fromkeys(mapped, row.species))
        if row.gse != MOUSE_STUDY:
            original_symbols = var.get("gene_symbol_original", pd.Series("", index=var.index))
        original_symbols = original_symbols.astype("string").str.strip().fillna("")
        for gene, symbol in zip(mapped, original_symbols.loc[mapped.index]):
            if symbol and not symbol.startswith(prefix):
                symbols[gene].add(symbol)

    # Keep the established native axis order, then add mouse-only extensions.
    mouse_ids = set(plans.get(MOUSE.stem, ())) - {""}
    standard_ids = set().union(*(set(ids) for key, ids in plans.items() if key != MOUSE.stem)) - {""}
    genes = pd.Index(sorted(standard_ids) + sorted(mouse_ids - standard_ids), name="feature_id")
    var = pd.DataFrame({
        "ensembl_id": genes.to_numpy(),
        "species": pd.Categorical([identities[g] for g in genes]),
        "gene_symbol": pd.Categorical([
            next(iter(symbols[g])) if len(symbols[g]) == 1 else None for g in genes
        ]),
    }, index=genes)
    mapping_indices = {
        library_id: genes.get_indexer(ids).astype(np.int32) for library_id, ids in plans.items()
    }
    present = [indices[indices >= 0] for indices in mapping_indices.values()]
    present_rows = np.concatenate(present)
    present_cols = np.repeat(np.arange(len(present), dtype=np.int32), [len(i) for i in present])
    availability = sparse.csr_matrix(
        (np.ones(len(present_rows), dtype=bool), (present_rows, present_cols)),
        shape=(len(genes), len(present)),
    )
    return var, mapping_indices, availability, stored_entries
def append_csr(matrix, block):
    nnz = len(matrix["data"])
    for name, values in (("data", block.data), ("indices", block.indices)):
        dataset = matrix[name]
        dataset.resize((nnz + block.nnz,))
        dataset[nnz:] = values
    ptr = matrix["indptr"]
    n_pointers = len(ptr)
    ptr.resize((n_pointers + block.shape[0],))
    ptr[n_pointers:] = block.indptr[1:].astype(np.int64) + nnz

def stream_library(source, remap, n_genes, destination, row_chunk):
    matrix = source["X"]
    if matrix.attrs.get("encoding-type") != "csr_matrix":
        raise ValueError(f"{source.filename}: expected sparse CSR counts in X")
    n_cells, n_features = matrix.attrs["shape"]
    ptr = matrix["indptr"][:].astype(np.int64)
    if (
        len(remap) != n_features or len(ptr) != n_cells + 1 or ptr[0] != 0
        or (np.diff(ptr) < 0).any() or ptr[-1] != len(matrix["data"])
        or ptr[-1] != len(matrix["indices"])
    ):
        raise ValueError(f"{source.filename}: inconsistent CSR shape or buffers")

    raw_umis = np.empty(n_cells, dtype=np.int64)
    mapped_umis = np.empty(n_cells, dtype=np.int64)
    mapped_genes = np.empty(n_cells, dtype=np.int32)

    for start in range(0, n_cells, row_chunk):
        stop = min(start + row_chunk, n_cells)
        first, last = ptr[start], ptr[stop]
        values = matrix["data"][first:last]
        native_columns = matrix["indices"][first:last]
        if (
            values.dtype.kind not in "iuf" or not np.isfinite(values).all()
            or (values < 0).any() or (values >= 2**31).any()
            or (values.dtype.kind == "f" and (values != np.floor(values)).any())
            or (native_columns < 0).any() or (native_columns >= n_features).any()
        ):
            raise ValueError(f"{source.filename}: invalid raw count or feature index")
        local_ptr = ptr[start:stop + 1] - first
        totals = np.empty(len(values) + 1, dtype=np.int64)
        totals[0] = 0
        np.cumsum(values, dtype=np.int64, out=totals[1:])
        raw_umis[start:stop] = np.diff(totals[local_ptr])
        del totals

        columns = remap[native_columns]
        kept_sum = values[columns >= 0].sum(dtype=np.int64)
        excluded = columns < 0
        columns[excluded] = 0
        values = values.astype(np.int32, copy=False)
        values[excluded] = 0
        block = sparse.csr_matrix((values, columns, local_ptr), shape=(stop - start, n_genes))
        block.eliminate_zeros()
        block.sum_duplicates()
        if block.data.sum(dtype=np.int64) != kept_sum:
            raise ValueError(f"{source.filename}: count overflow during CSR canonicalization")
        mapped_umis[start:stop] = np.asarray(block.sum(axis=1, dtype=np.int64)).ravel()
        mapped_genes[start:stop] = np.diff(block.indptr)
        append_csr(destination, block)

    return raw_umis, mapped_umis, mapped_genes

def normalize_metadata(obs, row):
    if len(obs) != row.cells or not obs.index.is_unique:
        raise ValueError(f"{row.library_id}: unexpected number of cells or duplicate cell IDs")
    for field in ("gse", "species"):
        if not obs[field].eq(getattr(row, field)).fillna(False).all():
            raise ValueError(f"{row.library_id}: staged {field} disagrees with the audit")

    if row.gse == MOUSE_STUDY:
        obs = obs.loc[:, obs.columns.intersection(MOUSE_FIELDS)].copy()
    obs["library_id"] = row.library_id
    condition = obs["condition"].astype("string").str.strip().str.casefold()
    obs["condition"] = condition.mask(condition.eq("")).fillna("unassigned")
    if not obs["condition"].isin(CONDITIONS).all():
        raise ValueError(f"{row.library_id}: unexpected condition label.")
    for field in ("donor_id", "batch"):
        if field in obs:
            values = obs[field].astype("string").str.strip()
            obs[field.removesuffix("_id") + "_key"] = row.gse + ":" + values.mask(values.eq(""))
    obs.index = obs.index.rename("cell_id")
    return obs

def assemble_master(staged, gene_axis, features_by_library, present, path, row_chunk=1024, output_dir=BASE):
    path.parent.mkdir(parents=True, exist_ok=True)
    summaries = []
    obs_frames = []
    with TemporaryDirectory(dir=path.parent, prefix="harmonization-") as tmp:
        draft = Path(tmp) / path.name
        seed = ad.AnnData(
            X=sparse.csr_matrix((0, len(gene_axis)), dtype=np.int32),
            var=gene_axis,
            varm={"feature_present_by_library": present},
            uns={
                "feature_library_order": staged["library_id"].to_numpy(dtype=str),
                "counts_source": "Staged raw RNA counts, mapped to species-native Ensembl IDs",
                "feature_map_source": "feature_maps.tsv.gz",
            },
        )
        with ad.settings.override(allow_write_nullable_strings=True):
            seed.write_h5ad(draft, compression="lzf")

        with h5py.File(draft, "r+") as handle:
            matrix = handle["X"]
            for name, dtype in (("data", "i4"), ("indices", "i4"), ("indptr", "i8")):
                del matrix[name]
                matrix.create_dataset(
                    name, shape=(1 if name == "indptr" else 0,), maxshape=(None,),
                    chunks=(262144,), dtype=dtype, compression="lzf",
                )
            matrix["indptr"][0] = 0
            for row in staged.itertuples(index=False):
                remap = features_by_library[row.library_id]
                with h5py.File(output_dir / row.h5ad_file, "r") as source:
                    obs = normalize_metadata(ad.io.read_elem(source["obs"]), row)
                    raw_umis, retained_umis, retained_genes = stream_library(
                        source, remap, len(gene_axis), matrix, row_chunk
                    )
                obs["n_counts_original"] = raw_umis
                obs["n_counts_mapped"] = retained_umis
                obs["n_genes_mapped"] = retained_genes
                obs["has_mapped_expression"] = retained_genes > 0
                obs_frames.append(obs)
                raw_total = int(raw_umis.sum())
                mapped_total = int(retained_umis.sum())
                summaries.append({
                    "library_id": row.library_id, "gse": row.gse, "species": row.species,
                    "cells": len(obs), "source_features": len(remap),
                    "mapped_features": int((remap >= 0).sum()),
                    "zero_mapped_cells": int((retained_genes == 0).sum()),
                    "original_umis": raw_total, "mapped_umis": mapped_total,
                    "umi_retained_pct": 100 * mapped_total / raw_total if raw_total else np.nan,
                })
                if len(summaries) % 20 == 0 or len(summaries) == len(staged):
                    print(f"Streamed {len(summaries):,}/{len(staged):,} libraries", flush=True)

            obs = pd.concat(obs_frames, sort=False)
            obs_frames.clear()
            if (
                not obs.index.is_unique
                or len(obs) != int(staged["cells"].sum())
                or len(matrix["indptr"]) != len(obs) + 1
                or matrix["indptr"][-1] != len(matrix["data"])
                or len(matrix["data"]) != len(matrix["indices"])
            ):
                raise ValueError("Combined cell IDs, dimensions or sparse buffers failed validation.")
            matrix.attrs["shape"] = (len(obs), len(gene_axis))
            for field in obs:
                if not pd.api.types.is_numeric_dtype(obs[field].dtype):
                    obs[field] = pd.Categorical(obs[field].astype("string"))
            qc = pd.DataFrame(summaries).set_index("library_id")
            del handle["obs"]
            with ad.settings.override(allow_write_nullable_strings=True):
                ad.io.write_elem(handle, "obs", obs, dataset_kwargs={"compression": "lzf"})
                ad.io.write_elem(handle["uns"], "library_mapping_qc", qc)

        expected_counts = obs["n_counts_mapped"].head(8).to_numpy()
        del obs
        check = ad.read_h5ad(draft, backed="r")
        try:
            if check.shape != (int(staged["cells"].sum()), len(gene_axis)):
                raise ValueError("Final H5AD dimensions did not match the staged audit.")
            from .metadata import validate_axes

            validate_axes(check)
            sample = np.asarray(check.X[:len(expected_counts)].sum(axis=1)).ravel()
            if not np.array_equal(sample, expected_counts):
                raise ValueError("Final H5AD readback UMI totals did not match.")
        finally:
            check.file.close()

        path.hardlink_to(draft)
    return qc


def check_feature_plan(adata, var, availability, order):
    """Compare the on-disk mask with the feature mapping for every library."""
    feature_idx = var.index.get_indexer(adata.var_names)
    library_idx = pd.Index(order).get_indexer(adata.uns["feature_library_order"])
    if (len(feature_idx) != len(var) or len(library_idx) != len(order)
            or (feature_idx < 0).any() or (library_idx < 0).any()
            or (adata.varm["feature_present_by_library"]
                != availability[feature_idx, :][:, library_idx]).nnz):
        raise ValueError("Stored feature mask disagrees with the ordered staged feature maps")


def load_staging():
    from .metadata import read_obs

    staged = pd.read_csv(AUDIT, sep="\t")
    mouse_input = str(MOUSE.relative_to(BASE))
    mouse_rows = staged.loc[staged["gse"].eq(MOUSE_STUDY)]
    staged = staged.loc[staged["gse"].ne(MOUSE_STUDY)].copy()
    if set(staged["gse"]) != STANDARD_STUDIES:
        raise ValueError("Run staging for the seven standard GEO studies")
    mouse_obs = read_obs(MOUSE)
    if len(mouse_obs) != MOUSE_CELLS:
        raise ValueError("Unexpected Mouse Immune Dictionary cell count")
    if not mouse_rows.empty and (
            len(mouse_rows) != 1 or mouse_rows.iloc[0]["cells"] != len(mouse_obs)
            or mouse_rows.iloc[0]["h5ad_file"] != mouse_input
            or mouse_rows.iloc[0]["species"] != MOUSE_SPECIES):
        raise ValueError("The mouse staging audit disagrees with the masked count file")
    staged["library_id"] = staged["h5ad_file"].map(lambda path: Path(path).stem)
    staged = staged.sort_values(["species", "gse", "library_id"]).reset_index(drop=True)
    # Historical audits omit this row because GSE202186 was appended later.
    staged.loc[len(staged), ["gse", "species", "cells", "h5ad_file", "library_id"]] = [
        MOUSE_STUDY, MOUSE_SPECIES, MOUSE_CELLS, mouse_input, MOUSE.stem,
    ]
    staged["cells"] = staged["cells"].astype(int)
    if not staged["library_id"].is_unique:
        raise ValueError("Duplicate staged library IDs")
    maps = pd.read_csv(FEATURE_MAPS, sep="\t", keep_default_na=False)
    return staged, maps, mouse_obs


def run(path=MASTER):
    from .metadata import validate_axes, verify_blinded

    staged, maps, mouse_obs = load_staging()
    var, remaps, availability, _ = plan_features(staged, maps)
    if path.exists():
        check = ad.read_h5ad(path, backed="r")
        try:
            qc = validate_axes(check)
            verify_blinded(check.obs)
            verify_mouse_rows(check.obs, mouse_obs)
            if not np.array_equal(qc.loc[staged["library_id"], "cells"], staged["cells"]):
                raise ValueError("Existing master library counts differ from staging")
            check_feature_plan(check, var, availability, staged["library_id"])
            if len(check.obs) != staged["cells"].sum():
                raise ValueError("Existing master differs from staging. Use a new --master path.")
            print(f"Verified existing master {path} with {check.n_obs:,} cells")
        finally:
            check.file.close()
        return path

    verify_blinded(mouse_obs)
    assemble_master(staged, var, remaps, availability, path)
    print(f"Saved {path}")
    return path
