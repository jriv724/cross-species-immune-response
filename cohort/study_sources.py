"""Stage libraries whose GSM records directly identify expression matrices."""
import gzip
import re

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io, sparse


def use_int32_counts(matrix, gsm):
    # Check stored values in chunks, then cast the sparse data buffer only.
    values = matrix.data

    if values.dtype == np.int32:
        if values.size and values.min() < 0:
            raise ValueError(f"{gsm}: negative raw counts")
        return

    is_float = np.issubdtype(values.dtype, np.floating)
    for start in range(0, values.size, 1_000_000):
        block = values[start:start + 1_000_000]
        if (
            not np.isfinite(block).all()
            or (block < 0).any()
            or (block >= 2**31).any()
            or (is_float and (block != np.floor(block)).any())
        ):
            raise ValueError(f"{gsm}: expected nonnegative integer counts within int32 range")

    matrix.data = values.astype(np.int32, copy=False)


def read_expression(gse, gsm, path):
    # Read one library, preserving native feature IDs and symbols.
    if gse in {"GSE218199", "GSE306664"}:
        import scanpy as sc

        sample = sc.read_10x_h5(path, gex_only=True)
        if not sparse.issparse(sample.X):
            raise TypeError(f"{gsm}: expected sparse counts")

        sample.X = sample.X.tocsr()
        use_int32_counts(sample.X, gsm)
        gene_ids = pd.Index(sample.var["gene_ids"].astype(str))
        symbols = sample.var_names.to_numpy()
        return sample, gene_ids, symbols

    # Matrix Market files store features × barcodes.
    prefix = path.name.removesuffix("_matrix.mtx.gz")
    features = pd.read_csv(
        path.with_name(f"{prefix}_features.tsv.gz"),
        sep="\t", header=None, dtype=str, keep_default_na=False,
    )
    barcodes = pd.read_csv(
        path.with_name(f"{prefix}_barcodes.tsv.gz"),
        sep="\t", header=None, dtype=str, keep_default_na=False,
    )[0]

    with gzip.open(path, "rb") as handle:
        counts = io.mmread(handle)

    if counts.shape != (len(features), len(barcodes)):
        raise ValueError(f"{gsm}: matrix dimensions disagree with barcode or feature files")

    # Cast before creating CSR to reduce peak memory during conversion.
    use_int32_counts(counts, gsm)
    counts = counts.T.tocsr()
    gene_ids = pd.Index(features[0])
    symbols = features[1].to_numpy()

    # Keep gene expression features when the file lists feature modalities.
    if features.shape[1] >= 3:
        is_gex = features[2].eq("Gene Expression").to_numpy()
        if not is_gex.any():
            raise ValueError(f"{gsm}: no Gene Expression features")
        if not is_gex.all():
            counts = counts[:, is_gex]
            gene_ids = gene_ids[is_gex]
            symbols = symbols[is_gex]

    sample = ad.AnnData(X=counts, obs=pd.DataFrame(index=pd.Index(barcodes)))
    return sample, gene_ids, symbols


def stage_gse218199(data_dir, output_dir, sample_manifest):
    import scanpy as sc

    gse = "GSE218199"
    study_dir = data_dir / gse
    library_dir = output_dir / "libraries"
    library_dir.mkdir(parents=True, exist_ok=True)

    species_to_keep = {"Homo sapiens", "Macaca mulatta"}
    study_metadata = (
        sample_manifest.loc[sample_manifest["gse"].eq(gse)]
        .set_index("sample_id", verify_integrity=True)
    )
    selected = study_metadata.loc[study_metadata["species"].isin(species_to_keep)]
    if len(selected) != 8:
        raise ValueError(f"Expected 8 human and rhesus libraries, found {len(selected)}")

    records = []
    for gsm, meta in selected.sort_index().iterrows():
        paths = sorted(study_dir.glob(f"{gsm}_*filtered_feature_bc_matrix.h5"))
        if len(paths) != 1:
            raise ValueError(f"{gsm}: expected one filtered H5, found {len(paths)}")
        source_path = paths[0]

        species = meta["species"]
        treatment = meta["condition_original"]
        if pd.isna(treatment) or not str(treatment).strip():
            raise ValueError(f"{gsm}: missing GEO treatment")
        condition = "control" if str(treatment).strip().casefold() == "mock" else "stimulated"

        library_path = library_dir / f"{gse}_{gsm}.h5ad"
        cell_metadata = {
            "gse": gse,
            "sample_id": gsm,
            "species": species,
            "condition": condition,
            "condition_original": treatment,
            "source_file": source_path.name,
        }

        if library_path.is_file():
            # Check the saved metadata and shape without loading expression values.
            saved = ad.read_h5ad(library_path, backed="r")
            try:
                for field, value in cell_metadata.items():
                    if field not in saved.obs or not saved.obs[field].eq(value).fillna(False).all():
                        raise ValueError(f"{library_path.name}: saved {field} disagrees with GEO")
                n_cells, n_features = saved.shape
                count_dtype = str(saved.X.dtype)
            finally:
                saved.file.close()
            action = "reused"
        else:
            sample = sc.read_10x_h5(source_path, gex_only=True)
            gene_ids = pd.Index(sample.var["gene_ids"].astype(str))
            barcodes = sample.obs_names.copy()

            if not barcodes.is_unique or not gene_ids.is_unique:
                raise ValueError(f"{gsm}: duplicate barcodes or native gene IDs")
            if not sparse.issparse(sample.X):
                raise TypeError(f"{gsm}: expected a sparse count matrix")

            # Preserve raw counts and write one library at a time.
            sample.X = sample.X.tocsr()
            values = sample.X.data
            for start in range(0, values.size, 1_000_000):
                block = values[start:start + 1_000_000]
                if (
                    not np.isfinite(block).all()
                    or (block < 0).any()
                    or (block >= 2**31).any()
                    or (block != np.floor(block)).any()
                ):
                    raise ValueError(f"{gsm}: expected nonnegative integer raw counts")
            sample.X.data = values.astype(np.int32, copy=False)

            sample.obs_names = pd.Index([f"{gse}:{gsm}:{barcode}" for barcode in barcodes])
            sample.obs["barcode_original"] = barcodes
            for field, value in cell_metadata.items():
                sample.obs[field] = value
            for field in ["platform_id", "sequencing_platform", "batch", "donor_id", "time_original"]:
                sample.obs[field] = pd.Categorical([meta[field]] * sample.n_obs)

            sample.obs["tissue_original"] = pd.Categorical([meta["tissue"]] * sample.n_obs)
            sample.obs["tissue"] = "peripheral blood"
            sample.obs["cell_fraction"] = "PBMC"

            sample.var["gene_id_original"] = gene_ids.to_numpy()
            sample.var["gene_symbol_original"] = sample.var_names.to_numpy()
            sample.var["species"] = species
            sample.var_names = pd.Index([f"{species}:{gene_id}" for gene_id in gene_ids])

            temporary_path = library_path.with_suffix(".tmp.h5ad")
            sample.write_h5ad(temporary_path, compression="lzf")
            temporary_path.replace(library_path)

            n_cells, n_features = sample.shape
            count_dtype = str(sample.X.dtype)
            del sample, values, block
            action = "wrote"

        records.append({
            **cell_metadata,
            "n_cells": n_cells,
            "n_features": n_features,
            "count_dtype": count_dtype,
            "source_file": str(source_path.relative_to(data_dir)),
            "h5ad_file": str(library_path.relative_to(output_dir)),
        })
        print(f"{action:6} {gsm} | {species} | {condition} | {n_cells:,} cells")

    manifest = pd.DataFrame(records)
    manifest_path = output_dir / f"{gse}_library_manifest.tsv"
    temporary_manifest = manifest_path.with_suffix(".tmp.tsv")
    manifest.to_csv(temporary_manifest, sep="\t", index=False)
    temporary_manifest.replace(manifest_path)
    return manifest


def stage_direct(data_dir, output_dir, sample_manifest):
    # 03 — Stage or resume libraries with a direct GSM-to-matrix match

    library_dir = output_dir / "libraries"
    library_dir.mkdir(parents=True, exist_ok=True)

    library_specs = {
        "GSE218199": ("*filtered_feature_bc_matrix.h5", 8),
        "GSE292114": ("*_matrix.mtx.gz", 42),
        "GSE306664": ("*_labeled.h5", 131),
    }
    target_species = {"Homo sapiens", "Macaca mulatta"}
    metadata = sample_manifest.set_index(["gse", "sample_id"], verify_integrity=True)


    def classify_condition(gse, gsm, treatment):
        # Preserve the original treatment in metadata. Normalize only for lookup.
        if pd.isna(treatment) or not str(treatment).strip():
            raise ValueError(f"{gsm}: missing treatment metadata")

        key = str(treatment).strip().casefold()
        if gse != "GSE306664":
            return "control" if key in {"mock", "control"} else "stimulated"

        # Handle spacing, separators, and Greek letters in the GEO labels.
        key = key.translate(str.maketrans({"α": "a", "β": "b", "γ": "g", "λ": "l"}))
        key = "".join(char for char in key if char.isalnum())

        # Fresh PBMC and cultured controls remain distinct in condition_original.
        controls = {"none", "fresh", "culturenostim", "nostim", "unstimulated"}
        stimulated = {"ifna", "ifnb", "ifng", "ifnl1", "cultureifna"}

        if key in controls:
            return "control"
        if key in stimulated:
            return "stimulated"
        raise ValueError(f"{gse} {gsm}: unrecognized treatment {treatment!r}")


    # Resolve file matches and validate treatment labels before loading counts.
    inputs = []
    for gse, (pattern, expected_count) in library_specs.items():
        matched = {}

        for path in sorted((data_dir / gse).glob(pattern)):
            gsm = path.name.split("_", 1)[0]
            if (gse, gsm) not in metadata.index:
                raise KeyError(f"{gse}: no sample metadata for {path.name}")

            meta = metadata.loc[(gse, gsm)]
            if meta["species"] not in target_species:
                continue
            if gsm in matched:
                raise ValueError(f"{gse}: multiple expression files for {gsm}")

            condition = classify_condition(gse, gsm, meta["condition_original"])
            matched[gsm] = (path, condition)

        if len(matched) != expected_count:
            raise ValueError(f"{gse}: expected {expected_count} libraries, found {len(matched)}")

        inputs.extend(
            (gse, gsm, path, condition)
            for gsm, (path, condition) in matched.items()
        )


    # Reuse completed H5ADs or write one new library at a time.
    records = []
    for gse, gsm, path, condition in inputs:
        meta = metadata.loc[(gse, gsm)]
        species = meta["species"]
        treatment = meta["condition_original"]
        library_path = library_dir / f"{gse}_{gsm}.h5ad"

        expected_obs = {
            "gse": gse,
            "sample_id": gsm,
            "species": species,
            "condition": condition,
            "condition_original": treatment,
            "source_file": path.name,
        }

        if library_path.is_file():
            # Read the saved metadata and matrix dtype without loading counts.
            existing = ad.read_h5ad(library_path, backed="r")
            try:
                matches_input = existing.n_obs > 0 and all(
                    field in existing.obs
                    and existing.obs[field].eq(value).fillna(False).all()
                    for field, value in expected_obs.items()
                )
                if not matches_input:
                    raise ValueError(
                        f"{library_path.name}: saved metadata disagree with this input"
                    )

                n_cells, n_features = existing.shape
                count_dtype = str(existing.X.dtype)
            finally:
                existing.file.close()
            action = "reused"

        else:
            sample, gene_ids, symbols = read_expression(gse, gsm, path)

            if not sample.obs_names.is_unique or not gene_ids.is_unique:
                raise ValueError(f"{gsm}: duplicate barcodes or gene IDs")

            # Qualify cell IDs by study and library. Retain barcodes for later joins.
            barcodes = sample.obs_names.copy()
            sample.obs_names = pd.Index([f"{gse}:{gsm}:{bc}" for bc in barcodes])
            sample.obs["barcode_original"] = barcodes

            for field, value in expected_obs.items():
                sample.obs[field] = value

            for field in [
                "platform_id", "sequencing_platform", "batch",
                "donor_id", "time_original",
            ]:
                sample.obs[field] = pd.Categorical([meta[field]] * sample.n_obs)

            # The atlas includes sorted fractions as well as whole PBMC libraries.
            # The recorded fraction is sample metadata, independent of cell annotation.
            fraction = meta["cell_type_original"] if gse == "GSE306664" else "PBMC"
            sample.obs["cell_fraction"] = pd.Categorical([fraction] * sample.n_obs)
            sample.obs["tissue_original"] = pd.Categorical([meta["tissue"]] * sample.n_obs)
            sample.obs["tissue"] = "peripheral blood"

            # Keep native IDs for model input and qualify the master index by species.
            sample.var["gene_id_original"] = gene_ids.to_numpy()
            sample.var["gene_symbol_original"] = symbols
            sample.var["species"] = species
            sample.var_names = pd.Index([f"{species}:{gene_id}" for gene_id in gene_ids])

            # Publish the file only after the write finishes successfully.
            temporary_path = library_path.with_suffix(".tmp.h5ad")
            sample.write_h5ad(temporary_path, compression="lzf")
            temporary_path.replace(library_path)

            n_cells, n_features = sample.shape
            count_dtype = str(sample.X.dtype)
            del sample
            action = "wrote"

        records.append({
            "gse": gse,
            "sample_id": gsm,
            "species": species,
            "condition": condition,
            "condition_original": treatment,
            "n_cells": n_cells,
            "n_features": n_features,
            "count_dtype": count_dtype,
            "source_file": str(path.relative_to(data_dir)),
            "h5ad_file": str(library_path.relative_to(output_dir)),
        })
        print(f"{action:6} {gse} {gsm} | {n_cells:,} cells | {n_features:,} features")


    # Update the manifest for all three studies after staging succeeds.
    library_manifest = pd.DataFrame(records)
    manifest_path = output_dir / "library_manifest.tsv"
    temporary_manifest = manifest_path.with_suffix(".tmp.tsv")
    library_manifest.to_csv(temporary_manifest, sep="\t", index=False)
    temporary_manifest.replace(manifest_path)


    # Review the original atlas labels, including fresh versus cultured controls.

    print(f"Manifest: {len(library_manifest)} libraries → {manifest_path}")
