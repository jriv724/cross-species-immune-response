"""Stage the GSE242117 RNA and hashtag data."""
import gzip
import re

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io

from .geo import parse_characteristics
from .study_sources import read_expression


def join_mouse_hashtags(data_dir, output_dir, sample_manifest):
    # 04 — GSE242117 | Join hashtag counts to expression barcodes

    gse = "GSE242117"
    study_dir = data_dir / gse
    hto_dir = output_dir / "hashtag_counts" / gse
    hto_dir.mkdir(parents=True, exist_ok=True)

    mouse_metadata = (
        sample_manifest.loc[sample_manifest["gse"].eq(gse)]
        .set_index("sample_id", verify_integrity=True)
    )

    gex_barcode_files = sorted(
        path for path in study_dir.glob("GSM*_run*_barcodes.tsv.gz")
        if "_hash_" not in path.name
    )
    if len(gex_barcode_files) != 2:
        raise ValueError(f"{gse}: expected two expression barcode files")


    def read_hto_table(path):
        return pd.read_csv(path, sep="\t", header=None, dtype=str, keep_default_na=False)


    def find_hto_barcode_positions(gex_barcodes, hash_barcodes, gsm):
        """Return the original HTO matrix column for each expression barcode."""
        if not gex_barcodes.is_unique or not hash_barcodes.is_unique:
            raise ValueError(f"{gsm}: duplicate original barcodes within a library")

        exact = hash_barcodes.get_indexer(gex_barcodes)
        if (exact >= 0).all():
            return exact, "exact"

        # Parse bare 16-base barcodes and barcodes with a numeric GEM suffix.
        pattern = r"^([ACGT]{16})(?:-(\d+))?$"
        gex_parts = gex_barcodes.str.strip().str.upper().str.extract(pattern, expand=True)
        hto_parts = hash_barcodes.str.strip().str.upper().str.extract(pattern, expand=True)

        gex_valid = gex_parts[0].notna().to_numpy()
        hto_valid = hto_parts[0].notna().to_numpy()

        # Exclude nonstandard rows from suffix matching while retaining exact matches.
        for label, barcodes, valid in [
            ("GEX", gex_barcodes, gex_valid),
            ("HTO", hash_barcodes, hto_valid),
        ]:
            if (~valid).any():
                print(
                    f"{gsm} | {label}: {(~valid).sum():,} nonstandard rows "
                    f"excluded from suffix matching. Examples: {barcodes[~valid][:5].tolist()}"
                )

        gex_groups = set(gex_parts.loc[gex_valid, 1].dropna())
        hto_groups = set(hto_parts.loc[hto_valid, 1].dropna())

        # A suffix can be removed only when it does not distinguish GEM groups.
        if (
            len(gex_groups) > 1
            or len(hto_groups) > 1
            or (gex_groups and hto_groups and gex_groups != hto_groups)
        ):
            if (exact >= 0).any():
                return exact, "exact"
            raise ValueError(f"{gsm}: incompatible GEM suffixes: GEX={gex_groups}, HTO={hto_groups}")

        gex_keys = pd.Index(gex_parts.loc[gex_valid, 0])
        hto_keys = pd.Index(hto_parts.loc[hto_valid, 0])
        if not gex_keys.is_unique or not hto_keys.is_unique:
            raise ValueError(f"{gsm}: suffix normalization created duplicate keys")

        # Convert matches on the filtered keys back to original matrix positions.
        lookup = hto_keys.get_indexer(gex_keys)
        found = lookup >= 0
        gex_rows = np.flatnonzero(gex_valid)[found]
        hto_columns = np.flatnonzero(hto_valid)[lookup[found]]

        positions = exact.copy()
        conflicts = (positions[gex_rows] >= 0) & (positions[gex_rows] != hto_columns)
        if conflicts.any():
            raise ValueError(f"{gsm}: exact and normalized barcode matches disagree")
        positions[gex_rows] = hto_columns

        if not (positions >= 0).any():
            raise ValueError(f"{gsm}: zero shared 10x barcodes after suffix normalization")

        return positions, "exact or normalized 10x barcode"


    for gex_path in gex_barcode_files:
        gsm = gex_path.name.split("_", 1)[0]
        prefix = gex_path.name.removesuffix("_barcodes.tsv.gz")

        gex_barcodes = pd.Index(read_hto_table(gex_path)[0], name="barcode_original")
        hash_barcodes = pd.Index(
            read_hto_table(study_dir / f"{prefix}_hash_barcodes.tsv.gz")[0]
        )
        hash_features = read_hto_table(study_dir / f"{prefix}_hash_features.tsv.gz")

        # Check the barcode join before reading the hashtag counts.
        positions, join_method = find_hto_barcode_positions(gex_barcodes, hash_barcodes, gsm)
        matched = positions >= 0
        print(f"{gsm} | {matched.sum():,}/{len(gex_barcodes):,} matched by {join_method}")

        # Remove feature prefixes such as Hash1- so sequences match the GEO key.
        characteristics = parse_characteristics(
            mouse_metadata.loc[gsm, "characteristics_original"]
        )
        feature_values = (
            hash_features
            .apply(lambda col: col.str.strip().str.casefold())
            .replace(r"^hash\d+-([acgt]+)$", r"\1", regex=True)
        )

        tag_rows = {}
        for item in characteristics["hashid"].split(";"):
            if not item.strip():
                continue

            label, sequence = (value.strip() for value in item.rsplit(":", 1))
            matches = np.flatnonzero(
                feature_values.isin({label.casefold(), sequence.casefold()}).any(axis=1)
            )
            if len(matches) != 1:
                raise ValueError(f"{gsm}: expected one feature for {label}, found {len(matches)}")
            tag_rows[label] = int(matches[0])

        if len(set(tag_rows.values())) != len(tag_rows):
            raise ValueError(f"{gsm}: multiple GEO tags matched the same feature")

        # Read only the hashtag matrix and select columns in expression barcode order.
        with gzip.open(study_dir / f"{prefix}_hash_matrix.mtx.gz", "rb") as handle:
            counts = io.mmread(handle).tocsr()

        if counts.shape != (len(hash_features), len(hash_barcodes)):
            raise ValueError(f"{gsm}: hashtag matrix shape disagrees with feature or barcode files")

        # Keep original expression barcodes and leave unmatched counts missing.
        hto = pd.DataFrame(
            counts[list(tag_rows.values()), :][:, positions[matched]].T.toarray(),
            index=gex_barcodes[matched],
            columns=list(tag_rows),
        ).astype("Int32").reindex(gex_barcodes)

        hto.insert(0, "sample_id", gsm)
        hto.insert(1, "hto_barcode_matched", matched)

        hto_path = hto_dir / f"{gsm}_hto_counts.tsv.gz"
        temporary_path = hto_dir / f"{gsm}_hto_counts.tmp.tsv.gz"
        hto.to_csv(temporary_path, sep="\t", compression="gzip")
        temporary_path.replace(hto_path)

        print(f"Saved {len(tag_rows)} GEO tags to {hto_path}")

def call_mouse_hashtags(output_dir):
    import scanpy as sc

    # 05 — GSE242117 | Call hashtag singlets and attach mouse metadata

    gse = "GSE242117"
    hto_dir = output_dir / "hashtag_counts" / gse
    min_singlet_probability = 0.90

    for gsm in ["GSM7749220", "GSM7749221"]:
        hto = pd.read_csv(
            hto_dir / f"{gsm}_hto_counts.tsv.gz",
            sep="\t",
            dtype={"barcode_original": str, "hto_barcode_matched": "boolean"},
        ).set_index("barcode_original", verify_integrity=True)

        tag_columns = hto.columns.difference(
            ["sample_id", "hto_barcode_matched"], sort=False
        ).tolist()

        # Skip unmatched and all-zero rows when fitting HashSolo.
        matched = hto["hto_barcode_matched"].fillna(False)
        if hto.loc[matched, tag_columns].isna().any().any():
            raise ValueError(f"{gsm}: matched barcodes have missing hashtag counts")

        has_signal = matched & hto[tag_columns].gt(0).any(axis=1)
        if not has_signal.any():
            raise ValueError(f"{gsm}: no matched barcodes with hashtag signal")

        # Only the small hashtag table goes into this AnnData.
        hash_data = ad.AnnData(obs=hto.loc[has_signal, tag_columns].astype(np.int32))
        sc.external.pp.hashsolo(hash_data, tag_columns)

        result = hash_data.obs
        probabilities = result["singlet_hypothesis_probability"]
        classification = result["Classification"].astype(str)
        predicted_singlet = classification.isin(tag_columns)
        confident = predicted_singlet & probabilities.ge(min_singlet_probability)

        calls = pd.DataFrame(index=hto.index)
        calls["sample_id"] = gsm
        calls["hto_call"] = "no_hto_match"
        calls.loc[matched, "hto_call"] = "no_mapped_tag_signal"
        calls.loc[result.index, "hto_call"] = classification.str.lower()
        calls.loc[predicted_singlet.index[predicted_singlet], "hto_call"] = "low_confidence"
        calls.loc[confident.index[confident], "hto_call"] = "singlet"
        calls["hto_singlet_probability"] = probabilities
        calls["hto_tag"] = classification.loc[confident]

        # Decode the GEO tag. Keep Ctrl as the source label for the PBS group.
        tag_parts = calls["hto_tag"].str.extract(r"_(Ctrl|[123]hrIFN)_([MF])$")
        if tag_parts.loc[calls["hto_call"].eq("singlet")].isna().any().any():
            raise ValueError(f"{gsm}: an assigned tag does not match the GEO label format")

        calls["condition_original"] = tag_parts[0]
        calls["condition"] = tag_parts[0].map({
            "Ctrl": "control",
            "1hrIFN": "stimulated",
            "2hrIFN": "stimulated",
            "3hrIFN": "stimulated",
        })
        calls["sex"] = tag_parts[1].map({"M": "male", "F": "female"})
        calls["donor_id"] = gsm + ":" + calls["hto_tag"]

        calls_path = hto_dir / f"{gsm}_hto_calls.tsv.gz"
        calls.to_csv(calls_path, sep="\t", compression="gzip")

        print(f"\n{gsm} | {len(calls):,} expression barcodes")

def stage_mouse_ifn(data_dir, output_dir, sample_manifest):
    gse = "GSE242117"
    species = "Mus musculus"
    study_dir = data_dir / gse
    library_dir = output_dir / "libraries"
    hto_dir = output_dir / "hashtag_counts" / gse
    library_dir.mkdir(parents=True, exist_ok=True)

    geo_samples = (
        sample_manifest.loc[sample_manifest["gse"].eq(gse)]
        .set_index("sample_id", verify_integrity=True)
    )
    records = []

    for gsm in ("GSM7749220", "GSM7749221"):
        geo = geo_samples.loc[gsm]
        if geo["species"] != species:
            raise ValueError(f"{gsm}: unexpected species {geo['species']!r}")

        # Locate the RNA matrix and the saved per-barcode HashSolo calls.
        matrix_paths = sorted(
            path for path in study_dir.glob(f"{gsm}_run*_matrix.mtx.gz")
            if "_hash_" not in path.name
        )
        if len(matrix_paths) != 1:
            raise ValueError(f"{gsm}: expected one RNA matrix, found {len(matrix_paths)}")

        matrix_path = matrix_paths[0]
        calls_path = hto_dir / f"{gsm}_hto_calls.tsv.gz"
        calls = pd.read_csv(
            calls_path, sep="\t", dtype={"barcode_original": str, "sample_id": str}
        ).set_index("barcode_original", verify_integrity=True)

        confident = calls["hto_call"].eq("singlet")
        if (
            not calls["sample_id"].eq(gsm).fillna(False).all()
            or calls["hto_call"].isna().any()
            or not calls["condition"].notna().equals(confident)
            or not calls.loc[confident, "condition"].isin(["control", "stimulated"]).all()
        ):
            raise ValueError(f"{gsm}: inconsistent HashSolo metadata in {calls_path.name}")

        # Read one RNA library at a time and align calls in matrix row order.
        sample, gene_ids, symbols = read_expression(gse, gsm, matrix_path)
        barcodes = sample.obs_names
        if (
            not barcodes.is_unique
            or len(calls) != sample.n_obs
            or not barcodes.isin(calls.index).all()
        ):
            raise ValueError(f"{gsm}: RNA barcodes and HashSolo barcodes disagree")
        if not gene_ids.is_unique:
            raise ValueError(f"{gsm}: duplicate RNA feature IDs")

        obs = calls.reindex(barcodes).copy()
        obs.index = pd.Index([f"{gse}:{gsm}:{bc}" for bc in barcodes], name="cell_id")
        obs["barcode_original"] = barcodes.to_numpy()
        obs["gse"] = gse
        obs["study_name"] = "MouseIFNTime"
        obs["species"] = species
        obs["source_file"] = matrix_path.name
        obs["condition"] = pd.Categorical(obs["condition"].fillna("unassigned"))

        for field in ("platform_id", "sequencing_platform", "batch"):
            obs[field] = pd.Categorical([geo[field]] * sample.n_obs)

        # The libraries pool tissues. Keep the GEO description at library level.
        obs["tissue_original"] = pd.Categorical([geo["tissue"]] * sample.n_obs)
        obs["tissue"] = pd.Categorical([None] * sample.n_obs)
        sample.obs = obs

        sample.var["gene_id_original"] = gene_ids.to_numpy()
        sample.var["gene_symbol_original"] = symbols
        sample.var["species"] = species
        sample.var_names = pd.Index([f"{species}:{gene_id}" for gene_id in gene_ids])

        # Write a temporary H5AD first and publish it after the write succeeds.
        library_path = library_dir / f"{gse}_{gsm}.h5ad"
        temporary_path = library_path.with_suffix(".tmp.h5ad")

        previous_setting = ad.settings.allow_write_nullable_strings
        try:
            ad.settings.allow_write_nullable_strings = True
            sample.write_h5ad(temporary_path, compression="lzf")
        finally:
            ad.settings.allow_write_nullable_strings = previous_setting

        temporary_path.replace(library_path)

        condition_counts = obs["condition"].value_counts()
        records.append({
            "gse": gse,
            "sample_id": gsm,
            "species": species,
            "condition": "mixed",
            "condition_original": "pooled; see cell metadata",
            "n_cells": sample.n_obs,
            "n_features": sample.n_vars,
            "count_dtype": str(sample.X.dtype),
            "source_file": str(matrix_path.relative_to(data_dir)),
            "hto_calls_file": str(calls_path.relative_to(output_dir)),
            "h5ad_file": str(library_path.relative_to(output_dir)),
            "n_control": int(condition_counts.get("control", 0)),
            "n_stimulated": int(condition_counts.get("stimulated", 0)),
            "n_unassigned": int(condition_counts.get("unassigned", 0)),
        })
        del sample

    manifest = pd.DataFrame(records)
    manifest_path = output_dir / f"{gse}_library_manifest.tsv"
    temporary_manifest = manifest_path.with_suffix(".tmp.tsv")
    manifest.to_csv(temporary_manifest, sep="\t", index=False)
    temporary_manifest.replace(manifest_path)
    return manifest
