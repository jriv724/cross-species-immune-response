"""Stage the rhesus activation and human PBMC author objects."""
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse


def export_rhesus_metadata(data_dir, output_dir):
    # 08 — GSE329692 | Export author-defined rhesus singlet metadata

    gse = "GSE329692"
    study_dir = data_dir / gse
    metadata_dir = output_dir / "cell_metadata" / gse
    metadata_dir.mkdir(parents=True, exist_ok=True)

    rhesus_libraries = {"GSM9709343": "r22016", "GSM9709345": "rh2808"}

    export_seurat_metadata = r"""
    args <- commandArgs(trailingOnly = TRUE)

    # Read the stored metadata slot without loading SeuratObject.
    obj <- readRDS(args[1])
    meta <- attr(obj, "meta.data", exact = TRUE)
    rm(obj)

    if (!is.data.frame(meta)) {
        stop("Expected a Seurat meta.data table in ", basename(args[1]))
    }
    if (!"HTO_classification" %in% names(meta)) {
        stop("HTO_classification missing. Columns: ", paste(names(meta), collapse = ", "))
    }

    cell_ids <- rownames(meta)
    if (nrow(meta) == 0L || is.null(cell_ids) || anyDuplicated(cell_ids)) {
        stop("Expected a nonempty table with unique Seurat cell IDs")
    }

    # Keep metadata columns that can be written directly to a TSV.
    keep <- vapply(meta, function(x) is.atomic(x) && is.null(dim(x)), logical(1))
    out <- data.frame(
        seurat_cell_id = cell_ids,
        meta[, keep, drop = FALSE],
        check.names = FALSE
    )
    write.table(out, args[2], sep = "\t", quote = TRUE, row.names = FALSE, na = "")
    """

    for gsm, animal_id in rhesus_libraries.items():
        prefix = f"{gse}_{animal_id}"
        rds_path = study_dir / f"{prefix}_seurat_object.Rds"
        metadata_path = metadata_dir / f"{gsm}_seurat_metadata.tsv"

        # Open one RDS per R process and reuse the TSV on later runs.
        if not metadata_path.is_file():
            temporary_path = metadata_path.with_suffix(".tmp.tsv")
            subprocess.run(
                [
                    "Rscript", "--vanilla", "-e", export_seurat_metadata,
                    str(rds_path), str(temporary_path),
                ],
                check=True,
            )
            temporary_path.replace(metadata_path)

        cell_meta = pd.read_csv(
            metadata_path, sep="\t", dtype=str, keep_default_na=False
        )

        # Check whether the author cell IDs match the CSV barcodes directly.
        cellranger_barcodes = pd.read_csv(
            study_dir / f"{prefix}_assignment_confidence_table.csv.gz",
            usecols=["Barcode"],
            dtype=str,
        )["Barcode"]

        n_matches = cell_meta["seurat_cell_id"].isin(cellranger_barcodes).sum()
        print(f"\n{gsm} | {animal_id} | {len(cell_meta):,} cells in the author object")
        print(f"Exact CSV barcode matches: {n_matches:,}/{len(cell_meta):,}")
        print("Metadata columns:", cell_meta.columns.tolist())

        # Preview candidate columns for the hashtag-to-treatment mapping.
        label_columns = [
            col for col in cell_meta.columns
            if any(key in col.lower() for key in ("treat", "condition", "hto", "sample"))
        ]

def stage_rhesus(data_dir, output_dir, sample_manifest):
    # 09 — GSE329692 | Stage rhesus RNA counts and author annotations

    gse = "GSE329692"
    study_dir = data_dir / gse
    metadata_dir = output_dir / "cell_metadata" / gse
    library_dir = output_dir / "libraries"
    library_dir.mkdir(parents=True, exist_ok=True)

    rhesus_libraries = {"GSM9709343": "r22016", "GSM9709345": "rh2808"}
    geo_metadata = (
        sample_manifest.loc[sample_manifest["gse"].eq(gse)]
        .set_index("sample_id", verify_integrity=True)
    )


    def read_selected_10x_counts(path, barcodes, chunk_size=50_000):
        """Read a sparse cells-by-genes matrix for an exact set of 10x barcodes."""
        wanted = pd.Index([barcode.encode("ascii") for barcode in barcodes])
        selected = np.full(len(wanted), -1, dtype=np.int64)

        with h5py.File(path, "r") as handle:
            matrix = handle["matrix"]
            raw_barcodes = matrix["barcodes"]

            # Locate the retained cells without loading the full raw barcode array.
            for start in range(0, len(raw_barcodes), chunk_size):
                matches = wanted.get_indexer(pd.Index(raw_barcodes[start:start + chunk_size]))
                found = matches >= 0
                rows = matches[found]
                if len(np.unique(rows)) != len(rows) or (selected[rows] >= 0).any():
                    raise ValueError(f"{path.name}: a retained barcode appears twice in the raw H5")
                selected[rows] = start + np.flatnonzero(found)

            if (selected < 0).any():
                missing = barcodes[selected < 0]
                raise ValueError(
                    f"{path.name}: {len(missing):,} retained barcodes missing from raw H5; "
                    f"examples: {missing[:5].tolist()}"
                )

            # Process selected cells in raw H5 order for contiguous disk reads.
            order = np.argsort(selected)
            columns = selected[order]
            source_ptr = matrix["indptr"][:].astype(np.int64, copy=False)
            lengths = source_ptr[columns + 1] - source_ptr[columns]
            out_ptr = np.r_[0, np.cumsum(lengths, dtype=np.int64)]
            out_values = np.empty(out_ptr[-1], dtype=np.int32)
            out_indices = np.empty(out_ptr[-1], dtype=np.int32)

            chunk_breaks = np.flatnonzero(np.diff(columns // chunk_size)) + 1
            boundaries = np.r_[0, chunk_breaks, len(columns)]
            for first, last in zip(boundaries[:-1], boundaries[1:]):
                start = source_ptr[columns[first]]
                stop = source_ptr[columns[last - 1] + 1]
                values = matrix["data"][start:stop]
                indices = matrix["indices"][start:stop]

                for row in range(first, last):
                    column = columns[row]
                    src = slice(source_ptr[column] - start, source_ptr[column + 1] - start)
                    dst = slice(out_ptr[row], out_ptr[row + 1])
                    out_values[dst] = values[src]
                    out_indices[dst] = indices[src]

            features = matrix["features"]
            gene_ids = features["id"].asstr()[:]
            symbols = features["name"].asstr()[:]
            is_gex = features["feature_type"].asstr()[:] == "Gene Expression"

        if not is_gex.any():
            raise ValueError(f"{path.name}: no Gene Expression features")

        counts = sparse.csr_matrix(
            (out_values, out_indices, out_ptr),
            shape=(len(columns), len(gene_ids)),
        )
        if not is_gex.all():
            counts = counts[:, is_gex]

        return counts, barcodes.take(order), gene_ids[is_gex], symbols[is_gex]


    records = []
    for gsm, animal_id in rhesus_libraries.items():
        geo = geo_metadata.loc[gsm]
        species = geo["species"]
        source_path = study_dir / f"{gse}_{animal_id}_raw_feature_bc_matrix.h5"

        author = pd.read_csv(
            metadata_dir / f"{gsm}_seurat_metadata.tsv",
            sep="\t", dtype=str, keep_default_na=False,
        ).set_index("seurat_cell_id", verify_integrity=True)

        treatments = {
            "Untreated Control": "control",
            "Pro-Inflammatory": "stimulated",
            "Anti-Inflammatory": "stimulated",
            "T Cell Activation": "stimulated",
        }
        if not author["HTO_classification.global"].eq("Singlet").all():
            raise ValueError(f"{gsm}: author object contains non-singlet calls")
        if not author["HTO_classification"].isin(treatments).all():
            raise ValueError(f"{gsm}: unexpected treatment label")

        counts, barcodes, gene_ids, symbols = read_selected_10x_counts(source_path, author.index)
        author = author.loc[barcodes]

        gene_ids = pd.Index(gene_ids)
        if not gene_ids.is_unique:
            raise ValueError(f"{gsm}: duplicate native RNA feature IDs")

        # Compare raw RNA totals with the totals stored in the author object.
        observed_umis = np.asarray(counts.sum(axis=1)).ravel()
        author_umis = pd.to_numeric(author["nCount_RNA"], errors="coerce").to_numpy()
        n_umi_matches = int((observed_umis == author_umis).sum())
        print(f"{gsm} | {n_umi_matches:,}/{len(author):,} RNA totals match Seurat")

        obs = pd.DataFrame(index=pd.Index([f"{gse}:{gsm}:{bc}" for bc in barcodes]))
        obs["barcode_original"] = barcodes.to_numpy()
        obs["gse"] = gse
        obs["sample_id"] = gsm
        obs["species"] = species
        obs["donor_id"] = animal_id
        obs["tissue"] = "peripheral blood"
        obs["tissue_original"] = geo["source_original"]
        obs["cell_fraction"] = "PBMC"
        obs["source_file"] = source_path.name
        for field in ["platform_id", "sequencing_platform", "batch"]:
            obs[field] = pd.Categorical([geo[field]] * len(obs))

        obs["condition_original"] = pd.Categorical(author["HTO_classification"])
        obs["condition"] = pd.Categorical(author["HTO_classification"].map(treatments))
        obs["hto_call"] = "singlet"
        obs["cell_type_author_predicted"] = pd.Categorical(author["predicted.id"])
        obs["cell_type_author_prediction_score"] = pd.to_numeric(
            author["prediction.score.max"], errors="coerce"
        ).to_numpy()

        var = pd.DataFrame(
            {
                "gene_id_original": gene_ids.to_numpy(),
                "gene_symbol_original": symbols,
                "species": species,
            },
            index=pd.Index([f"{species}:{gene_id}" for gene_id in gene_ids]),
        )

        sample = ad.AnnData(X=counts, obs=obs, var=var)
        library_path = library_dir / f"{gse}_{gsm}.h5ad"
        temporary_path = library_path.with_suffix(".tmp.h5ad")
        sample.write_h5ad(temporary_path, compression="lzf")
        temporary_path.replace(library_path)

        records.append({
            "gse": gse,
            "sample_id": gsm,
            "species": species,
            "condition": "mixed",
            "condition_original": "pooled; see cell metadata",
            "n_cells": sample.n_obs,
            "n_features": sample.n_vars,
            "count_dtype": str(sample.X.dtype),
            "source_file": str(source_path.relative_to(data_dir)),
            "h5ad_file": str(library_path.relative_to(output_dir)),
            "n_control": int(obs["condition"].eq("control").sum()),
            "n_stimulated": int(obs["condition"].eq("stimulated").sum()),
            "n_unassigned": 0,
            "n_rna_totals_match_seurat": n_umi_matches,
        })
        del sample, counts

    manifest_gse329692 = pd.DataFrame(records)
    manifest_gse329692.to_csv(
        output_dir / "GSE329692_library_manifest.tsv", sep="\t", index=False
    )

def stage_human_pbmc(data_dir, output_dir):
    # 11 — GSE327907 | Stage raw counts and author metadata

    gse = "GSE327907"
    species = "Homo sapiens"
    object_id = "GSE327907_author_object"
    rds_path = data_dir / gse / "GSE327907_seurat_v5_object.rds"

    library_dir = output_dir / "libraries"
    library_dir.mkdir(parents=True, exist_ok=True)

    h5ad_path = library_dir / f"{object_id}.h5ad"
    temporary_h5ad = h5ad_path.with_suffix(".tmp.h5ad")

    export_counts = r"""
    args <- commandArgs(trailingOnly = TRUE)
    obj <- readRDS(args[1])
    rna <- attr(obj, "assays", exact = TRUE)[["RNA"]]
    meta <- attr(obj, "meta.data", exact = TRUE)
    counts <- attr(rna, "layers", exact = TRUE)[["counts"]]

    if (!inherits(counts, "dgCMatrix")) {
        stop("Expected a sparse dgCMatrix in RNA/counts")
    }

    # Read the stored logical map without dispatching to SeuratObject methods.
    layer_names <- function(map, axis_name) {
        dims <- attr(map, "dim", exact = TRUE)
        labels <- attr(map, "dimnames", exact = TRUE)

        if (length(dims) != 2L || length(labels) != 2L ||
            length(labels[[1L]]) != dims[1L]) {
            stop("Missing or invalid ", axis_name, " names in the counts layer map")
        }

        column <- match("counts", labels[[2L]])
        if (is.na(column)) {
            stop("Missing counts column in the ", axis_name, " map")
        }

        # R stores matrix columns contiguously.
        positions <- (column - 1L) * dims[1L] + seq_len(dims[1L])
        members <- base::.subset(map, positions)
        if (!is.logical(members) || length(members) != dims[1L] || anyNA(members)) {
            stop("Invalid counts membership in the ", axis_name, " map")
        }

        labels[[1L]][members]
    }

    genes <- layer_names(attr(rna, "features", exact = TRUE), "feature")
    cells <- layer_names(attr(rna, "cells", exact = TRUE), "cell")
    shape <- attr(counts, "Dim", exact = TRUE)

    if (!identical(as.integer(c(length(genes), length(cells))), shape) ||
        anyDuplicated(genes) || anyDuplicated(cells) ||
        !all(cells %in% rownames(meta))) {
        stop("Counts dimensions or IDs disagree with metadata")
    }

    # Export metadata in count matrix column order.
    meta <- meta[cells, , drop = FALSE]
    write.table(
        data.frame(barcode_original = cells, meta, check.names = FALSE),
        file.path(args[2], "obs.tsv"),
        sep = "\t", quote = TRUE, qmethod = "double", row.names = FALSE, na = ""
    )
    writeLines(genes, file.path(args[2], "features.txt"))

    # Genes-by-cells CSC buffers also represent the cells-by-genes CSR transpose.
    writeBin(attr(counts, "x", exact = TRUE), file.path(args[2], "data.bin"),
             size = 8L, endian = "little")
    writeBin(attr(counts, "i", exact = TRUE), file.path(args[2], "indices.bin"),
             size = 4L, endian = "little")
    writeBin(attr(counts, "p", exact = TRUE), file.path(args[2], "indptr.bin"),
             size = 4L, endian = "little")

    cat("Exported", length(cells), "cells and", length(genes), "features\n")
    """

    if not h5ad_path.is_file():
        with TemporaryDirectory(dir=output_dir) as tmp:
            scratch = Path(tmp)

            subprocess.run(
                ["Rscript", "--vanilla", "-e", export_counts, str(rds_path), str(scratch)],
                check=True,
            )

            obs = pd.read_csv(
                scratch / "obs.tsv",
                sep="\t",
                dtype={"barcode_original": str, "donor": str, "batch": str, "stim": str},
            )
            features = pd.Index((scratch / "features.txt").read_text().splitlines())

            if (len(obs), len(features)) != (153_443, 43_942):
                raise ValueError(f"Unexpected export shape: {len(obs):,} × {len(features):,}")
            if obs[["barcode_original", "stim", "donor"]].isna().any().any():
                raise ValueError("Missing barcode, donor, or stimulation label")
            if obs["barcode_original"].duplicated().any() or not features.is_unique:
                raise ValueError("Duplicate cell or feature IDs")

            obs.index = pd.Index([f"{object_id}:{bc}" for bc in obs["barcode_original"]])
            obs["gse"] = gse
            obs["sample_id"] = object_id
            obs["species"] = species
            obs["donor_id"] = pd.Categorical(obs["donor"])
            obs["tissue"] = "peripheral blood"
            obs["cell_fraction"] = "PBMC"
            obs["source_file"] = rds_path.name
            obs["condition_original"] = pd.Categorical(obs["stim"])
            obs["condition"] = pd.Categorical(
                np.where(obs["stim"].eq("Baseline"), "control", "stimulated")
            )
            obs["cell_type_author"] = pd.Categorical(obs["midi_label_short"])

            # Preserve feature names as supplied. Ensembl mapping can happen later.
            var = pd.DataFrame(
                {"gene_id_original": features.to_numpy(), "species": species},
                index=pd.Index([f"{species}:{feature}" for feature in features]),
            )

            values = np.memmap(scratch / "data.bin", dtype="<f8", mode="r")
            indices = np.memmap(scratch / "indices.bin", dtype="<i4", mode="r")
            indptr = np.fromfile(scratch / "indptr.bin", dtype="<i4")

            if (
                len(indptr) != len(obs) + 1
                or indptr[0] != 0
                or np.any(np.diff(indptr) < 0)
                or indptr[-1] != len(values)
                or len(indices) != len(values)
            ):
                raise ValueError("Sparse buffers disagree with the cell metadata")

            # Create the H5AD structure and fill its sparse buffers in chunks.
            skeleton = ad.AnnData(
                X=sparse.csr_matrix((len(obs), len(var)), dtype=np.int32),
                obs=obs,
                var=var,
            )
            skeleton.write_h5ad(temporary_h5ad, compression="lzf")

            chunk_size = 1_000_000
            with h5py.File(temporary_h5ad, "r+") as handle:
                matrix = handle["X"]

                for name in ["data", "indices"]:
                    del matrix[name]
                    matrix.create_dataset(
                        name,
                        shape=(len(values),),
                        dtype="i4",
                        chunks=(min(chunk_size, len(values)),),
                        compression="lzf",
                    )

                for start in range(0, len(values), chunk_size):
                    stop = min(start + chunk_size, len(values))
                    block = values[start:stop]
                    genes = indices[start:stop]
                    if (
                        not np.isfinite(block).all()
                        or (block < 0).any()
                        or (block >= 2**31).any()
                        or (block != np.floor(block)).any()
                        or (genes < 0).any()
                        or (genes >= len(var)).any()
                    ):
                        raise ValueError("Invalid raw count or feature index")

                    matrix["data"][start:stop] = block.astype(np.int32)
                    matrix["indices"][start:stop] = genes

                matrix["indptr"][:] = indptr

            del block, genes, values, indices
            temporary_h5ad.replace(h5ad_path)

    # Summarize the finished H5AD without loading expression values.
    saved = ad.read_h5ad(h5ad_path, backed="r")
    try:
        condition_counts = saved.obs["condition"].value_counts()
        manifest_gse327907 = pd.DataFrame([{
            "gse": gse,
            "sample_id": object_id,
            "species": species,
            "condition": "mixed",
            "condition_original": "see cell metadata",
            "n_cells": saved.n_obs,
            "n_features": saved.n_vars,
            "count_dtype": str(saved.X.dtype),
            "source_file": str(rds_path.relative_to(data_dir)),
            "h5ad_file": str(h5ad_path.relative_to(output_dir)),
            "n_control": int(condition_counts.get("control", 0)),
            "n_stimulated": int(condition_counts.get("stimulated", 0)),
            "n_unassigned": 0,
        }])
    finally:
        saved.file.close()

    manifest_gse327907.to_csv(
        output_dir / "GSE327907_library_manifest.tsv", sep="\t", index=False
    )
