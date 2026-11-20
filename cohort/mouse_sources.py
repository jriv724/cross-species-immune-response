"""Stage the two mouse author datasets from local source files."""
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .config import BASE, DATA, MOUSE, MOUSE_CELLS, MOUSE_LABELS, MOUSE_SPECIES, MOUSE_STUDY
from .metadata import atomic_tsv, read_obs, verify_blinded


def stage_circulating_mouse(data_dir=DATA, output_dir=BASE):
    gse = "GSE132642"
    raw = data_dir / gse
    libraries = output_dir / "libraries"
    libraries.mkdir(parents=True, exist_ok=True)
    manifest = []
    for condition, annotation in (
        ("untreated", "S7_untreated"), ("saline", "S31_saline"), ("LPS", "S32_LPS"),
    ):
        metadata = pd.read_csv(raw / f"{gse}_{annotation}_annotations.csv").set_index(
            "cell", verify_integrity=True)
        for path in sorted(raw.glob("GSM*_mouse.CIC*.csv.gz")):
            gsm, name = path.name.removesuffix(".csv.gz").split("_", 1)
            match = re.fullmatch(r"mouse\.CIC(?:\.(saline|LPS))?_(\d+)(?:_(\d+))?", name)
            if not match:
                raise ValueError(f"Unexpected source name: {path.name}")
            arm, animal, replicate = match.groups()
            if (arm or "untreated") != condition:
                continue
            target = libraries / f"{gse}_{gsm}.h5ad"
            if not target.exists():
                blocks, genes = [], []
                for frame in pd.read_csv(path, index_col=0, chunksize=256):
                    genes.extend(frame.index)
                    values = frame.to_numpy()
                    if values.dtype.kind not in "iu" or (values < 0).any() or (values >= 2**31).any():
                        raise ValueError(f"{gsm}: expected nonnegative int32 RNA counts")
                    blocks.append(sparse.csr_matrix(values.astype(np.int32)))
                barcodes = pd.Index(frame.columns)
                labels = barcodes if replicate is None else barcodes.str.replace(
                    r"_([0-9]+)$", r".\1", regex=True)
                selected = metadata.loc[labels]
                counts = sparse.vstack(blocks, format="csr").T.tocsr()
                if not np.array_equal(np.asarray(counts.sum(axis=1)).ravel(), selected["umis"]):
                    raise ValueError(f"{gsm}: author UMI totals disagree with staged counts")
                obs = pd.DataFrame({
                    "barcode_original": barcodes, "barcode_author": labels,
                    "gse": gse, "sample_id": gsm, "species": MOUSE_SPECIES,
                    "donor_id": f"{condition}_{animal}", "technical_replicate": replicate or "1",
                    "condition_original": condition,
                    "condition": "stimulated" if condition == "LPS" else "control",
                    "tissue": "blood", "cell_fraction": "circulating immune cells",
                    "cell_type_author": selected["converged.cell.type"].to_numpy(),
                    "source_file": path.name,
                }, index=pd.Index([f"{gse}:{gsm}:{bc}" for bc in barcodes], name="cell_id"))
                var = pd.DataFrame({"gene_id_original": genes},
                                   index=[f"{MOUSE_SPECIES}:{gene}" for gene in genes])
                with TemporaryDirectory(dir=libraries) as tmp:
                    draft = Path(tmp) / target.name
                    ad.AnnData(counts, obs=obs, var=var).write_h5ad(draft, compression="lzf")
                    target.hardlink_to(draft)
            obs = read_obs(target)
            manifest.append(dict(gse=gse, sample_id=gsm, species=MOUSE_SPECIES, condition=condition,
                                 cells=len(obs), h5ad_file=str(target.relative_to(output_dir))))
    if len(manifest) != 12:
        raise ValueError(f"{gse}: expected 12 selected mouse libraries")
    atomic_tsv(pd.DataFrame(manifest), output_dir / f"{gse}_library_manifest.tsv")


EXPORT_IMMUNE_DICTIONARY = r"""
args <- commandArgs(trailingOnly = TRUE)
obj <- readRDS(args[1])
rna <- attr(obj, "assays", exact = TRUE)[["RNA"]]
counts <- attr(rna, "counts", exact = TRUE)
if (!inherits(counts, "dgCMatrix")) stop("Expected sparse RNA counts")
ids <- attr(counts, "Dimnames", exact = TRUE)
meta <- attr(obj, "meta.data", exact = TRUE)
if (!setequal(ids[[2]], rownames(meta)) || anyDuplicated(ids[[2]])) {
    stop("RNA and metadata cell IDs disagree")
}
meta <- meta[ids[[2]], c("celltype", "sample", "rep", "channel"), drop = FALSE]
write.table(data.frame(barcode=ids[[2]], meta), file.path(args[2], "cells.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)
writeLines(ids[[1]], file.path(args[2], "genes.txt"))
values <- attr(counts, "x", exact = TRUE)
if (any(!is.finite(values) | values < 0 | values > .Machine$integer.max |
        values != floor(values))) stop("Invalid raw counts")
writeBin(as.integer(values), file.path(args[2], "data"), endian="little")
writeBin(attr(counts, "i", exact = TRUE), file.path(args[2], "indices"), endian="little")
writeBin(attr(counts, "p", exact = TRUE), file.path(args[2], "indptr"), endian="little")
"""


def stage_immune_dictionary(source=DATA / MOUSE_STUDY / "processed/lig_seurat.Rda",
                            target=MOUSE, labels=MOUSE_LABELS):
    if target.exists() and labels.exists():
        verify_blinded(read_obs(target), target, labels)
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=target.parent) as tmp:
        scratch = Path(tmp)
        subprocess.run(["Rscript", "--vanilla", "-e", EXPORT_IMMUNE_DICTIONARY,
                        str(source), tmp], check=True)
        meta = pd.read_csv(scratch / "cells.tsv", sep="\t", keep_default_na=False)
        genes = (scratch / "genes.txt").read_text().splitlines()
        cell_ids = pd.Index(MOUSE_STUDY + ":" + meta["barcode"], name="cell_id")
        if len(meta) != MOUSE_CELLS or not cell_ids.is_unique or (meta["sample"] == "").any():
            raise ValueError("Unexpected Immune Dictionary cell metadata")
        obs = pd.DataFrame({
            "barcode_original": meta["barcode"].to_numpy(),
            "condition_original": meta["sample"].to_numpy(),
            "replicate_original": meta["rep"].to_numpy(),
            "channel_original": meta["channel"].to_numpy(),
            "gse": MOUSE_STUDY, "study_name": "MouseImmuneDict", "species": MOUSE_SPECIES,
            "tissue": "lymph node", "source_file": source.name,
            "condition": np.where(meta["sample"].eq("PBS"), "control", "stimulated"),
        }, index=cell_ids)
        var = pd.DataFrame({"gene_id_original": genes, "species": MOUSE_SPECIES},
                           index=[f"{MOUSE_SPECIES}:{gene}" for gene in genes])
        if not target.exists():
            buffers = tuple(np.memmap(scratch / key, mode="r", dtype="<i4")
                            for key in ("data", "indices", "indptr"))
            counts = sparse.csr_matrix(buffers, shape=(len(obs), len(var)))
            draft = scratch / target.name
            ad.AnnData(counts, obs=obs, var=var).write_h5ad(draft, compression="lzf")
            target.hardlink_to(draft)
        if not read_obs(target).index.equals(cell_ids):
            raise ValueError("Author object cell IDs differ from the staged mouse cells")
        if not labels.exists():
            label_table = meta[["celltype", "sample", "rep", "channel"]].rename(
                columns={"celltype": "cell_type_author"})
            label_table.insert(0, "cell_id", cell_ids)
            atomic_tsv(label_table, labels)
        verify_blinded(obs, target, labels)
