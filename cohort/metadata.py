"""Validate master metadata and derive the QC and report populations."""
import gzip
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from .config import (
    ASSIGNED, CONDITIONS, DATA, MASTER, MOUSE, MOUSE_LABELS, MOUSE_STUDY, SPECIES, STUDIES,
)
from .mouse import verify_mouse_rows

GROUPS = ["gse", "species", "condition"]


def read_obs(path):
    with h5py.File(path, "r") as handle:
        return ad.io.read_elem(handle["obs"])


def verify_blinded(obs, staged=MOUSE, labels=MOUSE_LABELS):
    rows = verify_mouse_rows(obs, read_obs(staged))
    for field in rows.filter(regex=r"(?i)cell.?type|annotation|prediction|label"):
        if rows[field].notna().any():
            raise ValueError(f"Blinded mouse cells carry {field} in the master")
    label_ids = pd.Index(pd.read_csv(labels, sep="\t", usecols=["cell_id"])["cell_id"])
    if not label_ids.is_unique or not rows.index.sort_values().equals(label_ids.sort_values()):
        raise ValueError("Author label IDs must cover the mouse cells exactly once")
    return rows


def validate_axes(adata):
    obs, var = adata.obs, adata.var
    if not obs.index.is_unique or not var.index.is_unique:
        raise ValueError("Cell and feature IDs must be unique")
    if not obs["condition"].isin(CONDITIONS).all():
        raise ValueError("Every cell must carry a canonical condition")
    keys = ["library_id", "gse", "species", "cells"]
    counts = obs.groupby(keys[:3], observed=True, dropna=False).size().rename("cells").reset_index()
    qc = adata.uns["library_mapping_qc"]
    order = pd.Index(adata.uns["feature_library_order"])
    mask = adata.varm["feature_present_by_library"].tocsr(copy=True)
    if (counts["library_id"].duplicated().any() or counts[keys[:3]].isna().any().any()
            or int(counts["cells"].sum()) != adata.n_obs or not qc.index.is_unique
            or not order.is_unique or set(order) != set(counts["library_id"])
            or set(order) != set(qc.index) or mask.shape != (adata.n_vars, len(order))):
        raise ValueError("Library metadata, feature mask, and cells disagree")
    if not counts[keys].astype(str).sort_values("library_id").reset_index(drop=True).equals(
            qc.reset_index()[keys].astype(str).sort_values("library_id").reset_index(drop=True)):
        raise ValueError("Per-library cell counts, species, or studies disagree")
    mask.eliminate_zeros()
    if (not mask.has_canonical_format or not np.all(mask.data == 1)
            or not np.array_equal(mask.getnnz(axis=0), qc.loc[order, "mapped_features"])):
        raise ValueError("Mask coverage disagrees with the ordered library QC")
    rows, cols = mask.nonzero()
    if not np.array_equal(var["species"].to_numpy()[rows], qc.loc[order, "species"].to_numpy()[cols]):
        raise ValueError("Feature mask includes a feature from a different species")
    for species, (prefix, _) in SPECIES.items():
        if not var.index[var["species"].eq(species)].str.fullmatch(prefix + r"\d+").all():
            raise ValueError(f"Unexpected feature identifiers for {species}")
    return qc


def summarize(obs):
    metadata = obs[[*GROUPS, "condition_original"]].copy()
    metadata["condition_original"] = metadata["condition_original"].astype("string").fillna("unassigned")
    by_condition = (metadata
                    .groupby([*GROUPS, "condition_original"], observed=True)
                    .size().rename("cells").reset_index())
    conditions = by_condition.groupby(GROUPS, observed=True, as_index=False)["cells"].sum()
    assigned = obs["condition"].isin(ASSIGNED)
    table = conditions.pivot(index=GROUPS[:2], columns="condition", values="cells")
    table = table.reindex(columns=CONDITIONS).fillna(0).astype(int)
    table["cells"] = table.sum(axis=1)
    table["assigned_cells"] = table[list(ASSIGNED)].sum(axis=1)
    table["libraries"] = obs.groupby(GROUPS[:2], observed=True)["library_id"].nunique()
    if table["cells"].sum() != len(obs) or table["assigned_cells"].sum() != assigned.sum():
        raise ValueError("Cohort totals failed reconciliation")
    return by_condition, table.reset_index()


def gsm_inventory(adata, data_dir=DATA):
    rows = []
    for gse in STUDIES:
        if gse == MOUSE_STUDY:
            rows.append((gse, "", "pooled; unverified"))
            continue
        path = data_dir / gse / f"{gse}_family.soft"
        opener = open
        if not path.exists():
            path = path.with_suffix(".soft.gz")
            opener = gzip.open
        with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
            available = {line.strip().split()[-1] for line in handle
                         if re.fullmatch(r"\^SAMPLE = GSM\d+\s*", line)}
        libraries = adata.uns["library_mapping_qc"].query("gse == @gse").index
        # GSE327907 is a pooled author object covering the series inventory.
        included = available if gse == "GSE327907" else {
            library.rsplit("_", 1)[-1] for library in libraries
        }
        if not included or not included <= available:
            raise ValueError(f"{gse}: staged accessions disagree with family SOFT")
        rows.extend((gse, gsm, "verified") for gsm in sorted(included))
    return pd.DataFrame(rows, columns=["gse", "gsm", "status"])


def atomic_tsv(table, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=path.parent) as tmp:
        draft = Path(tmp) / path.name
        table.to_csv(draft, sep="\t", index=False)
        draft.replace(path)


def inspect_master(path=MASTER):
    adata = ad.read_h5ad(path, backed="r")
    try:
        qc = validate_axes(adata)
        if set(adata.obs.groupby(GROUPS[:2], observed=True).groups) != {
                (gse, species) for gse, species_list in STUDIES.items() for species in species_list}:
            raise ValueError("Master study and species membership disagrees with cohort configuration")
        verify_blinded(adata.obs)
        by_condition, studies = summarize(adata.obs)
        inventory = gsm_inventory(adata)
        return adata.shape, qc.reset_index(), by_condition, studies, inventory
    finally:
        adata.file.close()
