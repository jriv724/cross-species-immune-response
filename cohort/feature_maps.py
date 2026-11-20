"""Audit count inputs and generate ordered feature mapping tables."""
from __future__ import annotations

import gzip
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from urllib.parse import urlencode

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from .config import BASE, MANIFESTS, MOUSE_STUDY

def audit_libraries(output_dir=BASE):
    manifest_paths = [output_dir / name for name in MANIFESTS]
    if not manifest_paths:
        raise FileNotFoundError(f"No library manifests found in {output_dir}")

    staged = pd.concat(
        [
            pd.read_csv(path, sep="\t", usecols=["gse", "h5ad_file"])
            for path in manifest_paths
        ],
        ignore_index=True,
    ).drop_duplicates()

    records = []

    for row in staged.itertuples(index=False):
        path = output_dir / row.h5ad_file

        # Library manifests cover the standard H5ADs. The pooled mouse input
        # is audited separately because it also has a blinded evaluation sidecar.
        if row.gse == MOUSE_STUDY or not path.resolve().is_relative_to(
            (output_dir / "libraries").resolve()
        ):
            raise ValueError(f"Unexpected development manifest entry: {path}")
        if not path.is_file():
            raise FileNotFoundError(path)

        library = ad.read_h5ad(path, backed="r")
        try:
            species_values = library.obs["species"].dropna().unique()
            if len(species_values) != 1:
                raise ValueError(f"Expected one species in {path.name}")
            if not library.obs["gse"].eq(row.gse).fillna(False).all():
                raise ValueError(f"GSE metadata disagree with the manifest for {path.name}")

            condition = library.obs["condition"].astype("string").str.strip().str.casefold()
            n_control = int(condition.eq("control").sum())
            n_stimulated = int(condition.eq("stimulated").sum())

            # Audit the stored identifier before using the species-prefixed var index.
            has_original_ids = "gene_id_original" in library.var
            gene_ids = (
                library.var["gene_id_original"].astype("string")
                if has_original_ids
                else library.var_names.to_series().astype("string")
            ).str.strip()

            is_ensembl = gene_ids.str.fullmatch(r"ENS[A-Z]*G\d+(\.\d+)?", na=False)
            is_versioned = is_ensembl & gene_ids.str.contains(r"\.\d+$", na=False)

            records.append({
                "gse": row.gse,
                "species": species_values[0],
                "h5ad_file": row.h5ad_file,
                "cells": library.n_obs,
                "control": n_control,
                "stimulated": n_stimulated,
                "other_or_unassigned": library.n_obs - n_control - n_stimulated,
                "features": library.n_vars,
                "id_source": "gene_id_original" if has_original_ids else "var_names",
                "ensembl_ids": int(is_ensembl.sum()),
                "versioned_ensembl_ids": int(is_versioned.sum()),
                "other_id_examples": ", ".join(
                    gene_ids[~is_ensembl].dropna().head(4).tolist()
                ),
            })
        finally:
            library.file.close()

    library_audit = pd.DataFrame(records)


    return library_audit

def build_feature_maps(library_audit, output_dir=BASE):
    # 16A — Audit human gene symbol → Ensembl ID mapping

    reference_dir = output_dir / "references"
    reference_dir.mkdir(exist_ok=True)
    human_gtf = reference_dir / "Homo_sapiens.GRCh38.115.gtf.gz"

    if not human_gtf.is_file():
        url = f"https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/{human_gtf.name}"
        download = human_gtf.with_suffix(".download")
        subprocess.run(
            ["curl", "-fL", "--retry", "3", "-o", str(download), url],
            check=True,
        )
        download.replace(human_gtf)

    pairs = set()
    with gzip.open(human_gtf, "rt") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t", 8)
            if len(fields) != 9 or fields[2] != "gene":
                continue
            attrs = dict(re.findall(r'(gene_id|gene_name) "([^"]+)"', fields[8]))
            gene_id = attrs.get("gene_id", "")
            symbol = attrs.get("gene_name", "")
            if symbol and re.fullmatch(r"ENSG\d+", gene_id):
                pairs.add((symbol, gene_id))

    if not pairs:
        raise ValueError("No human gene symbol–Ensembl pairs parsed from the GTF")

    reference = pd.DataFrame(sorted(pairs), columns=["symbol", "ensembl_id"])
    ambiguous_symbols = reference.loc[reference["symbol"].duplicated(keep=False), "symbol"]
    symbol_to_ensembl = (
        reference.loc[~reference["symbol"].isin(ambiguous_symbols)]
        .set_index("symbol")["ensembl_id"]
    )

    human_feature_maps = {}
    human_mapping_qc = []
    human_libraries = library_audit.loc[
        library_audit["species"].eq("Homo sapiens")
        & library_audit["gse"].isin(["GSE218199", "GSE327907"])
    ]

    for row in human_libraries.itertuples(index=False):
        with h5py.File(output_dir / row.h5ad_file, "r") as handle:
            var = ad.io.read_elem(handle["var"])

        symbols = var["gene_id_original"].astype("string").str.strip()
        mapped = symbols.map(symbol_to_ensembl).astype("string")
        ambiguous = symbols.isin(ambiguous_symbols)
        collision = mapped.notna() & mapped.duplicated(keep=False)

        human_feature_maps[row.h5ad_file] = pd.DataFrame({
            "source_symbol": symbols,
            "ensembl_id": mapped.mask(collision),
        })
        human_mapping_qc.append({
            "library": Path(row.h5ad_file).stem,
            "features": len(symbols),
            "usable_matches": int((mapped.notna() & ~collision).sum()),
            "ambiguous_symbols": int(ambiguous.sum()),
            "unmapped_symbols": int((mapped.isna() & ~ambiguous).sum()),
            "features_with_duplicate_target": int(collision.sum()),
        })

    # 16C — Map rhesus gene symbols to Ensembl IDs

    rhesus_gtf = reference_dir / "Macaca_mulatta.Mmul_10.112.gtf.gz"
    if not rhesus_gtf.is_file():
        url = f"https://ftp.ensembl.org/pub/release-112/gtf/macaca_mulatta/{rhesus_gtf.name}"
        download = rhesus_gtf.with_suffix(".download")
        subprocess.run(
            ["curl", "-fL", "--retry", "3", "-o", str(download), url],
            check=True,
        )
        download.replace(rhesus_gtf)

    rhesus_pairs = set()
    with gzip.open(rhesus_gtf, "rt") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t", 8)
            if len(fields) != 9 or fields[2] != "gene":
                continue
            attrs = dict(re.findall(r'(gene_id|gene_name) "([^"]+)"', fields[8]))
            gene_id = attrs.get("gene_id", "")
            symbol = attrs.get("gene_name", "")
            if symbol and re.fullmatch(r"ENSMMUG\d+", gene_id):
                rhesus_pairs.add((symbol, gene_id))

    if not rhesus_pairs:
        raise ValueError("No rhesus gene symbol–Ensembl pairs parsed from the GTF")

    rhesus_lookup = (
        pd.DataFrame(sorted(rhesus_pairs), columns=["symbol", "ensembl_id"])
        .drop_duplicates("symbol", keep=False)
        .set_index("symbol")["ensembl_id"]
    )

    rhesus_feature_maps = {}
    rhesus_libraries = library_audit.loc[
        library_audit["species"].eq("Macaca mulatta")
        & library_audit["gse"].isin(["GSE218199", "GSE329692"])
    ]

    for row in rhesus_libraries.itertuples(index=False):
        with h5py.File(output_dir / row.h5ad_file, "r") as handle:
            var = ad.io.read_elem(handle["var"])

        symbols = var["gene_id_original"].astype("string").str.strip()
        mapped = symbols.map(rhesus_lookup).astype("string")
        mapped = mapped.mask(mapped.notna() & mapped.duplicated(keep=False))

        rhesus_feature_maps[row.h5ad_file] = pd.DataFrame({
            "source_symbol": symbols,
            "ensembl_id": mapped,
        })
        print(f"{Path(row.h5ad_file).stem}: {mapped.notna().sum():,}/{len(mapped):,} features mapped")

    # 16D — Fill missing rhesus Ensembl IDs via RefSeq GeneIDs


    geo_base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE329nnn/GSE329692/suppl"
    refseq_base = (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/003/339/765/"
        "GCF_003339765.1_Mmul_10"
    )
    refseq_gtf = "GCF_003339765.1_Mmul_10_genomic.gtf.gz"
    author_gtfs = {
        "GSM9709343": "GSE329692_Mmul10_r22016.gtf.gz",
        "GSM9709345": "GSE329692_Mmul10_rh2808.gtf.gz",
    }

    query = """
    <Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1"
           datasetConfigVersion="0.6">
      <Dataset name="mmulatta_gene_ensembl" interface="default">
        <Attribute name="ensembl_gene_id"/>
        <Attribute name="entrezgene_id"/>
      </Dataset>
    </Query>
    """

    def cache_reference(url, filename):
        path = reference_dir / filename
        if not path.is_file():
            tmp = path.with_suffix(".download")
            subprocess.run(
                ["curl", "-fsSL", "--retry", "2", "-o", str(tmp), url],
                check=True,
            )
            tmp.replace(path)
        return path


    mart_url = "https://www.ensembl.org/biomart/martservice?" + urlencode({"query": query})
    mart_path = cache_reference(mart_url, "rhesus_biomart_geneid_ensembl.tsv")
    xref = pd.read_csv(mart_path, sep="\t", names=["ensembl_id", "ncbi_gene_id"], dtype="string")
    xref = xref.loc[
        xref["ensembl_id"].str.fullmatch(r"ENSMMUG\d+", na=False)
        & xref["ncbi_gene_id"].str.fullmatch(r"\d+", na=False)
    ].drop_duplicates()

    if xref.empty:
        raise ValueError("BioMart returned no valid rhesus cross-references")

    geneid_to_ensembl = (
        xref.drop_duplicates("ncbi_gene_id", keep=False)
        .set_index("ncbi_gene_id")["ensembl_id"]
    )

    symbol_lookups = {}
    for h5ad_file, fmap in rhesus_feature_maps.items():
        library = Path(h5ad_file).stem
        gsm = library.rsplit("_", 1)[-1]
        filename = author_gtfs.get(gsm, refseq_gtf)
        base_url = geo_base if gsm in author_gtfs else refseq_base

        if filename not in symbol_lookups:
            gtf_path = cache_reference(f"{base_url}/{filename}", filename)
            pairs = set()
            with gzip.open(gtf_path, "rt") as handle:
                for line in handle:
                    fields = line.rstrip("\n").split("\t", 8)
                    if len(fields) != 9 or fields[2] != "gene":
                        continue
                    symbol = re.search(r'\bgene_id "([^"]+)"', fields[8])
                    gene_ids = set(re.findall(r"\bGeneID:(\d+)\b", fields[8]))
                    if symbol and len(gene_ids) == 1:
                        pairs.add((symbol.group(1), next(iter(gene_ids))))

            if not pairs:
                raise ValueError(f"No NCBI GeneIDs found in {filename}")

            symbol_lookups[filename] = (
                pd.DataFrame(sorted(pairs), columns=["symbol", "ncbi_gene_id"])
                .drop_duplicates("symbol", keep=False)
                .set_index("symbol")["ncbi_gene_id"]
            )

        existing = fmap["ensembl_id"]
        ncbi_ids = fmap["source_symbol"].map(symbol_lookups[filename])
        rescued = ncbi_ids.map(geneid_to_ensembl).where(existing.isna())
        rescued = rescued.mask(
            rescued.duplicated(keep=False) | rescued.isin(existing.dropna())
        )

        fmap["ncbi_gene_id"] = ncbi_ids
        fmap["ensembl_id"] = existing.fillna(rescued)
        print(f"{library}: +{rescued.notna().sum():,} recovered, "
              f"{fmap['ensembl_id'].notna().sum():,}/{len(fmap):,} mapped")

    feature_maps = pd.concat(
        [
            fmap.assign(
                h5ad_file=path,
                feature_position=np.arange(len(fmap)),
                staged_var_name=fmap.index.to_numpy(),
            )
            for maps in (human_feature_maps, rhesus_feature_maps)
            for path, fmap in maps.items()
        ],
        ignore_index=True,
    )

    return feature_maps
