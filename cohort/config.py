"""Paths and cohort definitions for the local cross-species workflow."""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get("COHORT_DATA_DIR", ROOT / "data")).expanduser().resolve()
RESULTS = Path(os.environ.get("COHORT_RESULTS_DIR", ROOT / "transcriptformer_results")).expanduser().resolve()
BASE = RESULTS / "baseline"
INPUTS = BASE / "transcriptformer_inputs"
MASTER = INPUTS / "development_harmonized.h5ad"
QC_DIR = BASE / "metadata_qc"
AUDIT = BASE / "library_audit.tsv"
FEATURE_MAPS = BASE / "feature_maps.tsv.gz"
REFERENCES = BASE / "references"
MOUSE_STUDY = "GSE202186"
MOUSE = BASE / "validation/MouseImmuneDict_masked.h5ad"
MOUSE_LABELS = BASE / "validation/MouseImmuneDict_author_labels.tsv.gz"
MOUSE_CELLS = 110_378
MOUSE_SPECIES = "Mus musculus"
CONDITIONS = ("control", "stimulated", "unassigned")
ASSIGNED = CONDITIONS[:2]
ORTHOLOG_CACHE = RESULTS / "scanpy_baseline/ensembl115_human_mouse_rhesus_one2one.tsv"
LEGACY_SCANPY = INPUTS / "development_scanpy_master.h5ad"
SPECIES = {
    "Homo sapiens": ("ENSG", "human"),
    "Macaca mulatta": ("ENSMMUG", "mmulatta"),
    MOUSE_SPECIES: ("ENSMUSG", "mmusculus"),
}
STUDIES = {
    "GSE132642": (MOUSE_SPECIES,),
    "GSE218199": ("Homo sapiens", "Macaca mulatta"),
    "GSE242117": (MOUSE_SPECIES,),
    "GSE292114": ("Macaca mulatta",),
    "GSE306664": ("Homo sapiens",),
    "GSE327907": ("Homo sapiens",),
    "GSE329692": ("Macaca mulatta",),
    MOUSE_STUDY: (MOUSE_SPECIES,),
}
STANDARD_STUDIES = STUDIES.keys() - {MOUSE_STUDY}
MANIFESTS = (
    "GSE132642_library_manifest.tsv", "GSE218199_library_manifest.tsv",
    "GSE242117_library_manifest.tsv", "GSE327907_library_manifest.tsv",
    "GSE329692_library_manifest.tsv", "library_manifest.tsv",
)
MAPPED_STUDIES = {"GSE218199", "GSE327907", "GSE329692"}
MOUSE_FIELDS = (
    "barcode_original", "gse", "study_name", "species", "tissue", "source_file",
    "condition", "condition_original", "replicate_original", "channel_original",
)
