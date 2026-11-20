"""Mouse Immune Dictionary feature mapping and blinded metadata checks."""
import gzip
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from urllib.request import urlretrieve

import pandas as pd

from .config import MOUSE_STUDY, REFERENCES

REFERENCE = REFERENCES / "Mus_musculus.GRCm39.115.gtf.gz"
REFERENCE_URL = "https://ftp.ensembl.org/pub/release-115/gtf/mus_musculus/" + REFERENCE.name

def map_mouse_genes(mouse_var, reference=REFERENCE):
    names = mouse_var["gene_id_original"].astype(str).str.strip()
    stable = names.str.replace(r"\.\d+$", "", regex=True)
    native = stable.str.fullmatch(r"ENSMUSG\d+")
    if not native.all() and not reference.is_file():
        reference.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=reference.parent) as tmp:
            download = Path(tmp) / reference.name
            print(f"Downloading {reference.name}", flush=True)
            urlretrieve(REFERENCE_URL, download)
            with gzip.open(download, "rt") as handle:
                if not handle.readline():
                    raise ValueError("The mouse reference is empty.")
            download.replace(reference)

    pairs = set()
    if not native.all():
        attr = re.compile(r'(?:^|;\s*)(gene_id|gene_name) "([^"]+)"')
        with gzip.open(reference, "rt") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t", 8)
                if len(fields) != 9 or fields[2] != "gene":
                    continue
                values = dict(attr.findall(fields[8]))
                symbol, gene = values.get("gene_name", ""), values.get("gene_id", "")
                if symbol and re.fullmatch(r"ENSMUSG\d+", gene):
                    pairs.add((symbol, gene))
        if not pairs:
            raise ValueError(f"No mouse gene/symbol pairs found in {reference}.")

    ref = pd.DataFrame(list(pairs), columns=["symbol", "ensembl_id"])
    unambiguous = ref.loc[~ref["symbol"].duplicated(keep=False)].set_index("symbol")["ensembl_id"]
    mapped = stable.where(native, names.map(unambiguous))
    # Keep a single explicit Ensembl ID if it collides with a symbol-derived ID.
    collisions = mapped.notna() & mapped.duplicated(keep=False)
    explicit = mapped[native]
    unique_explicit = explicit[~explicit.duplicated(keep=False)]
    mapped = mapped.mask(collisions & ~(native & mapped.isin(unique_explicit)))
    if mapped.notna().sum() == 0:
        raise ValueError("None of the staged mouse features mapped to Ensembl.")
    symbols = names.mask(native, "")
    if "gene_symbol_original" in mouse_var:
        provided = mouse_var["gene_symbol_original"].fillna("").astype(str).str.strip()
        symbols = provided.where(provided.ne(""), symbols)
    return mapped, symbols

def verify_mouse_rows(obs, source_obs):
    rows = obs.loc[obs["gse"].eq(MOUSE_STUDY)]
    if not rows.index.equals(source_obs.index):
        raise ValueError(f"{MOUSE_STUDY}: master and staged cell IDs differ.")
    if "cell_type_author" in rows and rows["cell_type_author"].notna().any():
        raise ValueError(f"{MOUSE_STUDY}: author cell-type labels found in the master.")
    return rows
