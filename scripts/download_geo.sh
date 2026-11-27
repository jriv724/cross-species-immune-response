#!/usr/bin/env bash
# Adapted from the original workspace transcriptformer/download_geo.sh.
set -euo pipefail

DEST="${1:-${COHORT_DATA_DIR:-data}}"
mkdir -p "$DEST"

ACCESSIONS=(
  GSE327907
  GSE306664
  GSE202186
  GSE242117
  GSE292114
  GSE329692
  GSE218199
)

for ACC in "${ACCESSIONS[@]}"; do
  ACC_DIR="$DEST/$ACC"
  mkdir -p "$ACC_DIR"
  echo
  echo "=== $ACC ==="

  # Save GEO's full study and sample metadata.
  SOFT="$ACC_DIR/${ACC}_family.soft"
  if [[ ! -s "$SOFT" ]]; then
    curl -fL --retry 5 --retry-delay 2 \
      "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${ACC}&targ=all&form=text&view=full" \
      -o "$SOFT.partial"
    mv -f "$SOFT.partial" "$SOFT"
  fi

  # Read linked GEO supplementary files and download processed data/annotations.
  python3 - "$ACC" "$SOFT" "$ACC_DIR" <<'PY'
import os
import re
import sys
import subprocess
from urllib.parse import unquote, urlparse

acc, soft_path, out_dir = sys.argv[1:]
text = open(soft_path, encoding="utf-8", errors="replace").read()

# Collect study-level and sample-level supplementary links from the GEO SOFT record.
urls = []
for line in text.splitlines():
    if line.startswith(("!Series_supplementary_file", "!Sample_supplementary_file")):
        value = line.split("=", 1)[-1].strip()
        urls.extend(re.findall(r"(?:ftp|https?)://[^\s\"']+", value))

# Keep processed matrices, labels, metadata, and GEO raw matrix archives.
keep_ext = (
    ".tar", ".tar.gz", ".h5", ".h5ad", ".rds", ".mtx", ".csv", ".tsv",
    ".txt", ".xlsx", ".gz"
)
skip_suffixes = (
    ".fa.gz", ".fasta.gz", ".gtf.gz", ".fastq.gz", ".fq.gz",
    ".bam", ".cram", ".sra"
)

seen = set()
for url in urls:
    url = url.rstrip(";,")
    url = url.replace("ftp://", "https://", 1)
    name = unquote(os.path.basename(urlparse(url).path))
    low = name.lower()

    if not name or name == "NONE" or low.endswith(skip_suffixes):
        continue
    if not low.endswith(keep_ext):
        continue
    if url in seen:
        continue
    seen.add(url)

    path = os.path.join(out_dir, name)
    if os.path.exists(path) and os.path.getsize(path) > 0:
        print(f"Already downloaded: {acc}/{name}")
        continue

    print(f"Downloading {acc}/{name}", flush=True)
    pending = path + ".partial"
    subprocess.run([
        "curl", "-fL", "--retry", "5", "--retry-delay", "2",
        "--retry-all-errors", "-C", "-", url, "-o", pending
    ], check=True)
    os.replace(pending, path)

if not seen:
    print(f"No eligible supplementary links found in {acc} SOFT metadata.")
PY
done
