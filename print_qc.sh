#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
project="${TF_PROJECT:-$PWD}"
output="${TF_QC_OUTPUT_DIR:-$project/transcriptformer_results/transcriptformer/qc_snapshot}"
conda run --no-capture-output -n "${TF_CONDA_ENV:-transcriptformer}" \
  python "$script_dir/render_transcriptformer_qc.py" --project "$project" --output-dir "$output"

if command -v code >/dev/null && [[ "${QC_OPEN:-1}" == 1 ]]; then
  code "$output/qc_progress.png"
fi
