#!/usr/bin/env bash
# Download the mouse circulating immune-cell subset and its source metadata.
set -euo pipefail

destination="${1:-${COHORT_DATA_DIR:-data}/GSE132642}"
geo="https://ftp.ncbi.nlm.nih.gov/geo"
plos="https://journals.plos.org/plosbiology/article/file?type=supplementary&id=info:doi/10.1371/journal.pbio.3000528"
mkdir -p "$destination"

pending=""
trap 'if [[ -n "$pending" ]]; then rm -f "$pending"; fi' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

valid_file() {
    local path="$1" kind="$2"
    case "$kind" in
        gzip) gzip -t "$path" >/dev/null 2>&1 ;;
        annotations) LC_ALL=C grep -m 1 -Eq '^"?(cell)"?,"?(sample)"?,' "$path" ;;
    esac
}

download() {
    local url="$1" filename="$2" kind="$3"
    local target="$destination/$filename"
    if [[ -s "$target" ]] && valid_file "$target" "$kind"; then
        printf 'Already present  %s\n' "$filename"
        return
    fi

    printf 'Downloading      %s\n' "$filename"
    pending="$(mktemp "$destination/.$filename.XXXXXX")"
    curl --fail --location --retry 3 --connect-timeout 20 --max-time 300 \
        --silent --show-error --output "$pending" "$url"
    if ! valid_file "$pending" "$kind"; then
        printf 'Unexpected download format for %s\n' "$filename" >&2
        return 1
    fi
    mv -f "$pending" "$target"
    pending=""
}

# Untreated, then saline control, then LPS. Each entry is a GEO library.
matrices=(
    GSM3885321_mouse.CIC_1.csv.gz
    GSM3885322_mouse.CIC_2.csv.gz
    GSM3885323_mouse.CIC_3.csv.gz
    GSM3885324_mouse.CIC_4.csv.gz
    GSM3885349_mouse.CIC.saline_1_1.csv.gz
    GSM3885350_mouse.CIC.saline_1_2.csv.gz
    GSM3885351_mouse.CIC.saline_2_1.csv.gz
    GSM3885352_mouse.CIC.saline_2_2.csv.gz
    GSM3885353_mouse.CIC.LPS_1_1.csv.gz
    GSM3885354_mouse.CIC.LPS_1_2.csv.gz
    GSM3885355_mouse.CIC.LPS_2_1.csv.gz
    GSM3885356_mouse.CIC.LPS_2_2.csv.gz
)
for filename in "${matrices[@]}"; do
    gsm="${filename%%_*}"
    bucket="${gsm%???}nnn"
    download "$geo/samples/$bucket/$gsm/suppl/$filename" "$filename" gzip
done

download "$plos.s019" "GSE132642_S7_untreated_annotations.csv" annotations
download "$plos.s043" "GSE132642_S31_saline_annotations.csv" annotations
download "$plos.s044" "GSE132642_S32_LPS_annotations.csv" annotations
download "$geo/series/GSE132nnn/GSE132642/soft/GSE132642_family.soft.gz" \
    "GSE132642_family.soft.gz" gzip

gzip -dc "$destination/GSE132642_family.soft.gz" > "$destination/GSE132642_family.soft.tmp"
mv -f "$destination/GSE132642_family.soft.tmp" "$destination/GSE132642_family.soft"

printf '\nReady: %s\n' "$destination"
