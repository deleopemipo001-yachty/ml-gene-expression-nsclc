#!/usr/bin/env bash
# Download GSE19804 series matrix and GPL570 annotation from NCBI GEO.
# Run from the project root:  bash scripts/01_download_data.sh
set -euo pipefail

RAW="data/raw"
mkdir -p "$RAW"

SERIES_URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE19nnn/GSE19804/matrix/GSE19804_series_matrix.txt.gz"
ANNOT_URL="https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"

echo ">> Downloading series matrix..."
wget -nc -P "$RAW" "$SERIES_URL"

echo ">> Downloading platform annotation..."
wget -nc -P "$RAW" "$ANNOT_URL"

echo ">> Checking archives are not corrupted..."
gzip -t "$RAW/GSE19804_series_matrix.txt.gz"
gzip -t "$RAW/GPL570.annot.gz"

echo ">> Recording checksums..."
md5sum "$RAW/GSE19804_series_matrix.txt.gz" "$RAW/GPL570.annot.gz" | tee data/CHECKSUMS.md5

echo ">> Done: $(date)"
