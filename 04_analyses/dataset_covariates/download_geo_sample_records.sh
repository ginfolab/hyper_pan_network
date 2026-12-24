#!/bin/bash
# Saves the GEO sample records (characteristics of every sample) of the 106 series, one text file per series.
# Input of geo_categories_vs_clades.py. Series already saved are skipped, so the script can be run again after an interruption.
# Usage: bash download_geo_sample_records.sh <output folder>
out="${1:?output folder}"
list="$(cd "$(dirname "$0")" && pwd)/geo_categories_per_dataset.csv"
mkdir -p "$out"
n=0; missing=""
for g in $(cut -d, -f1 "$list" | grep '^GSE'); do
  f="$out/$g.txt"
  if ! grep -q '^!Sample_title' "$f" 2>/dev/null; then
    curl -sSL --retry 3 --max-time 120 "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$g&targ=gsm&form=text&view=brief" -o "$f"
    sleep 1
  fi
  if grep -q '^!Sample_title' "$f" 2>/dev/null; then n=$((n+1)); else missing="$missing $g"; fi
done
echo "$n of 106 series saved.${missing:+ Missing:$missing}"
