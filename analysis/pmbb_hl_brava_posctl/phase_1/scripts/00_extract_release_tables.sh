#!/usr/bin/env bash
# Phase 1 / check 00 -- cache the breast cancer rows from phecode 1.2.
#
# Phecode 1.2, not phecodeX, because the reference result (Park 2021) used it.
# Every 174.x row is kept, not only the case codes, so that 01_cohorts.py can exclude
# 174.2 / 174.3 people from the controls -- a control set built from the case codes
# alone would contain people with a breast neoplasm.
#
# Expected output (PMBB-Release-2026-4.0): _breast_phe12.tsv  500,758 rows

set -euo pipefail

REL=/static/PMBB/PMBB-Release-2026-4.0/Phenotype/4.0
PFX=PMBB-Release-2026-4.0_phenotype
OUT="$(cd "$(dirname "$0")/.." && pwd)/data"
mkdir -p "$OUT"

echo "==> breast family (174.x) from conditions_phecode_12"
awk -F'\t' '
  NR==1 { for (i=1;i<=NF;i++) h[$i]=i; next }
  $h["condition_source_value"] ~ /^174($|\.)/ {
    print $h["person_id"]"\t"$h["condition_start_date"]"\t"$h["condition_source_value"]
  }' "$REL/${PFX}_conditions_phecode_12.txt" > "$OUT/_breast_phe12.tsv"
echo "    $(wc -l < "$OUT/_breast_phe12.tsv") rows  (expected 500,758)"

echo "done -> $OUT"
