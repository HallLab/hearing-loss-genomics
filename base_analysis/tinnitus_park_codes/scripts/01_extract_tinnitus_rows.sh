#!/usr/bin/env bash
# Extract every tinnitus diagnosis row (person, date, code) from each PMBB release.
#
# Codes pulled (superset; the counting step decides what is "Park"):
#   ICD-9   388.3, 388.30, 388.31, 388.32           -> phecode 389.4 (Phecode Map 1.2)
#   ICD-10  H93.1, H93.11, H93.12, H93.13, H93.19   -> phecode 389.4 (Phecode Map 1.2)
#   ICD-10  H93.A, H93.A1/A2/A3/A9 (pulsatile)       -> NOT in PheWAS::phecode_map (Park's map);
#                                                      present in the ICD-10-CM phecode map used by ExPRSweb/MGI
#
# Sources per release (columns are located by header name, not position):
#   Freeze17 (Park's cohort)   Nonsensitive_Diagnosis csv (no header; quoted codes)
#   2017-V1.0 / 2020-V1.0 / 2.0 / 2.1 / 2.2   *_phenotype_icd.txt
#   2.3                        *_phenotype_icd.txt + *_observation_occurrence.txt
#   3.0 / 4.0                  OMOP condition_occurrence + observation (source_value)
#     (v4 moved most tinnitus ICDs into observation — see analysis/pmbb_hl/rare_variant/phase_1)
#
# Output: data/<release>.<source>.tsv  = id <TAB> date <TAB> code   (no header). Regenerable, gitignored.
set -euo pipefail
P=/static/PMBB
OUT="$(cd "$(dirname "$0")/.." && pwd)/data"; mkdir -p "$OUT"
RX='^(388\\.3|H93\\.1|H93\\.A)'
# Coarse prefix filter for the PheWAS control-exclusion range of 389.4 (phecodes 388, 389, 389.1,
# 389.2, 389.3, 389.5 + rollup). The exact 186-code set is applied in 02_count_by_code.py.
XRX='^(388|389|794|V41|V49|V53|H60|H74|H83|H90|H91|H93|H94|R94|Z46|Z73|Z97)'
# One pass per source file writes two outputs:
#   data/<out>.tsv        tinnitus rows
#   data/<out>.excl.tsv   control-exclusion-range rows (superset; tinnitus rows included)

# by_header <file> <out> <id_col> <date_col> <code_col>
by_header() {
  awk -F'\t' -v ic="$3" -v dc="$4" -v cc="$5" -v rx="$RX" -v xrx="$XRX" -v o1="$OUT/$2.tsv" -v o2="$OUT/$2.excl.tsv" '
    NR==1 { for (i=1;i<=NF;i++) h[$i]=i
            if (!(ic in h) || !(dc in h) || !(cc in h)) { print "missing column in " FILENAME > "/dev/stderr"; exit 1 }
            printf "" > o1; printf "" > o2; next }
    { c=$h[cc]; gsub(/"/,"",c)
      if (c ~ rx)  print $h[ic]"\t"$h[dc]"\t"c > o1
      if (c ~ xrx) print $h[ic]"\t"$h[dc]"\t"c > o2 }' "$1"
  echo "$2: $(wc -l < "$OUT/$2.tsv") tinnitus rows, $(wc -l < "$OUT/$2.excl.tsv") exclusion-range rows"
}

# Freeze17: PT_ID,"CODE","VER",PRIMARY,"CLASS","ENC",DATE  (CRLF line endings)
awk -F',' -v rx="$RX" -v xrx="$XRX" -v o1="$OUT/F17.icd.tsv" -v o2="$OUT/F17.icd.excl.tsv" '
  BEGIN { printf "" > o1; printf "" > o2 }
  { sub(/\r$/,""); c=$2; gsub(/"/,"",c)
    if (c ~ rx)  print $1"\t"$7"\t"c > o1
    if (c ~ xrx) print $1"\t"$7"\t"c > o2 }' \
  $P/PMBB_Freeze17/phenotype/PMBB_Geno_Nonsensitive_Diagnosis_Deidentified_012020.csv
echo "F17.icd: $(wc -l < "$OUT/F17.icd.tsv") tinnitus rows, $(wc -l < "$OUT/F17.icd.excl.tsv") exclusion-range rows"

by_header $P/PMBB-Release-2017-V1.0/Phenotype/PMBB-Release-2017-V1.0_phenotype_icd.txt  v1_2017.icd PMBB_ID ENC_DATE_SHIFT CODE
by_header $P/PMBB-Release-2020-V1.0/Phenotype/PMBB-Release-2020-V1.0_phenotype_icd.txt  v1_2020.icd PMBB_ID ENC_DATE_SHIFT CODE
V2=$P/PMBB-Release-2020-2.0/Phenotype
by_header $V2/2.0/PMBB-Release-2020-2.0_phenotype_icd.txt v2.0.icd PMBB_ID ENC_DATE_SHIFT       CODE
by_header $V2/2.1/PMBB-Release-2020-2.1_phenotype_icd.txt v2.1.icd PMBB_ID ENC_DATE_SHIFT       CODE
by_header $V2/2.2/PMBB-Release-2020-2.2_phenotype_icd.txt v2.2.icd PMBB_ID condition_start_date CODE
by_header $V2/2.3/PMBB-Release-2020-2.3_phenotype_icd.txt v2.3.icd PMBB_ID condition_start_date code
by_header $V2/2.3/PMBB-Release-2020-2.3_phenotype_observation_occurrence.txt v2.3.obs PMBB_ID observation_date observation_source_value
V3=$P/PMBB-Release-2024-3.0/Phenotypes/3.0
by_header $V3/PMBB-Release-2024-3.0_phenotype_condition_occurrence.txt v3.0.cond person_id condition_start_date condition_source_value
by_header $V3/PMBB-Release-2024-3.0_phenotype_observation.txt          v3.0.obs  person_id observation_date     observation_source_value
V4=$P/PMBB-Release-2026-4.0/Phenotype/4.0
by_header $V4/PMBB-Release-2026-4.0_phenotype_condition_occurrence.txt v4.0.cond person_id condition_start_date condition_source_value
by_header $V4/PMBB-Release-2026-4.0_phenotype_observation.txt          v4.0.obs  person_id observation_date     observation_source_value
echo done
