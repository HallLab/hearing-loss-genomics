#!/usr/bin/env bash
# Extract the ZNF175 locus from each PMBB exome release (GL pVCF), normalised identically,
# so the same variant gets the same chr:pos:ref:alt key in every release.
#
# Locus: NCBI NC_000019.10 (GRCh38) 19:51,571,283-51,592,510, + strand (same window as analysis/chapter_2).
# Pipeline (from analysis/chapter_2/scripts/02/extract_znf175_region.sh):
#   view -r region -> [rename chr19->19] -> norm -f GRCh38 -a -m-any -> set-id chr:pos:ref:alt
# v3/v4 records are named "chr19"; Freeze17, v2 and the Ensembl fasta use "19" -> renamed to "19".
# v1 releases are skipped: imputed array only, rare variants not reliably present.
#
# All samples are kept; restriction to the tinnitus-labelled genotyped participants happens downstream.
# Output: data/<release>_znf175.vcf.gz (+ .tbi)      [PHI-adjacent, gitignored]
set -euo pipefail
source /etc/profile.d/modules.sh 2>/dev/null || source /appl/Modules/5.3.1/init/bash
module load htslib/1.21 bcftools/1.21

P=/static/PMBB
REF=/project/ritchie/datasets/VEP/vep115_cache/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
START=51571283; END=51592510
OUT="$(cd "$(dirname "$0")/.." && pwd)/data"; mkdir -p "$OUT"

# release | VCF | contig name used in the VCF
while IFS='|' read -r REL VCF CHR; do
  echo "[$(date +%T)] $REL"
  # v3/v4 headers declare contig "19" but records say "chr19" (bcftools --rename-chrs then fails
  # with "Invalid CONTIG id"), so the rename is done on the VCF text of this small window.
  bcftools view -r "${CHR}:${START}-${END}" "$VCF" -Ov 2>/dev/null \
    | sed -e 's/^chr19\t/19\t/' \
    | bcftools norm -f "$REF" -a -m-any -Ou \
    | bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' -Oz -o "$OUT/${REL}_znf175.vcf.gz"
  tabix -f -p vcf "$OUT/${REL}_znf175.vcf.gz"
  echo "    $(bcftools view -H "$OUT/${REL}_znf175.vcf.gz" | wc -l) records, $(bcftools query -l "$OUT/${REL}_znf175.vcf.gz" | wc -l) samples"
done <<EOF
F17|$P/PMBB_Freeze17/genotype/exome/all_variants/UPENN_Freeze_One_GRCh38.GL.pVCF.vcf.gz|19
v2.0|$P/PMBB-Release-2020-2.0/Exome/pVCF/GL_by_chrom/PMBB-Release-2020-2.0_genetic_exome_chr19_GL.vcf.gz|19
v3.0|$P/PMBB-Release-2024-3.0/Exome/pVCF/GL_by_chromosome/PMBB-Release-2024-3.0_genetic_exome_chr19_GL.vcf.gz|chr19
v4.0|$P/PMBB-Release-2026-4.0/Exome/by_chromosome_GL/PMBB-Release-2026-4.0_genetic_exome.gl.chr19.vcf.gz|chr19
EOF
echo done
