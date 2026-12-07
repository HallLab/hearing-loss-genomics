#!/usr/bin/env bash
# Extract the TCOF1 locus from each PMBB exome release (GL pVCF), normalised identically, so the same
# variant gets the same chr:pos:ref:alt key in every release. Same recipe as ../znf175_carriers/01.
#
# Locus: RefSeq TCOF1 (all NM_ transcripts, ANNOVAR hg38_refGene) 5:150,357,638-150,400,308 (GRCh38, + strand),
#        padded by 100 bp each side for the splice sites of the first/last exon.
# v3/v4 records say "chr5"; Freeze17, v2 and the Ensembl fasta use "5" -> renamed on the text.
#
# Run (from base_analysis/tcof1): bsub -J tcof1_x -n 2 -M 8000 -W 2:00 -o logs/02_extract.%J.log bash scripts/02_extract_tcof1.sh
# Output: data/<release>_tcof1.vcf.gz (+ .tbi)      [PHI-adjacent, gitignored]
set -euo pipefail
source /etc/profile.d/modules.sh 2>/dev/null || source /appl/Modules/5.3.1/init/bash
module load htslib/1.21 bcftools/1.21

P=/static/PMBB
REF=/project/ritchie/datasets/VEP/vep115_cache/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
START=150357538; END=150400408
OUT="$(cd "$(dirname "$0")/.." && pwd)/data"; mkdir -p "$OUT"

while IFS='|' read -r REL VCF CHR; do
  echo "[$(date +%T)] $REL"
  bcftools view -r "${CHR}:${START}-${END}" "$VCF" -Ov 2>/dev/null \
    | sed -e 's/^chr5\t/5\t/' \
    | bcftools norm -f "$REF" -a -m-any -Ou \
    | bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' -Oz -o "$OUT/${REL}_tcof1.vcf.gz"
  tabix -f -p vcf "$OUT/${REL}_tcof1.vcf.gz"
  echo "    $(bcftools view -H "$OUT/${REL}_tcof1.vcf.gz" | wc -l) records, $(bcftools query -l "$OUT/${REL}_tcof1.vcf.gz" | wc -l) samples"
done <<EOF
F17|$P/PMBB_Freeze17/genotype/exome/all_variants/UPENN_Freeze_One_GRCh38.GL.pVCF.vcf.gz|5
v2.0|$P/PMBB-Release-2020-2.0/Exome/pVCF/GL_by_chrom/PMBB-Release-2020-2.0_genetic_exome_chr5_GL.vcf.gz|5
v3.0|$P/PMBB-Release-2024-3.0/Exome/pVCF/GL_by_chromosome/PMBB-Release-2024-3.0_genetic_exome_chr5_GL.vcf.gz|chr5
v4.0|$P/PMBB-Release-2026-4.0/Exome/by_chromosome_GL/PMBB-Release-2026-4.0_genetic_exome.gl.chr5.vcf.gz|chr5
EOF
echo done
