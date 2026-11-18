#!/usr/bin/env bash
# Annotate the UNION of ZNF175 variants (Freeze17, v2.0, v3.0, v4.0) once. Masks are applied later
# as filters on this one table (03_masks.py), so adding a mask never means re-annotating.
#
#   ANNOVAR refGene             -> RefSeq consequence (Park: ANNOVAR 2018Apr16 + RefSeq)
#   ANNOVAR dbnsfp47a -> REVEL, AlphaMissense (Park's missense: REVEL >= 0.5)
#   ANNOVAR gnomad41_exome      -> gnomAD v4.1 per-ancestry AF (reference only)
#   gnomAD v2.1.1 exomes (GRCh38 liftover, Ritchie lab copy) -> AFR / AMR / NFE AF, the source Park used
#   PMBB v4 release VEP (LOFTEE, SpliceAI, CADD, REVEL, AM, MANE) -> BRaVa mask, as in analysis/pmbb_hl_brava
#
# Outputs in data/annotation/ (variant-level, no participant data).
set -euo pipefail
source /etc/profile.d/modules.sh 2>/dev/null || source /appl/Modules/5.3.1/init/bash
HERE="$(cd "$(dirname "$0")/.." && pwd)"
D="$HERE/data"; A="$D/annotation"; mkdir -p "$A"
START=51571283; END=51592510
GNOMAD2=/project/ritchie/datasets/gnomAD/gnomAD_v2_v3/gnomad.exomes.r2.1.1.sites.liftover_grch38.vc_info.txt.gz
VEP4=/static/PMBB/PMBB-Release-2026-4.0/Exome/vep_annotations/PMBB-Release-2026-4.0_genetic_exome.vep_annotations.chr19.tsv
HUMANDB=/project/ritchie/datasets/annovar_dbs/humandb

# 1) union of variant keys (19:pos:ref:alt), '*' (spanning deletion) alleles dropped
module load htslib/1.21 bcftools/1.21
for r in F17 v2.0 v3.0 v4.0; do bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$D/${r}_znf175.vcf.gz"; done \
  | awk '$4!="*"' | sort -u -k2,2n -k3,3 -k4,4 > "$A/union.tsv"
{ echo '##fileformat=VCFv4.2'; echo '##contig=<ID=19>'; printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
  awk -v OFS='\t' '{print $1,$2,$1":"$2":"$3":"$4,$3,$4,".",".","."}' "$A/union.tsv"; } > "$A/union.vcf"
echo "[$(date +%T)] union: $(wc -l < "$A/union.tsv") variants"

# 2) ANNOVAR: refGene (gene-based) + dbNSFP 4.7a + gnomAD 4.1 exome
module purge; module load annovar/2025
table_annovar.pl "$A/union.vcf" "$HUMANDB" -buildver hg38 -out "$A/annovar" \
  -protocol refGene,dbnsfp47a,gnomad41_exome -operation g,f,f \
  -vcfinput -nastring . -polish
echo "[$(date +%T)] ANNOVAR done"

# 3) gnomAD v2.1.1 exomes (liftover) in the window: AC/AN for AFR, AMR, NFE + overall
zcat "$GNOMAD2" | awk -F'\t' -v s=$START -v e=$END -v OFS='\t' '
  NR==1 { for (i=1;i<=NF;i++) h[$i]=i
          print "key","AF_afr","AF_amr","AF_nfe","AF","AN"; next }
  $1=="chr19" && $2>=s && $2<=e {
    print "19:"$2":"$4":"$5, ($h["AN_afr"]>0?$h["AC_afr"]/$h["AN_afr"]:"."), ($h["AN_amr"]>0?$h["AC_amr"]/$h["AN_amr"]:"."),
          ($h["AN_nfe"]>0?$h["AC_nfe"]/$h["AN_nfe"]:"."), ($h["AN"]>0?$h["AC"]/$h["AN"]:"."), $h["AN"] }
  ' > "$A/gnomad_v2.tsv"   # full scan: a liftover file is not guaranteed to be position-sorted
echo "[$(date +%T)] gnomAD v2: $(($(wc -l < "$A/gnomad_v2.tsv")-1)) sites in window"

# 4) PMBB v4 release VEP rows in the window (all transcripts; one is chosen in 03_masks.py)
awk -F'\t' -v s=$START -v e=$END '
  NR==1 { for (i=1;i<=NF;i++) h[$i]=i; print; next }
  { bp=$h["bp_location"]+0; if (bp>=s && bp<=e) print }' "$VEP4" > "$A/vep_v4.tsv"   # full scan, no sort assumption
echo "[$(date +%T)] v4 VEP: $(($(wc -l < "$A/vep_v4.tsv")-1)) rows in window"
echo done
