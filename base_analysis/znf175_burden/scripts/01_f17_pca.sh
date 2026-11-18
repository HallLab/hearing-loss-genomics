#!/bin/bash
#BSUB -J f17_pca
#BSUB -n 8
#BSUB -M 48000
#BSUB -R "rusage[mem=48000]"
#BSUB -W 12:00
#
# Freeze17 ships no PCA, no ancestry calls and no relatedness. This builds all three from
# the Freeze17 exome, so the burden model can match Park's (age, age2, sex, 10 PCs; EUR and
# AFR separately; related pairs removed).
#
#   1. F17 common SNPs (MAF >= 5%, missingness <= 2%), long-range LD regions removed,
#      LD-pruned (200/50/0.1). Variant IDs = chr:pos:<alleles sorted> so they match v4.
#   2. Reference panel = labelled PMBB v4 exomes (all EAS/SAS/AMR, 1,500 EUR, 1,500 AFR;
#      labels = the release's HapMap3-based Class), restricted to the same SNPs.
#   3. Joint PCA (F17 + reference)  -> data/pca/joint.eigenvec   (for ancestry, 02_*.py)
#      F17-only PCA, 20 PCs         -> data/pca/f17.eigenvec     (covariates)
#      F17 KING, 3rd degree         -> data/pca/f17_king.king.cutoff.in.id (unrelated set)
#
# Run from base_analysis/znf175_burden (the #BSUB lines are only read with `bsub < script`):
#   bsub -J f17_pca -n 8 -M 48000 -R "rusage[mem=48000]" -W 12:00 -o logs/01_f17_pca.%J.log bash scripts/01_f17_pca.sh
set -euo pipefail
P2=/appl/plink2-20240804/plink2
P1=/appl/plink-1.90Beta6.18/plink
F17=/static/PMBB/PMBB_Freeze17/genotype/exome/PASS_variants/UPENN_Freeze_One_GRCh38.GL.PASS.pVCF.biallelic
V4=/project/hall/analysis/hearing-loss-genomics/analysis/elena/rarevariant_geneburden/plink_deduplicated
ANC=/static/PMBB/PMBB-Release-2026-4.0/Exome/PCA/combined/PMBB-Release-2026-4.0_genetic_exome.commonsnps.samples_ancestries.tsv
D=data/pca
T=8
mkdir -p $D

# long-range LD regions, GRCh38 (approximate; HLA, chr8 inversion, 17q21, LCT)
printf '6\t25500000\t33500000\tHLA\n8\t8000000\t12000000\tinv8\n17\t45000000\t46500000\t17q21\n2\t134500000\t137000000\tLCT\n' > $D/longld.txt

# 1. F17: common SNPs, pruned
$P2 --bfile $F17 --threads $T --autosome --snps-only just-acgt --max-alleles 2 \
    --set-all-var-ids '@:#:$1:$2' --new-id-max-allele-len 1 --rm-dup exclude-all \
    --geno 0.02 --maf 0.05 --exclude range $D/longld.txt \
    --indep-pairwise 200 50 0.1 --out $D/f17_prune
$P2 --bfile $F17 --threads $T --autosome --snps-only just-acgt --max-alleles 2 \
    --set-all-var-ids '@:#:$1:$2' --new-id-max-allele-len 1 --rm-dup exclude-all \
    --extract $D/f17_prune.prune.in --make-bed --out $D/f17_pruned

# 2. reference panel from v4
awk -F'\t' 'NR>1 && ($4=="EAS"||$4=="SAS"||$4=="AMR") {print $2"\t"$2"\t"$4}' $ANC > $D/ref_keep.tsv
for A in EUR AFR; do
  awk -F'\t' -v a=$A 'NR>1 && $4==a {print $2"\t"$2"\t"$4}' $ANC | shuf --random-source=<(yes) -n 1500 >> $D/ref_keep.tsv
done
cut -f1,2 $D/ref_keep.tsv > $D/ref_keep.id
: > $D/ref_merge.txt
for C in $(seq 1 22); do
  $P2 --bfile $V4/chr${C}_deduplicated --threads $T --keep $D/ref_keep.id \
      --snps-only just-acgt --max-alleles 2 \
      --set-all-var-ids '@:#:$1:$2' --new-id-max-allele-len 1 --rm-dup exclude-all \
      --extract $D/f17_prune.prune.in --make-bed --out $D/ref_chr$C
  echo $D/ref_chr$C >> $D/ref_merge.txt
done
$P1 --merge-list $D/ref_merge.txt --make-bed --out $D/ref
rm -f $D/ref_chr*

# 3. intersect, merge, PCA
cut -f2 $D/ref.bim | sort > $D/_a; cut -f2 $D/f17_pruned.bim | sort > $D/_b
comm -12 $D/_a $D/_b > $D/common.snps; rm $D/_a $D/_b
echo "common pruned SNPs: $(wc -l < $D/common.snps)"
$P2 --bfile $D/f17_pruned --extract $D/common.snps --make-bed --out $D/f17_common
$P2 --bfile $D/ref --extract $D/common.snps --make-bed --out $D/ref_common
$P1 --bfile $D/f17_common --bmerge $D/ref_common --make-bed --out $D/joint
$P2 --bfile $D/joint --threads $T --pca 10 --out $D/joint
$P2 --bfile $D/f17_pruned --threads $T --pca 20 --out $D/f17
$P2 --bfile $D/f17_pruned --threads $T --king-cutoff 0.0884 --out $D/f17_king
echo done
