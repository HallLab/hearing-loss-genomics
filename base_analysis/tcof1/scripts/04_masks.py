"""One row per TCOF1 variant (union of Freeze17, v2.0, v3.0, v4.0), every mask as a boolean column.

HUI (Hui et al. 2023, PLOS Genet; Daniel's analysis/daniel/scripts/pmbb_exome/only_func_cats_to_include.py):
  annotation : ANNOVAR refGene
  pLOF       : Func = splicing, or exonic frameshift / stopgain (no stoploss), AND gnomAD exome AFR < 0.1% and
               NFE < 0.1% (absent = rare). Here gnomAD v2.1.1 (GRCh38 liftover) stands in for ANNOVAR's
               gnomad_exome; current ANNOVAR splits "frameshift substitution" into insertion / deletion.
  missense   : nonsynonymous SNV with REVEL > 0.6. Daniel's code applies the gnomAD filter to pLOF only
               (Python precedence: (rare and pLOF) or missense), so missense has no gnomAD filter.
  cohort MAF : < 1% (headline degree-HL analysis; plink --max-maf .01). Release-specific, so it is applied
               in 05_carriers.py, not here.

BRAVA: identical to ../znf175_carriers/scripts/03_masks.py (rules imported from analysis/pmbb_hl_brava).

Positive control: Daniel's TCOF1 carriers in the v2 study cohort (data/PMBB_Exome/TCOF1, 7 variants).

Output: results/tcof1_variant_masks.tsv  (variant-level only; no participant data)
"""
from pathlib import Path
import importlib.util
import subprocess
import pandas as pd

BASE = Path("/project/hall/analysis/hearing-loss-genomics")
HERE = Path(__file__).resolve().parents[1]
A, RES = HERE / "data" / "annotation", HERE / "results"
RES.mkdir(exist_ok=True)
RELEASES = ["F17", "v2.0", "v3.0", "v4.0"]
GENE = "TCOF1"

spec = importlib.util.spec_from_file_location(
    "brava", BASE / "analysis/pmbb_hl_brava/phase_2/scripts/01_build_masks.py")
brava = importlib.util.module_from_spec(spec)
spec.loader.exec_module(brava)

HUI_LOF = {"frameshift insertion", "frameshift deletion", "frameshift substitution", "stopgain"}
HUI_GNOMAD = 0.001
HUI_REVEL = 0.6


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


an = pd.read_csv(A / "annovar.hg38_multianno.txt", sep="\t", dtype=str)
v = pd.DataFrame({
    "key": an["Otherinfo6"], "gene_refGene": an["Gene.refGene"], "func_refGene": an["Func.refGene"],
    "exonic_func_refGene": an["ExonicFunc.refGene"], "aachange_refGene": an["AAChange.refGene"],
    "REVEL": an["REVEL_score"].map(f), "AlphaMissense": an["AlphaMissense_score"].map(f),
    "gnomad4_afr": an["gnomad41_exome_AF_afr"].map(f), "gnomad4_nfe": an["gnomad41_exome_AF_nfe"].map(f)})
v["pos"] = v.key.str.split(":").str[1].astype(int)

g2 = pd.read_csv(A / "gnomad_v2.tsv", sep="\t", dtype=str).drop_duplicates("key")
for c in ["AF_afr", "AF_nfe", "AF"]:
    g2[c] = g2[c].map(f)
v = v.merge(g2[["key", "AF_afr", "AF_nfe", "AF"]].rename(
    columns={"AF_afr": "gnomad2_afr", "AF_nfe": "gnomad2_nfe", "AF": "gnomad2_all"}), on="key", how="left")

for r in RELEASES:
    ids = subprocess.run(["/appl/bcftools-1.21/bin/bcftools", "query", "-f", "%ID\n",
                          str(HERE / "data" / f"{r}_tcof1.vcf.gz")], capture_output=True, text=True, check=True).stdout.split()
    v[f"in_{r}"] = v.key.isin(set(ids))

# ---- HUI masks ----
is_gene = v.gene_refGene.str.split(";").map(lambda s: GENE in s if isinstance(s, list) else False)
rare_hui = (v.gnomad2_afr.fillna(0) < HUI_GNOMAD) & (v.gnomad2_nfe.fillna(0) < HUI_GNOMAD)
lof_term = (v.func_refGene == "splicing") | (v.func_refGene.isin(["exonic", "exonic;splicing"])
                                             & v.exonic_func_refGene.isin(HUI_LOF))
v["hui_pLOF"] = is_gene & lof_term & rare_hui
v["hui_missense"] = is_gene & (v.exonic_func_refGene == "nonsynonymous SNV") & (v.REVEL > HUI_REVEL)
v["hui_pLOF_missense"] = v.hui_pLOF | v.hui_missense

# ---- BRaVa masks from the v4 release VEP ----
vep = pd.read_csv(A / "vep_v4.tsv", sep="\t", dtype=str)
vep = vep[(vep.SYMBOL == GENE) & (vep.BIOTYPE == "protein_coding")].copy()
vep["rank"] = (vep.MANE_SELECT.fillna("-").ne("-") * 2) | (vep.CANONICAL == "YES").astype(int)
vep = vep[vep["rank"] > 0].sort_values("rank", ascending=False).drop_duplicates("#Uploaded_variation")
vep["key"] = vep["#Uploaded_variation"].str.replace("chr5_", "5:", regex=False).str.replace("_", ":")
gidx = [vep.columns.get_loc(c) for c in brava.GNOMAD_POPS]


def brava_cat(row, with_am):
    if brava.gnomad_max(row.tolist(), gidx) > brava.GNOMAD_MAX_AF:
        return "common"
    cq, lof = set(row.Consequence.split(",")), row.LoF
    revel, cadd = brava.max_field(row.REVEL_score), brava.max_field(row.CADD_PHRED)
    if lof == "HC":
        return "pLOF"
    if cq & brava.PROTEIN_ALTERING and ((revel is not None and revel >= brava.REVEL_GATE)
                                        or (cadd is not None and cadd >= brava.CADD_GATE)):
        return "pDM"
    if with_am and cq & brava.PROTEIN_ALTERING and row.am_class in brava.AM_DM:
        return "pDM"
    if brava.max_spliceai(row.SpliceAI_pred) >= brava.SPLICEAI_GATE or lof == "LC":
        return "pDM"
    return "other"


vep["brava_cat"] = vep.apply(brava_cat, axis=1, with_am=False)
vep["brava_am_cat"] = vep.apply(brava_cat, axis=1, with_am=True)
vep["LOFTEE"] = vep.LoF
v = v.merge(vep[["key", "brava_cat", "brava_am_cat", "LOFTEE"]], on="key", how="left")
v["in_v4_vep"] = v.brava_cat.notna()
for col, cat in [("brava", "brava_cat"), ("brava_am", "brava_am_cat")]:
    v[f"{col}_pLOF"] = v[cat].eq("pLOF")
    v[f"{col}_pDM"] = v[cat].eq("pDM")
    v[f"{col}_pLOF_pDM"] = v[cat].isin(["pLOF", "pDM"])

# ---- Daniel's TCOF1 variants (plink IDs: SNV chr:pos:ref:alt; indel chr:pos:D|I:len) ----
dan = pd.read_csv(BASE / "data/PMBB_Exome/TCOF1/TCOF1_carriers.txt.gz", sep=r"\s+", dtype=str).iloc[:, 1]
dan = dan[dan.str.startswith("5:")].str.split(":")
v["daniel_TCOF1"] = False
for p in dan:
    pos, a, b = int(p[1]), p[2], p[3]
    if a in "ID":   # indel: the normalised VCF anchor sits at pos or pos-1
        hit = v.pos.isin([pos - 1, pos]) & (v.key.str.split(":").str[2].str.len() != v.key.str.split(":").str[3].str.len())
        hit &= (v.key.str.split(":").str[3].str.len() > v.key.str.split(":").str[2].str.len()) == (a == "I")
    else:
        hit = v.key == f"5:{pos}:{a}:{b}"
    v.loc[hit, "daniel_TCOF1"] = True

v.to_csv(RES / "tcof1_variant_masks.tsv", sep="\t", index=False)

masks = ["hui_pLOF", "hui_missense", "hui_pLOF_missense", "brava_pLOF", "brava_pDM", "brava_pLOF_pDM",
         "brava_am_pLOF", "brava_am_pDM", "brava_am_pLOF_pDM"]
print(f"variants: {len(v)} | {GENE} (refGene): {int(is_gene.sum())} | in v4 VEP: {int(v.in_v4_vep.sum())}")
summ = pd.DataFrame({m: [int((v[m] & v[f'in_{r}']).sum()) for r in RELEASES] + [int(v[m].sum())] for m in masks},
                    index=[f"in {r}" for r in RELEASES] + ["union"]).T
print("\nvariants per mask (before cohort MAF):\n" + summ.to_string())
print(f"\nDaniel's TCOF1 variants: {dan.size} IDs -> matched {int(v.daniel_TCOF1.sum())} keys")
print(v[v.daniel_TCOF1][["key", "func_refGene", "exonic_func_refGene", "REVEL", "hui_pLOF_missense",
                          "in_v2.0", "brava_cat", "LOFTEE"]].to_string(index=False))
