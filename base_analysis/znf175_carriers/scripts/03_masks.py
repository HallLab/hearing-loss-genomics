"""One row per ZNF175 variant (union of Freeze17, v2.0, v3.0, v4.0), every mask as a boolean column.

PARK (Park et al. 2021, Nat Med, Methods "Variant annotation and selection"):
  annotation : ANNOVAR + RefSeq (refGene)
  pLOF       : frameshift insertion/deletion, stopgain, stoploss, canonical splice site (Func = splicing)
  missense   : nonsynonymous SNV with REVEL >= 0.5
  frequency  : MAF <= 0.1% in gnomAD v2, per ancestry. Park tested EUR and AFR, so a variant enters if
               it is rare in BOTH gnomAD v2 NFE and AFR (absent from gnomAD = rare). Table S23 confirms
               this is per-ancestry, not global: E40fs is 0.25% overall but rare in AFR and NFE, and is in.
  Differences we cannot remove: ANNOVAR 2025 + current RefSeq vs ANNOVAR 2018Apr16; gnomAD v2 via the
  GRCh38 liftover.

BRAVA (identical rules to analysis/pmbb_hl_brava, imported from its 01_build_masks.py, not re-typed):
  one transcript (MANE Select > CANONICAL), gnomAD v4 exome continental AF <= 1%, then
  pLOF = LOFTEE HC; pDM = protein-altering with REVEL >= 0.773 or CADD >= 28.1, or SpliceAI >= 0.2,
  or LOFTEE LC; brava_am adds AlphaMissense likely_pathogenic/pathogenic to pDM.
  Source: the PMBB v4 release VEP. Variants absent from v4 have no BRaVa call (NaN, reported).

Output: results/znf175_variant_masks.tsv  (variant-level only; no participant data)
"""
from pathlib import Path
import importlib.util
import subprocess
import openpyxl
import pandas as pd

BASE = Path("/project/hall/analysis/hearing-loss-genomics")
HERE = Path(__file__).resolve().parents[1]
A, RES = HERE / "data" / "annotation", HERE / "results"
RES.mkdir(exist_ok=True)
RELEASES = ["F17", "v2.0", "v3.0", "v4.0"]

spec = importlib.util.spec_from_file_location(
    "brava", BASE / "analysis/pmbb_hl_brava/phase_2/scripts/01_build_masks.py")
brava = importlib.util.module_from_spec(spec)
spec.loader.exec_module(brava)

PARK_LOF = {"frameshift insertion", "frameshift deletion", "stopgain", "stoploss"}
PARK_MAF = 0.001
REVEL_PARK = 0.5


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


# ---- ANNOVAR (refGene, dbNSFP 4.7a, gnomAD 4.1) ----
an = pd.read_csv(A / "annovar.hg38_multianno.txt", sep="\t", dtype=str)
an["key"] = an["Otherinfo6"]  # VCF ID column = 19:pos:ref:alt
v = pd.DataFrame({
    "key": an.key, "gene_refGene": an["Gene.refGene"], "func_refGene": an["Func.refGene"],
    "exonic_func_refGene": an["ExonicFunc.refGene"], "aachange_refGene": an["AAChange.refGene"],
    "REVEL": an["REVEL_score"].map(f), "AlphaMissense": an["AlphaMissense_score"].map(f),
    "AlphaMissense_pred": an["AlphaMissense_pred"],
    "gnomad4_afr": an["gnomad41_exome_AF_afr"].map(f), "gnomad4_nfe": an["gnomad41_exome_AF_nfe"].map(f)})

# ---- gnomAD v2.1.1 exomes (liftover) ----
g2 = pd.read_csv(A / "gnomad_v2.tsv", sep="\t", dtype=str).drop_duplicates("key")
for c in ["AF_afr", "AF_amr", "AF_nfe", "AF"]:
    g2[c] = g2[c].map(f)
v = v.merge(g2[["key", "AF_afr", "AF_nfe", "AF"]].rename(
    columns={"AF_afr": "gnomad2_afr", "AF_nfe": "gnomad2_nfe", "AF": "gnomad2_all"}), on="key", how="left")
v["in_gnomad2"] = v.gnomad2_all.notna()

# ---- presence per release ----
for r in RELEASES:
    ids = subprocess.run(["/appl/bcftools-1.21/bin/bcftools", "query", "-f", "%ID\n",
                          str(HERE / "data" / f"{r}_znf175.vcf.gz")], capture_output=True, text=True, check=True).stdout.split()
    v[f"in_{r}"] = v.key.isin(set(ids))

# ---- PARK masks ----
rare_park = (v.gnomad2_afr.fillna(0) <= PARK_MAF) & (v.gnomad2_nfe.fillna(0) <= PARK_MAF)
is_znf = v.gene_refGene.str.contains("ZNF175", na=False)
v["park_pLOF_term"] = is_znf & (v.exonic_func_refGene.isin(PARK_LOF) | (v.func_refGene == "splicing"))
v["park_missense_term"] = is_znf & (v.exonic_func_refGene == "nonsynonymous SNV") & (v.REVEL >= REVEL_PARK)
v["park_pLOF"] = v.park_pLOF_term & rare_park
v["park_missense"] = v.park_missense_term & rare_park
v["park_pLOF_missense"] = v.park_pLOF | v.park_missense

# ---- BRaVa masks from the v4 release VEP (one transcript per variant) ----
vep = pd.read_csv(A / "vep_v4.tsv", sep="\t", dtype=str)
vep = vep[(vep.SYMBOL == "ZNF175") & (vep.BIOTYPE == "protein_coding")].copy()
vep["rank"] = (vep.MANE_SELECT.fillna("-").ne("-") * 2) | (vep.CANONICAL == "YES").astype(int)
vep = vep[vep["rank"] > 0].sort_values("rank", ascending=False).drop_duplicates("#Uploaded_variation")
vep["key"] = vep["#Uploaded_variation"].str.replace("chr19_", "19:", regex=False).str.replace("_", ":")
gidx = [vep.columns.get_loc(c) for c in brava.GNOMAD_POPS]


def brava_cat(row, with_am):
    vals = row.tolist()
    if brava.gnomad_max(vals, gidx) > brava.GNOMAD_MAX_AF:
        return "common"
    cq, lof = set(row.Consequence.split(",")), row.LoF
    revel, cadd = brava.max_field(row.REVEL_score), brava.max_field(row.CADD_PHRED)
    ds = brava.max_spliceai(row.SpliceAI_pred)
    if lof == "HC":
        return "pLOF"
    if cq & brava.PROTEIN_ALTERING and ((revel is not None and revel >= brava.REVEL_GATE)
                                        or (cadd is not None and cadd >= brava.CADD_GATE)):
        return "pDM"
    if with_am and cq & brava.PROTEIN_ALTERING and row.am_class in brava.AM_DM:
        return "pDM"
    if ds >= brava.SPLICEAI_GATE or lof == "LC":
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

# ---- Park Table S23: the 9 ZNF175 pLOFs Park used (hg19 -> matched by HGVS c.) ----
wb = openpyxl.load_workbook(BASE / "base_analysis/park_paper/NIHMS1768013-supplement-1768013_Sup_Tab.xlsx", read_only=True)
s23 = [r for r in wb["Table S23"].iter_rows(values_only=True) if r[0] == "ZNF175"]
park_c = {r[9].split(":")[3]: (r[10], round(r[14] * 21800)) for r in s23}  # c. -> (AA change, PMBB allele count)
v["park_S23"] = v.aachange_refGene.fillna("").map(
    lambda s: next((park_c[c][0] for c in park_c if f":{c}:" in s + ":"), None))
v["park_S23_PMBB_AC"] = v.park_S23.map({aa: ac for aa, ac in park_c.values()})

v.to_csv(RES / "znf175_variant_masks.tsv", sep="\t", index=False)

# ---- summary ----
masks = ["park_pLOF", "park_missense", "park_pLOF_missense", "brava_pLOF", "brava_pDM", "brava_pLOF_pDM",
         "brava_am_pLOF", "brava_am_pDM", "brava_am_pLOF_pDM"]
print(f"variants: {len(v)} | in v4 VEP (BRaVa-callable): {int(v.in_v4_vep.sum())} | in gnomAD v2: {int(v.in_gnomad2.sum())}")
summ = pd.DataFrame({m: [int((v[m] & v[f'in_{r}']).sum()) for r in RELEASES] + [int(v[m].sum())] for m in masks},
                    index=[f"in {r}" for r in RELEASES] + ["union"]).T
print("\nvariants per mask:\n" + summ.to_string())
print(f"\nPark pLOF by term only (no MAF): {int(v.park_pLOF_term.sum())}; removed by gnomAD v2 MAF: "
      f"{int((v.park_pLOF_term & ~v.park_pLOF).sum())}")
print(f"BRaVa-uncallable park_pLOF (absent from v4): {int((v.park_pLOF & ~v.in_v4_vep).sum())}")
print("\nPark Table S23 positive control (9 pLOFs):")
hit = v[v.park_S23.notna()]
print(hit[["key", "park_S23", "park_S23_PMBB_AC", "exonic_func_refGene", "park_pLOF", "in_F17", "brava_cat", "LOFTEE"]].to_string(index=False))
print(f"  matched {hit.park_S23.nunique()}/9; missing: {sorted(set(a for a, _ in park_c.values()) - set(hit.park_S23))}")
