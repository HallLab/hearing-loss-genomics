"""Variant masks from the AoU VAT (VEP-style consequences), translated from the PMBB ANNOVAR rules.

    python scripts/04_masks.py ZNF175        (or TCOF1)

A variant qualifies if ANY transcript of the gene has the consequence (ANNOVAR refGene reports the most
severe transcript, so this matches it).
  park_pLOF        frameshift / stop_gained / stop_lost / splice_donor / splice_acceptor; gnomAD AFR and
                   NFE <= 0.1% (absent = rare)                                       [Park 2021, ZNF175]
  park_missense    missense with REVEL >= 0.5, same frequency rule
  hui_pLOF         frameshift / stop_gained / splice_donor / splice_acceptor; gnomAD AFR and NFE < 0.1%
  hui_missense     missense with REVEL > 0.6 (no gnomAD filter, as in Daniel's code)  [Hui 2023, TCOF1]
  hui_*            also need AoU cohort MAF < 1% (from 02's AF)
Not here: BRaVa. It needs LOFTEE (HC/LC) and AlphaMissense, which the VAT does not carry; it waits for a
VEP + LOFTEE run inside the Workbench.

Differences from PMBB to keep in mind: VAT gnomAD is the version the CDR ships (check 00_discover), not
gnomAD v2 exomes; VEP "splice_donor/acceptor" (+/-2 bp) stands in for ANNOVAR "splicing" (same +/-2 bp).

Output: out/<gene>_masks.tsv (key + one boolean column per mask). Variant-level only.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import config as C

gene = sys.argv[1]
vat = pd.read_csv(f"{C.OUT}/vat_windows.tsv", sep="\t", dtype=str, low_memory=False)
need = ["contig", "position", "ref_allele", "alt_allele", "gene_symbol", "consequence", "revel",
        "gnomad_afr_af", "gnomad_nfe_af"]
miss = [c for c in need if c not in vat.columns]
if miss:
    sys.exit(f"VAT lacks {miss}; map them from the columns 00_discover printed. Have: {list(vat.columns)}")
vat = vat[vat.gene_symbol == gene].copy()
vat["key"] = (vat.contig.str.replace("chr", "", regex=False) + ":" + vat.position + ":"
              + vat.ref_allele + ":" + vat.alt_allele)
num = lambda s: pd.to_numeric(s, errors="coerce")
vat["revel"], vat["afr"], vat["nfe"] = num(vat.revel), num(vat.gnomad_afr_af), num(vat.gnomad_nfe_af)
cq = vat.consequence.fillna("")
has = lambda terms: cq.apply(lambda s: bool(set(s.replace("&", ",").split(",")) & terms))

LOF_PARK = {"frameshift_variant", "stop_gained", "stop_lost", "splice_donor_variant", "splice_acceptor_variant"}
LOF_HUI = LOF_PARK - {"stop_lost"}
vat["park_pLOF"] = has(LOF_PARK) & (vat.afr.fillna(0) <= 0.001) & (vat.nfe.fillna(0) <= 0.001)
vat["park_missense"] = has({"missense_variant"}) & (vat.revel >= 0.5) & (vat.afr.fillna(0) <= 0.001) \
    & (vat.nfe.fillna(0) <= 0.001)
vat["hui_pLOF"] = has(LOF_HUI) & (vat.afr.fillna(0) < 0.001) & (vat.nfe.fillna(0) < 0.001)
vat["hui_missense"] = has({"missense_variant"}) & (vat.revel > 0.6)

M = ["park_pLOF", "park_missense", "hui_pLOF", "hui_missense"]
v = vat.groupby("key")[M].any().reset_index()          # any transcript
af = pd.read_csv(f"{C.OUT}/{gene}_variants.tsv", sep="\t", dtype={"key": str}).set_index("key").AF
maf = v.key.map(af).astype(float).fillna(0)
maf = np.minimum(maf, 1 - maf)
for m in ["hui_pLOF", "hui_missense"]:
    v[m] &= maf < 0.01
v["park_pLOF_missense"] = v.park_pLOF | v.park_missense
v["hui_pLOF_missense"] = v.hui_pLOF | v.hui_missense
v.to_csv(f"{C.OUT}/{gene}_masks.tsv", sep="\t", index=False)
print(gene, "VAT variants:", len(v), "| per mask:", {m: int(v[m].sum()) for m in v.columns[1:]})
