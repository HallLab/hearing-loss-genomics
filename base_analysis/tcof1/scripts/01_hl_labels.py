"""Hearing loss (phecode 389) case / control labels per PMBB exome release, PheWAS rule.

Rule (same machinery as ../tinnitus_park_codes, which validated it against PheWAS::createPhenotypes):
  ICD -> phecode via Phecode Map 1.2, rolled up. Phecode 389 = itself + 389.1 (sensorineural),
  389.2 (conductive), 389.3 (deafness), 389.4 (tinnitus), 389.5 (other) -> 162 ICD codes.
  case     = any of them on >= 2 DISTINCT dates (dates pooled across codes)
  control  = no 389.x code on any date AND none of PheWAS::phecode_exclude for 389 (phecode 388,
             389.1-389.5) -> 185 ICD codes
  excluded = everyone else (one date only, or an exclusion-range code)

This is NOT Hui et al. 2023's case definition (audiogram-confirmed SNHL / degree of HL 0-4, which exists
for v2 only). Phecode 389 is used so every release gets the same definition.

Input : ../tinnitus_park_codes/data/<release>.<source>.excl.tsv (its 01 extraction; the coarse prefix
        filter there covers all 185 codes, checked 2026-11-18).
Output: data/labels/<rel>.tsv (id, hl_389; genotyped participants; gitignored)
        results/hl_389_labels_by_release.tsv (counts only)
"""
from pathlib import Path
import pandas as pd

BASE = Path("/project/hall/analysis/hearing-loss-genomics")
HERE = Path(__file__).resolve().parents[1]
D, RES = HERE / "data", HERE / "results"
(D / "labels").mkdir(parents=True, exist_ok=True)
RES.mkdir(exist_ok=True)
TIN = BASE / "base_analysis/tinnitus_park_codes/data"
MAPS = BASE / "analysis/chapter_2_v2/results"   # exported from R PheWAS (chapter_2_v2 NB01)
P = Path("/static/PMBB")
SUB = ["389", "389.1", "389.2", "389.3", "389.4", "389.5"]
EXCL = {"388"} | set(SUB)                         # PheWAS::phecode_exclude for 389 (+ 389 itself)
F17_DEMO = P / "PMBB_Freeze17/phenotype/PMBB_Geno_Demographics_Deidentified_012020.csv"
# tag -> (extract prefixes, participant file, id column, exome .fam)
RELEASES = {
    "F17": (["F17.icd"], None, None,
            P / "PMBB_Freeze17/genotype/exome/all_variants/UPENN_Freeze_One_GRCh38.GL.pVCF.biallelic.fam"),
    "v2.0": (["v2.0.icd"], P / "PMBB-Release-2020-2.0/Phenotype/2.0/PMBB-Release-2020-2.0_phenotype_demographics.txt",
             "PMBB_ID", P / "PMBB-Release-2020-2.0/Exome/PMBB-Release-2020-V2.0_genetic_exome.fam"),
    "v3.0": (["v3.0.cond", "v3.0.obs"], P / "PMBB-Release-2024-3.0/Phenotypes/3.0/PMBB-Release-2024-3.0_phenotype_person.txt",
             "person_id", P / "PMBB-Release-2024-3.0/Exome/pVCF/GL_all_variants/PMBB-Release-2024-3.0_genetic_exome_GL.fam"),
    "v4.0": (["v4.0.cond", "v4.0.obs"], P / "PMBB-Release-2026-4.0/Phenotype/4.0/PMBB-Release-2026-4.0_phenotype_person.txt",
             "person_id", P / "PMBB-Release-2026-4.0/Exome/all_variants_GL/PMBB-Release-2026-4.0_genetic_exome.gl.all_chromosomes.fam"),
}

m = pd.read_csv(MAPS / "phecode_map12.csv", dtype=str)
r = pd.read_csv(MAPS / "phecode_rollup_map.csv", dtype=str).rename(columns={"code": "phecode"})
mr = m.merge(r, on="phecode")
CASE_CODES = set(mr.loc[mr.phecode_unrolled == "389", "code"])
EXCL_CODES = set(mr.loc[mr.phecode_unrolled.isin(EXCL), "code"])
SUB_OF = mr[mr.phecode_unrolled == "389"].set_index("code").phecode.to_dict()   # ICD -> leaf phecode
print(f"case codes {len(CASE_CODES)}, exclusion codes {len(EXCL_CODES)}")


def load(prefixes):
    parts = [pd.read_csv(TIN / f"{p}.excl.tsv", sep="\t", header=None, names=["id", "date", "code"],
                         dtype=str, lineterminator="\n") for p in prefixes]
    d = pd.concat(parts).dropna()
    d["date"] = d.date.str.strip().str[:10]
    d["code"] = d.code.str.strip().str.upper()
    return d.drop_duplicates(["id", "date", "code"])


def genotyped(rel, fam):
    g = set(pd.read_csv(fam, sep=r"\s+", header=None, usecols=[1], dtype=str)[1])
    if rel != "F17":
        return g
    demo = pd.read_csv(F17_DEMO, dtype=str, usecols=["GENO_ID", "PT_ID"])
    return set(demo[demo.GENO_ID.isin(g)].PT_ID.dropna())          # Freeze One WES, as PT_ID (9,249)


rows = {}
for rel, (prefixes, pfile, pcol, fam) in RELEASES.items():
    geno = genotyped(rel, fam)
    pop = geno if pfile is None else set(pd.read_csv(pfile, sep="\t", usecols=[pcol], dtype=str)[pcol]) & geno
    d = load(prefixes)
    d = d[d.id.isin(pop)]
    hl = d[d.code.isin(CASE_CODES)]
    nd = hl.drop_duplicates(["id", "date"]).groupby("id").size()
    cases = set(nd[nd >= 2].index)
    controls = pop - set(d.loc[d.code.isin(EXCL_CODES), "id"])
    lab = pd.Series("excluded", index=sorted(pop), name="hl_389")
    lab[lab.index.isin(controls)] = "control"
    lab[lab.index.isin(cases)] = "case"
    lab.rename_axis("id").to_csv(D / "labels" / f"{rel}.tsv", sep="\t")
    # which leaf phecodes the cases carry (a case can carry several)
    leaf = hl[hl.id.isin(cases)].assign(leaf=lambda x: x.code.map(SUB_OF)).drop_duplicates(["id", "leaf"])
    only_tin = leaf.groupby("id").leaf.agg(set).map(lambda s: s == {"389.4"}).sum()
    rows[rel] = {"genotyped participants": len(pop), "cases (389, >=2 dates)": len(cases),
                 "controls": len(controls), "excluded": len(pop) - len(cases) - len(controls),
                 "excluded: 389.x on 1 date only": int((nd == 1).sum()),
                 **{f"cases with {s}": int((leaf.leaf == s).sum()) for s in SUB},
                 "cases whose only 389.x is tinnitus (389.4)": int(only_tin)}

tab = pd.DataFrame(rows)
tab.to_csv(RES / "hl_389_labels_by_release.tsv", sep="\t")
print(tab.to_string())
