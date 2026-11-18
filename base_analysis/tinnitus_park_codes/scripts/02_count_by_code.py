"""Tinnitus (phecode 389.4) cases/controls per ICD code and PMBB release — Park et al. 2021 rule.

Park (Nat Med 2021, Methods): ICD -> phecode via Phecode Map 1.2 (R PheWAS); case = the
diagnosis on >= 2 DISTINCT dates; control = never had the code AND not under the PheWAS
control-exclusion criteria; everyone else (1 date only, or exclusion-range codes) = excluded.

PheWAS::phecode_exclude for 389.4 = phecodes 388, 389, 389.1, 389.2, 389.3, 389.5. Mapped back
to ICD through phecode_map + phecode_rollup_map -> 186 ICD codes (55 ICD-9 + 131 ICD-10).
A control must have NONE of those codes on any date (and no 389.4 code on any date).
Validated against createPhenotypes on the Freeze17 11K WES (131 cases / 8,409 controls).

Per-code rows : participants with THAT code on >= 2 distinct dates (not additive across codes).
Case row      : ANY in-map code on >= 2 distinct dates (dates pooled across codes).
"with genotype": restricted to the release's genotyped samples — exome .fam for Freeze17, v2, v3,
                v4 (v2.1-2.3 are phenotype-only refreshes: v2.0 exome); imputed array for the v1
                releases, which have no exome.

Input : data/<release>.<source>[.excl].tsv (01_extract_tinnitus_rows.sh). Output: aggregate counts.
"""
from pathlib import Path
import subprocess
import pandas as pd

BASE = Path("/project/hall/analysis/hearing-loss-genomics")
HERE = Path(__file__).resolve().parents[1]
DATA, RES = HERE / "data", HERE / "results"
RES.mkdir(exist_ok=True)
P = Path("/static/PMBB")
MAPS = BASE / "analysis/chapter_2_v2/results"  # exported from the R PheWAS package (chapter_2_v2 NB01)
BCFTOOLS = "/appl/bcftools-1.21/bin/bcftools"

PARK_CODES = ["388.3", "388.30", "388.31", "388.32", "H93.1", "H93.11", "H93.12", "H93.13", "H93.19"]
PULSATILE = ["H93.A", "H93.A1", "H93.A2", "H93.A3", "H93.A9"]  # ExPRSweb/MGI ICD-10-CM map only
EXCL_PHECODES = {"388", "389", "389.1", "389.2", "389.3", "389.5", "389.4"}  # PheWAS::phecode_exclude
DESC = {"388.3": "Tinnitus (category)", "388.30": "Tinnitus, unspecified", "388.31": "Subjective tinnitus",
        "388.32": "Objective tinnitus", "H93.1": "Tinnitus (category)", "H93.11": "Tinnitus, right ear",
        "H93.12": "Tinnitus, left ear", "H93.13": "Tinnitus, bilateral", "H93.19": "Tinnitus, unspecified ear",
        "H93.A": "Pulsatile tinnitus (category)", "H93.A1": "Pulsatile tinnitus, right ear",
        "H93.A2": "Pulsatile tinnitus, left ear", "H93.A3": "Pulsatile tinnitus, bilateral",
        "H93.A9": "Pulsatile tinnitus, unspecified ear"}

# Park et al. Table S18, phecode 389.4. PMBB = Freeze One discovery; PMBB2 = 6,432 African-American
# individuals exome-sequenced by Regeneron (a subset of the v2 exome), so it goes under v2.0.
PARK = {"Freeze17 (Park, 11K WES)": (118, 9397), "v2.0": (144, 5668)}

V2 = P / "PMBB-Release-2020-2.0/Phenotype"
V2_EXOME = P / "PMBB-Release-2020-2.0/Exome/PMBB-Release-2020-V2.0_genetic_exome.fam"
F17_DEMO = P / "PMBB_Freeze17/phenotype/PMBB_Geno_Demographics_Deidentified_012020.csv"
# label -> (extract prefixes, participant list file, id column, genotype source)
RELEASES = {
    "Freeze17 (Park, all)": (["F17.icd"], F17_DEMO, "PT_ID", "f17"),
    "Freeze17 (Park, 11K WES)": (["F17.icd"], "f17", None, "f17"),
    "v1 2017": (["v1_2017.icd"], P / "PMBB-Release-2017-V1.0/Phenotype/PMBB-Release-2017-V1.0_phenotype_demographics.txt", "PMBB_ID", "imp:2017-V1.0"),
    "v1 2020": (["v1_2020.icd"], P / "PMBB-Release-2020-V1.0/Phenotype/PMBB-Release-2020-V1.0_phenotype_demographics.txt", "PMBB_ID", "imp:2020-V1.0"),
    "v2.0": (["v2.0.icd"], V2 / "2.0/PMBB-Release-2020-2.0_phenotype_demographics.txt", "PMBB_ID", V2_EXOME),
    "v2.1": (["v2.1.icd"], V2 / "2.1/PMBB-Release-2020-2.1_phenotype_demographics.txt", "PMBB_ID", V2_EXOME),
    "v2.2": (["v2.2.icd"], V2 / "2.2/PMBB-Release-2020-2.2_phenotype_covariates.txt", "PMBB_ID", V2_EXOME),
    "v2.3": (["v2.3.icd", "v2.3.obs"], V2 / "2.3/PMBB-Release-2020-2.3_phenotype_demographics.txt", "PMBB_ID", V2_EXOME),
    "v3.0": (["v3.0.cond", "v3.0.obs"], P / "PMBB-Release-2024-3.0/Phenotypes/3.0/PMBB-Release-2024-3.0_phenotype_person.txt", "person_id",
             P / "PMBB-Release-2024-3.0/Exome/pVCF/GL_all_variants/PMBB-Release-2024-3.0_genetic_exome_GL.fam"),
    "v4.0": (["v4.0.cond", "v4.0.obs"], P / "PMBB-Release-2026-4.0/Phenotype/4.0/PMBB-Release-2026-4.0_phenotype_person.txt", "person_id",
             P / "PMBB-Release-2026-4.0/Exome/all_variants_GL/PMBB-Release-2026-4.0_genetic_exome.gl.all_chromosomes.fam"),
}


def population(path, col):
    sep = "," if str(path).endswith(".csv") else "\t"
    return set(pd.read_csv(path, sep=sep, usecols=[col], dtype=str)[col].dropna())


def wes_11k():
    """Freeze One WES participants (Park's PMBB cohort), as PT_IDs — same chain as chapter_2_v2 NB01."""
    fz = P / "PMBB_Freeze17"
    fam = pd.read_csv(fz / "genotype/exome/all_variants/UPENN_Freeze_One_GRCh38.GL.pVCF.biallelic.fam",
                      sep=r"\s+", header=None, usecols=[1], names=["GENO_ID"], dtype=str)
    demo = pd.read_csv(F17_DEMO, dtype=str)
    return set(fam.merge(demo[["GENO_ID", "PT_ID"]], on="GENO_ID").PT_ID.dropna())


def genotyped(src):
    if src == "f17":
        return wes_11k()
    if isinstance(src, str) and src.startswith("imp:"):  # v1: imputed array; sample IDs are "ID_ID"
        r = src[4:]
        vcf = P / f"PMBB-Release-{r}/Imputed/PMBB-Release-{r}_genetic_imputed-topmed-r2_chr22_R2-0.3.vcf.gz"
        ids = subprocess.run([BCFTOOLS, "query", "-l", str(vcf)], capture_output=True, text=True, check=True).stdout.split()
        return {i.split("_")[0] for i in ids}
    return set(pd.read_csv(src, sep=r"\s+", header=None, usecols=[1], dtype=str)[1])


def exclusion_codes():
    m = pd.read_csv(MAPS / "phecode_map12.csv", dtype=str)
    r = pd.read_csv(MAPS / "phecode_rollup_map.csv", dtype=str).rename(columns={"code": "phecode"})
    mr = m.merge(r, on="phecode")
    return set(mr.loc[mr.phecode_unrolled.isin(EXCL_PHECODES), "code"])


def load(prefixes, suffix=""):
    parts = []
    for p in prefixes:
        # lineterminator="\n": the Freeze17 csv has CRLF dates; pandas would otherwise split rows at "\r"
        d = pd.read_csv(DATA / f"{p}{suffix}.tsv", sep="\t", header=None, names=["id", "date", "code"],
                        dtype=str, lineterminator="\n")
        d["source"] = p.split(".")[-1]
        parts.append(d)
    d = pd.concat(parts)
    d["date"] = d["date"].str.strip().str[:10]
    d["code"] = d["code"].str.strip().str.upper()
    return d.dropna().drop_duplicates(["id", "date", "code", "source"])


def n_ge2(d):
    """participants with >= 2 distinct dates in d"""
    return int((d.drop_duplicates(["id", "date"]).groupby("id").size() >= 2).sum())


def column(d, x, pop, geno, xcodes):
    outside = d.loc[~d.id.isin(pop), "id"].nunique()
    if outside:
        print(f"  note: {outside} participants with a tinnitus row are not in the release participant list (dropped)")
    d, x = d[d.id.isin(pop)], x[x.id.isin(pop)]
    out = {c: n_ge2(d[d.code == c]) for c in PARK_CODES + PULSATILE}
    park = d[d.code.isin(PARK_CODES)]
    nd = park.drop_duplicates(["id", "date"]).groupby("id").size()
    cases = set(nd[nd >= 2].index)
    not_control = set(park.id) | set(x.loc[x.code.isin(xcodes), "id"])  # any 389.4 date or any exclusion code
    controls = pop - not_control
    out["389.4 CASES (Park: any map-1.2 code, >=2 dates)"] = len(cases)
    out["  excluded: map-1.2 code on 1 date only"] = int((nd == 1).sum())
    out["  cases if only the condition/ICD table is used"] = n_ge2(park[park.source.isin(["icd", "cond"])])
    out["389.4 + pulsatile H93.A* (ExPRSweb map), >=2 dates"] = n_ge2(d[d.code.isin(PARK_CODES + PULSATILE)])
    out["CONTROLS (PheWAS: no 389.4 code, no exclusion-range code)"] = len(controls)
    out["  excluded total (1 date or exclusion range)"] = len(pop) - len(cases) - len(controls)
    out["participants in release"] = len(pop)
    out["CASES with genotype"] = len(cases & geno)
    out["CONTROLS with genotype"] = len(controls & geno)
    out["participants with genotype"] = len(pop & geno)
    status = pd.Series("excluded", index=sorted(pop & geno), name="tinnitus_389_4")
    status[status.index.isin(controls)] = "control"
    status[status.index.isin(cases)] = "case"
    return out, status


xcodes = exclusion_codes()
print(f"exclusion range: {len(xcodes)} ICD codes")
cols = {}
for label, (prefixes, pfile, pcol, gsrc) in RELEASES.items():
    print(label)
    pop = wes_11k() if pfile == "f17" else population(pfile, pcol)
    cols[label], status = column(load(prefixes), load(prefixes, ".excl"), pop, genotyped(gsrc), xcodes)
    # per-person labels for the genotyped participants (PHI-adjacent -> data/, gitignored)
    (DATA / "labels").mkdir(exist_ok=True)
    status.rename_axis("id").to_csv(DATA / "labels" / (label.replace(" ", "_").replace("(", "").replace(")", "").replace(",", "") + ".tsv"), sep="\t")
    park = PARK.get(label, (None, None))
    cols[label]["PARK cases (Table S18)"], cols[label]["PARK controls (Table S18)"] = park

tab = pd.DataFrame(cols).astype("Int64")
tab.insert(0, "description", [DESC.get(i, "") for i in tab.index])
tab.index.name = "code"
tab.to_csv(RES / "tinnitus_389.4_by_code_by_release.tsv", sep="\t")
pd.set_option("display.width", 250)
print(tab.drop(columns="description").to_string())
