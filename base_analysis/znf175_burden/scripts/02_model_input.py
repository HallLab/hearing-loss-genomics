"""One analysis table per release: tinnitus label, ancestry, covariates and ZNF175 burden per mask.

Model to feed (03_firth.R) = Park et al. 2021: logistic (Firth), y ~ burden + age + age2 + sex + PC1-10,
run separately in EUR and AFR, then fixed-effect meta-analysis. Related pairs (closer than 3rd degree)
removed, as in Park's QC.

Per release
    label     base_analysis/tinnitus_park_codes/data/labels/<rel>.tsv  (case / control; excluded dropped)
    burden    additive: number of qualifying alleles per person and mask, from
              base_analysis/znf175_carriers/data/znf175_carriers_long.tsv (0 if absent)
    ancestry  v2/v3/v4: the release's HapMap3-based Class. F17: kNN (k=15) on a joint PCA with labelled
              v4 exomes (01_f17_pca.sh); a call needs >= 80% of neighbours, else UNK.
    PCs       the release's exome PCA, PC1-10 (v2/v3 eigenvec, v4 covariates). F17: own PCA (01).
    age       F17: 2020 - BIRTH_YEAR (no sample date shipped). v2: Age_at_Enrollment. v3/v4: sample_age.
    sex       F17 GENDER_CODE; v2 sex; v3/v4 sequenced_gender. Coded male = 1.
    unrelated v2/v3/v4: the release's 3rd_degree_unrelated list. F17: KING 0.0884 (01).

Freeze17 labels and burden are per PT_ID; PCs/KING are per GENO_ID. A PT_ID is kept through one of its
GENO_IDs that survived KING (re-sequenced duplicates are KING-related to each other, so one survives).

Output: data/model_<rel>.tsv (person-level, gitignored) + results/model_input_summary.tsv (counts only).
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

BASE = Path("/project/hall/analysis/hearing-loss-genomics")
HERE = Path(__file__).resolve().parents[1]
D, RES, PCA = HERE / "data", HERE / "results", HERE / "data/pca"
LAB = BASE / "base_analysis/tinnitus_park_codes/data/labels"
LONG = BASE / "base_analysis/znf175_carriers/data/znf175_carriers_long.tsv"
S = Path("/static/PMBB")
MASKS = ["park_pLOF", "park_missense", "park_pLOF_missense",
         "brava_pLOF", "brava_pDM", "brava_pLOF_pDM",
         "brava_am_pLOF", "brava_am_pDM", "brava_am_pLOF_pDM"]
PCS = [f"PC{i}" for i in range(1, 11)]
# label in znf175_carriers -> (label file, release tag)
COHORTS = {"F17 11K WES (Park)": ("Freeze17_Park_11K_WES", "F17"),
           "v2.0": ("v2.0", "v2.0"), "v3.0": ("v3.0", "v3.0"), "v4.0": ("v4.0", "v4.0")}


def f17_covariates():
    demo = pd.read_csv(S / "PMBB_Freeze17/phenotype/PMBB_Geno_Demographics_Deidentified_012020.csv",
                       dtype=str, usecols=["PT_ID", "GENO_ID", "GENDER_CODE", "BIRTH_YEAR"]).drop_duplicates()
    # ancestry: kNN on the joint PCA against labelled v4 exomes
    jv = pd.read_csv(PCA / "joint.eigenvec", sep="\t").rename(columns={"#FID": "FID", "#IID": "IID"})
    ref = pd.read_csv(PCA / "ref_keep.tsv", sep="\t", header=None, names=["FID", "IID", "Class"])
    jpc = [f"PC{i}" for i in range(1, 7)]
    r = jv.merge(ref[["IID", "Class"]], on="IID")
    q = jv[~jv.IID.isin(ref.IID)].copy()
    X, Q = r[jpc].to_numpy(), q[jpc].to_numpy()
    calls = []
    for i in range(0, len(Q), 500):
        dist = ((Q[i:i + 500, None, :] - X[None, :, :]) ** 2).sum(-1)
        nn = np.argsort(dist, axis=1)[:, :15]
        for row in r.Class.to_numpy()[nn]:
            v, c = np.unique(row, return_counts=True)
            calls.append(v[c.argmax()] if c.max() / 15 >= 0.8 else "UNK")
    q["anc"] = calls
    pcs = pd.read_csv(PCA / "f17.eigenvec", sep="\t").rename(columns={"#FID": "FID", "#IID": "IID"})[["IID"] + PCS]
    unrel = set(pd.read_csv(PCA / "f17_king.king.cutoff.in.id", sep="\t").iloc[:, -1])
    g = (q[["IID", "anc"]].merge(pcs, on="IID").rename(columns={"IID": "GENO_ID"})
         .merge(demo, on="GENO_ID"))
    g = g[g.GENO_ID.isin(unrel)].drop_duplicates("PT_ID")       # one surviving GENO_ID per person
    g["age"] = 2020 - pd.to_numeric(g.BIRTH_YEAR)
    g["sex"] = (g.GENDER_CODE == "M").astype(int)
    q.anc.value_counts().to_csv(RES / "f17_ancestry_calls.tsv", sep="\t")
    return g.rename(columns={"PT_ID": "id"})[["id", "anc", "age", "sex"] + PCS], set(g.PT_ID)


def release_covariates(rel):
    if rel == "v2.0":
        r = S / "PMBB-Release-2020-2.0"
        cov = pd.read_csv(r / "Phenotype/2.0/PMBB-Release-2020-2.0_phenotype_covariates.txt", sep="\t")
        cov = cov.rename(columns={"PMBB_ID": "id", "Age_at_Enrollment": "age"})
        cov["sex"] = (cov.sex == "Male").astype(int)
        anc = pd.read_csv(r / "Exome/PCA/PMBB-Release-2020-2.0_genetic_exome_ancestries.txt", sep="\t",
                          usecols=["PMBB_ID", "Class"]).rename(columns={"PMBB_ID": "id", "Class": "anc"})
        pcs = pd.read_csv(r / "Exome/PCA/PMBB-Release-2020-2.0_genetic_exome.eigenvec", sep="\t") \
            .rename(columns={"PMBB_ID": "id"})[["id"] + PCS]
        unrel = r / "Exome/IBD/PMBB-Release-2020-2.0_genetic_exome_3rd_degree_unrelated"
        cov = cov[["id", "age", "sex"]]
    elif rel == "v3.0":
        r = S / "PMBB-Release-2024-3.0"
        cov = pd.read_csv(r / "Phenotypes/3.0/PMBB-Release-2024-3.0_covariates.txt", sep="\t")
        cov = cov.rename(columns={"person_id": "id", "Sample_age": "age", "Class": "anc"})
        cov["sex"] = (cov.Sequenced_gender == "Male").astype(int)
        pcs = pd.read_csv(r / "Exome/PCA/PMBB-Release-2024-3.0_genetic_exome.norm.commonsnps.eigenvec", sep="\t")
        pcs = pcs.rename(columns={"person_id": "id", **{f"exome_{p}": p for p in PCS}})[["id"] + PCS]
        anc = cov[["id", "anc"]]
        unrel = r / "Exome/IBD/PMBB-Release-2024-3.0_genetic_exome.3rd_degree_unrelated.txt"
        cov = cov[["id", "age", "sex"]]
    else:
        r = S / "PMBB-Release-2026-4.0"
        cov = pd.read_csv(r / "Phenotype/4.0/PMBB-Release-2026-4.0_phenotype_covariates.txt", sep="\t", low_memory=False)
        cov = cov.rename(columns={"person_id": "id", "sample_age": "age", "Class": "anc",
                                  **{f"exome_{p}": p for p in PCS}})
        cov["sex"] = (cov.sequenced_gender == "Male").astype(int)
        anc, pcs = cov[["id", "anc"]], cov[["id"] + PCS]
        unrel = r / "Exome/relationships/PMBB-Release-2026-4.0_genetic_exome.3rd_degree_unrelated.txt"
        cov = cov[["id", "age", "sex"]]
    keep = set(pd.read_csv(unrel, header=None, dtype=str)[0])
    out = cov.merge(anc, on="id").merge(pcs, on="id")
    return out[["id", "anc", "age", "sex"] + PCS], keep


ONLY = set(sys.argv[1:])            # optional: restrict to some release tags (e.g. v4.0)
long = pd.read_csv(LONG, sep="\t", dtype={"id": str})
summary = []
for label, (labfile, rel) in COHORTS.items():
    if ONLY and rel not in ONLY:
        continue
    lab = pd.read_csv(LAB / f"{labfile}.tsv", sep="\t", dtype=str)
    lab = lab[lab.tinnitus_389_4.isin(["case", "control"])]
    lab["y"] = (lab.tinnitus_389_4 == "case").astype(int)
    cov, unrel = f17_covariates() if rel == "F17" else release_covariates(rel)
    cov["id"] = cov["id"].astype(str)
    t = lab[["id", "y"]].merge(cov, on="id", how="left")
    n0 = len(t)
    t["unrelated"] = t.id.isin(unrel)
    l = long[long.cohort == label]
    for m in MASKS:
        b = l[l["mask"] == m].groupby("id").n_alt.sum()
        t[m] = t.id.map(b).fillna(0).astype(int)
    t["age2"] = t.age ** 2
    ok = t.dropna(subset=["anc", "age"] + PCS)
    ok = ok[ok.unrelated]
    ok[["id", "y", "anc", "age", "age2", "sex"] + PCS + MASKS].to_csv(D / f"model_{rel}.tsv", sep="\t", index=False)
    for a in ["EUR", "AFR"]:
        s = ok[ok.anc == a]
        summary.append({"release": rel, "anc": a, "cases": int(s.y.sum()), "controls": int((s.y == 0).sum()),
                        **{f"{m} carrier cases": int(((s[m] > 0) & (s.y == 1)).sum()) for m in MASKS[:1] + MASKS[5:6] + MASKS[8:]}})
    summary.append({"release": rel, "anc": "labelled (all)", "cases": int(t.y.sum()), "controls": int((t.y == 0).sum())})
    summary.append({"release": rel, "anc": "dropped: no covariates/PCs", "cases": int(t[t.anc.isna() | t.age.isna()].y.sum()),
                    "controls": int((t[t.anc.isna() | t.age.isna()].y == 0).sum())})
    summary.append({"release": rel, "anc": "dropped: related", "cases": int(t[~t.unrelated].y.sum()),
                    "controls": int((t[~t.unrelated].y == 0).sum())})
pd.DataFrame(summary).to_csv(RES / "model_input_summary.tsv", sep="\t", index=False)
print(pd.DataFrame(summary).to_string())
