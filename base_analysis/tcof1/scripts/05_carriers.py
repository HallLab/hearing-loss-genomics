"""TCOF1 carriers among hearing-loss (phecode 389) cases and controls, per release and per mask.

Genotypes : data/<release>_tcof1.vcf.gz (02). Carrier = >= 1 non-reference allele at any mask variant;
            missing / half calls count as non-carrier. Freeze17 samples are GENO_IDs -> PT_ID.
Masks     : results/tcof1_variant_masks.tsv (04). The Hui masks also need cohort MAF < 1% in the release,
            computed here from all samples of that release's VCF (bcftools +fill-tags AF).
Labels    : data/labels/<release>.tsv (01; case / control / excluded, genotyped participants).

Output    : results/tcof1_carriers_by_mask.tsv (aggregate counts only) + carrier IDs in data/ (gitignored).
"""
from pathlib import Path
import io
import os
import subprocess
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
D, RES = HERE / "data", HERE / "results"
BCF = "/appl/bcftools-1.21/bin/bcftools"
ENV = {**os.environ, "BCFTOOLS_PLUGINS": "/appl/bcftools-1.21/libexec/bcftools"}
MASKS = ["hui_pLOF", "hui_missense", "hui_pLOF_missense", "brava_pLOF", "brava_pDM", "brava_pLOF_pDM",
         "brava_am_pLOF", "brava_am_pDM", "brava_am_pLOF_pDM"]
HUI_COHORT_MAF = 0.01
RELEASES = ["F17", "v2.0", "v3.0", "v4.0"]

vm = pd.read_csv(RES / "tcof1_variant_masks.tsv", sep="\t", dtype={"key": str})
for m in MASKS:
    vm[m] = vm[m].astype(str).eq("True")
any_mask = vm.loc[vm[MASKS].any(axis=1), "key"]


def run(*cmd, stdin=None):
    return subprocess.run(cmd, input=stdin, capture_output=True, text=True, check=True, env=ENV).stdout


def cohort_af(rel):
    vcf = str(D / f"{rel}_tcof1.vcf.gz")
    out = run("sh", "-c", f"{BCF} +fill-tags {vcf} -Ou -- -t AF | {BCF} query -f '%ID\\t%AF\\n'")
    af = pd.read_csv(io.StringIO(out), sep="\t", header=None, names=["key", "AF"], na_values=".")
    return af.drop_duplicates("key").set_index("key").AF


def genotypes(rel):
    keys = D / f"_{rel}_maskkeys.txt"
    keys.write_text("\n".join(any_mask) + "\n")
    out = run(BCF, "query", "-i", f"ID=@{keys}", "-f", "[%SAMPLE\t%ID\t%GT\n]", str(D / f"{rel}_tcof1.vcf.gz"))
    keys.unlink()
    g = pd.read_csv(io.StringIO(out), sep="\t", header=None, names=["sample", "key", "gt"], dtype=str)
    g["n_alt"] = g["gt"].str.count("1")
    g = g[g.n_alt > 0]
    if rel != "F17":
        return g.rename(columns={"sample": "id"})
    demo = pd.read_csv("/static/PMBB/PMBB_Freeze17/phenotype/PMBB_Geno_Demographics_Deidentified_012020.csv",
                       dtype=str, usecols=["GENO_ID", "PT_ID"]).drop_duplicates()
    g = g.merge(demo, left_on="sample", right_on="GENO_ID")
    return g.sort_values("n_alt", ascending=False).drop_duplicates(["PT_ID", "key"]).rename(columns={"PT_ID": "id"})


rows, long, af_out = {}, [], []
for rel in RELEASES:
    af = cohort_af(rel)
    maf = vm.key.map(af).fillna(0).clip(upper=1)
    maf = maf.where(maf <= 0.5, 1 - maf)
    af_out.append(pd.DataFrame({"key": vm.key, "release": rel, "cohort_MAF": maf}))
    g = genotypes(rel)
    lab = pd.read_csv(D / "labels" / f"{rel}.tsv", sep="\t", dtype=str).set_index("id")["hl_389"]
    col = {"cases": int((lab == "case").sum()), "controls": int((lab == "control").sum())}
    for m in MASKS:
        sel = vm[m] & ((maf < HUI_COHORT_MAF) if m.startswith("hui") else True)
        gm = g[g.key.isin(set(vm.loc[sel, "key"])) & g.id.isin(lab.index)]
        st = lab.reindex(sorted(set(gm.id)))
        col[f"{m} | variants seen"] = gm.key.nunique()
        col[f"{m} | carriers (all)"] = len(st)
        col[f"{m} | carrier cases"] = int((st == "case").sum())
        col[f"{m} | carrier controls"] = int((st == "control").sum())
        col[f"{m} | carrier excluded"] = int((st == "excluded").sum())
        long.append(gm.assign(release=rel, mask=m, status=gm.id.map(lab)))
    rows[rel] = col

tab = pd.DataFrame(rows)
tab.to_csv(RES / "tcof1_carriers_by_mask.tsv", sep="\t")
pd.concat(af_out).pivot(index="key", columns="release", values="cohort_MAF") \
  .to_csv(RES / "tcof1_cohort_maf.tsv", sep="\t")                         # variant-level only
pd.concat(long).to_csv(D / "tcof1_carriers_long.tsv", sep="\t", index=False)  # IDs -> data/ (gitignored)
pd.set_option("display.width", 200)
print(tab.to_string())
