"""ZNF175 carriers among tinnitus (389.4) cases and controls, per release and per mask.

Genotypes : data/<release>_znf175.vcf.gz (01_extract_znf175.sh), restricted to the variants of each mask
            (results/znf175_variant_masks.tsv, 03_masks.py). Carrier = >= 1 non-reference allele at any
            mask variant; missing / half calls count as non-carrier.
Labels    : base_analysis/tinnitus_park_codes/data/labels/<release>.tsv (case / control / excluded,
            Park rule; genotyped participants only). Freeze17 VCF samples are GENO_IDs -> PT_ID via the
            Freeze17 demographics (several GENO_IDs can share a PT_ID: a person is a carrier if any is).
            v2.0 genotypes are paired with each v2.x phenotype refresh.

Output    : results/znf175_carriers_by_mask.tsv (aggregate counts only) + carrier IDs in data/ (gitignored).
"""
from pathlib import Path
import subprocess
import pandas as pd

BASE = Path("/project/hall/analysis/hearing-loss-genomics")
HERE = Path(__file__).resolve().parents[1]
D, RES = HERE / "data", HERE / "results"
LAB = BASE / "base_analysis/tinnitus_park_codes/data/labels"
BCF = "/appl/bcftools-1.21/bin/bcftools"
MASKS = ["park_pLOF", "park_missense", "park_pLOF_missense", "brava_pLOF", "brava_pDM", "brava_pLOF_pDM",
         "brava_am_pLOF", "brava_am_pDM", "brava_am_pLOF_pDM"]
# column label -> (genotype release, label file)
COHORTS = {"F17 11K WES (Park)": ("F17", "Freeze17_Park_11K_WES"),
           "v2.0": ("v2.0", "v2.0"), "v2.3": ("v2.0", "v2.3"),
           "v3.0": ("v3.0", "v3.0"), "v4.0": ("v4.0", "v4.0")}
PARK = {"F17 11K WES (Park)": {"park_pLOF variants": 9, "park_pLOF alleles (10,900)": 35}}

vm = pd.read_csv(RES / "znf175_variant_masks.tsv", sep="\t", dtype={"key": str})
for m in MASKS:
    vm[m] = vm[m].astype(str).eq("True")
any_mask = vm.loc[vm[MASKS].any(axis=1), "key"]


def genotypes(rel):
    """long table: sample, key, n_alt (only non-reference calls)"""
    keys = D / f"_{rel}_maskkeys.txt"
    keys.write_text("\n".join(any_mask) + "\n")
    out = subprocess.run([BCF, "query", "-i", f"ID=@{keys}", "-f", "[%SAMPLE\t%ID\t%GT\n]",
                          str(D / f"{rel}_znf175.vcf.gz")], capture_output=True, text=True, check=True).stdout
    keys.unlink()
    g = pd.read_csv(pd.io.common.StringIO(out), sep="\t", header=None, names=["sample", "key", "gt"], dtype=str)
    g["n_alt"] = g["gt"].str.count("1")  # records are biallelic after norm -m-any; "./." -> 0
    return g[g.n_alt > 0]


def to_person(g, rel):
    if rel != "F17":
        return g.rename(columns={"sample": "id"})
    demo = pd.read_csv("/static/PMBB/PMBB_Freeze17/phenotype/PMBB_Geno_Demographics_Deidentified_012020.csv",
                       dtype=str, usecols=["GENO_ID", "PT_ID"]).drop_duplicates()
    g = g.merge(demo, left_on="sample", right_on="GENO_ID")
    # one call per person x variant (re-sequenced samples)
    return g.sort_values("n_alt", ascending=False).drop_duplicates(["PT_ID", "key"]).rename(columns={"PT_ID": "id"})


rows, carriers_out = {}, []
cache = {}
for label, (rel, labfile) in COHORTS.items():
    if rel not in cache:
        cache[rel] = to_person(genotypes(rel), rel)
    g = cache[rel]
    lab = pd.read_csv(LAB / f"{labfile}.tsv", sep="\t", dtype=str).set_index("id")["tinnitus_389_4"]
    col = {"cases": int((lab == "case").sum()), "controls": int((lab == "control").sum())}
    for m in MASKS:
        keys = set(vm.loc[vm[m], "key"])
        gm = g[g.key.isin(keys) & g.id.isin(lab.index)]
        car = set(gm.id)
        st = lab.reindex(sorted(car))
        col[f"{m} | variants seen"] = gm.key.nunique()
        col[f"{m} | carriers (all)"] = len(car)
        col[f"{m} | carrier cases"] = int((st == "case").sum())
        col[f"{m} | carrier controls"] = int((st == "control").sum())
        col[f"{m} | carrier excluded"] = int((st == "excluded").sum())
        carriers_out.append(gm.assign(cohort=label, mask=m, status=gm.id.map(lab)))
    for k, val in PARK.get(label, {}).items():
        col[f"PARK {k}"] = val
    if rel == "F17":
        pl = g[g.key.isin(set(vm.loc[vm.park_pLOF, "key"])) & g.id.isin(lab.index)]
        col["park_pLOF alleles here (9,249 linkable)"] = int(pl.n_alt.sum())
    rows[label] = col

tab = pd.DataFrame(rows)
tab.to_csv(RES / "znf175_carriers_by_mask.tsv", sep="\t")
pd.concat(carriers_out).to_csv(D / "znf175_carriers_long.tsv", sep="\t", index=False)  # IDs -> data/ (gitignored)
pd.set_option("display.width", 200)
print(tab.to_string())
