#!/usr/bin/env python3
"""
Phase 3 -- covariate files, built exactly as pmbb_hl's, minus SEX.

Same sources, same PC counts (11 combined, 15 EUR, 16 AFR from the release's exome PCA),
same column layout. The single difference is that SEX is dropped: the cohort is women
only, so the column is constant and SAIGE cannot fit it.

FOUR FILES, not six. `bc` runs in all three cohorts; `bc_crep` only in combined, because
it exists to measure the CREP flag and one cohort answers that (PREMISES.md P4).

Refuses if any cohort member lacks a PC, as pmbb_hl's does -- the premise of using the
release's PCA is that nobody is missing one.
"""
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
PHASE1 = HERE.parent / "phase_1/results"
REL = Path("/static/PMBB/PMBB-Release-2026-4.0")
COV = REL / "Phenotype/4.0/PMBB-Release-2026-4.0_phenotype_covariates.txt"
PCA_BY_ANC = REL / "Exome/PCA/by_ancestry"
OUT = HERE / "results/covariates"

PLAN = {"combined": (11, None), "EUR": (15, "EUR"), "AFR": (16, "AFR")}
ARMS = {"bc": ["combined", "EUR", "AFR"], "bc_crep": ["combined"]}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    base = pd.read_csv(COV, sep="\t", low_memory=False)
    base = base.rename(columns={"person_id": "IID", "batch": "Batch",
                                "sample_age": "AGE"})
    base["AGE2"] = base.AGE ** 2

    report, problems = {"arms": {}}, []
    for arm, cohorts in ARMS.items():
        coh = pd.read_csv(PHASE1 / f"cohort_{arm}.tsv", sep="\t")
        report["arms"][arm] = {}
        for cohort in cohorts:
            npcs, anc = PLAN[cohort]
            sub = coh if anc is None else coh[coh.ancestry == anc]
            if anc is None:
                pcs = base[["IID"] + [f"exome_PC{i+1}" for i in range(npcs)]]
            else:
                f = (PCA_BY_ANC / f"PMBB-Release-2026-4.0_genetic_exome.no1KG"
                     f".eigenvectors.{anc}.tsv")
                pcs = pd.read_csv(f, sep="\t").rename(columns={"person_id": "IID"})
                pcs = pcs[["IID"] + [f"exome_{anc}_PC{i+1}" for i in range(npcs)]]
            pcs.columns = ["IID"] + [f"PC{i+1}" for i in range(npcs)]

            no_pc = len(sub) - len(sub[["IID"]].merge(pcs, on="IID"))
            if no_pc:
                problems.append(f"{arm}/{cohort}: {no_pc} members have no release PC")

            d = sub.merge(base[["IID", "AGE", "AGE2", "Batch"]], on="IID", how="left") \
                   .merge(pcs, on="IID", how="left")
            cols = ["IID", "PHENO", "AGE", "AGE2", "Batch"] + \
                   [f"PC{i+1}" for i in range(npcs)]
            before = len(d)
            d = d[cols].dropna()
            d["PHENO"] = d.PHENO.astype(int)
            d.to_csv(OUT / f"{arm}_{cohort}.txt", sep="\t", index=False)

            r = report["arms"][arm][cohort] = {
                "analysable": len(sub), "written": len(d),
                "dropped_for_missing": before - len(d),
                "cases": int((d.PHENO == 1).sum()),
                "controls": int((d.PHENO == 0).sum()), "n_pcs": npcs}
            print(f"  {arm:<8}{cohort:<9} tested {len(d):>7,}  "
                  f"(dropped {r['dropped_for_missing']})  {r['cases']:>6,} cases  "
                  f"{r['controls']:>7,} controls  {npcs} PCs")

    if problems:
        print("REFUSING:", *problems, sep="\n  ", file=sys.stderr)
        sys.exit(1)
    (HERE / "results/01_covariates.json").write_text(json.dumps(report, indent=2) + "\n")
    print("written: results/covariates/, 01_covariates.json")


if __name__ == "__main__":
    main()
