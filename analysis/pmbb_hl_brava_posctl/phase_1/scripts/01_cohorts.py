#!/usr/bin/env python3
"""
Phase 1 -- female breast cancer, the positive control cohort.

TWO ARMS, ONE SCRIPT. `bc` drops the CREP-flagged women and is the declared primary;
`bc_crep` keeps them and exists only to measure how much the flag moves BRCA. Built
together so that the two differ in that one column and in nothing else -- the
assertion at the bottom checks it.

THE CASE RULE

  case     phecode 1.2 174.1 or 174.11 (female breast cancer) on >= 2 distinct dates.
           Park 2021's phecode system, the project's two-date rule.

THE CONTROL RULE: a woman with no 174.x row on any date AND absent from the release's
breast tumour registry. Not "no breast cancer phecode on two dates": a woman with one
date, a 174.3 neoplasm of uncertain behaviour, or a registry record without a phecode
is neither a case nor a control.

WOMEN ONLY. 57 men carry the phecode. Keeping them would make SEX a near-perfect
predictor of case status, which buys nothing for a validation and costs a covariate.

WHY THE CREP FLAG IS AN ARM AND NOT A FOOTNOTE. 1,018 of the 2,832 flagged people are
breast cancer cases. If the flag marks recruitment through a hereditary cancer risk
programme -- which the name suggests and nobody has yet confirmed -- those cases were
selected for being likely carriers. A BRCA signal that exists only because of them
validates the recruitment, not the pipeline.
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
REL = Path("/static/PMBB/PMBB-Release-2026-4.0")
ANC = REL / ("Exome/PCA/combined/PMBB-Release-2026-4.0_genetic_exome"
             ".commonsnps.samples_ancestries.tsv")
COV = REL / "Phenotype/4.0/PMBB-Release-2026-4.0_phenotype_covariates.txt"
REGISTRY = REL / "Phenotype/4.0/PMBB-Release-2026-4.0_phenotype_cancer_brca.txt"
OUT = HERE / "results"

CASE_CODES = {"174.1", "174.11"}
MIN_DATES = 2


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    anc = pd.read_csv(ANC, sep="\t", usecols=["IID", "Class"])
    cov = pd.read_csv(COV, sep="\t",
                      usecols=["person_id", "sequenced_gender", "crep_highrisk_flag"])
    women = set(cov.person_id[cov.sequenced_gender == "Female"]) & set(anc.IID)
    crep = set(cov.person_id[cov.crep_highrisk_flag == 1])

    ev = pd.read_csv(HERE / "data/_breast_phe12.tsv", sep="\t",
                     names=["pid", "date", "code"], dtype=str)
    ev = ev[ev.date.notna() & (ev.date != "") & ev.pid.isin(women)]
    registry = set(pd.read_csv(REGISTRY, sep="\t", usecols=["person_id"]).person_id)

    n = ev[ev.code.isin(CASE_CODES)].groupby("pid").date.nunique()
    cases = set(n[n >= MIN_DATES].index)
    one_date = set(n[n == 1].index)
    any_breast = set(ev.pid) | (registry & women)
    controls = women - any_breast

    print(f"exome-sequenced women     {len(women):>8,}")
    print(f"with any 174.x / registry {len(any_breast):>8,}")
    print(f"cases (>= 2 dates)        {len(cases):>8,}")
    print(f"  of which in registry    {len(cases & registry):>8,}")
    print(f"excluded, one date        {len(one_date):>8,}")
    print(f"excluded, other 174.x / registry only "
          f"{len(any_breast - cases - one_date):>6,}")
    print(f"controls                  {len(controls):>8,}\n")

    report = {"release": REL.name, "women": len(women), "case_codes": sorted(CASE_CODES),
              "min_dates": MIN_DATES, "cases_all": len(cases),
              "cases_in_registry": len(cases & registry),
              "excluded_one_date": len(one_date),
              "excluded_other": len(any_breast - cases - one_date),
              "controls_all": len(controls), "arms": {}}

    arms = {"bc": crep, "bc_crep": set()}
    frames = {}
    for name, drop in arms.items():
        ca, co = cases - drop, controls - drop
        frame = pd.DataFrame([(i, 1) for i in sorted(ca)] + [(i, 0) for i in sorted(co)],
                             columns=["IID", "PHENO"])
        frame = frame.merge(anc.rename(columns={"Class": "ancestry"}), on="IID",
                            how="left")
        frame.to_csv(OUT / f"cohort_{name}.tsv", sep="\t", index=False)
        frames[name] = frame

        by_anc = frame.groupby(["ancestry", "PHENO"]).size().unstack(fill_value=0)
        report["arms"][name] = {
            "cases": len(ca), "controls": len(co), "analysable": len(frame),
            "crep_dropped_cases": len(cases & drop),
            "crep_dropped_controls": len(controls & drop),
            "by_ancestry": {a: {"cases": int(r.get(1, 0)), "controls": int(r.get(0, 0))}
                            for a, r in by_anc.iterrows()},
        }
        print(f"{name}")
        print(f"  cases {len(ca):>7,}   controls {len(co):>7,}   "
              f"(CREP dropped: {len(cases & drop):,} cases, {len(controls & drop):,} "
              f"controls)")
        for a, r in by_anc.iterrows():
            print(f"    {a:<8} {int(r.get(1,0)):>6,} cases  {int(r.get(0,0)):>7,} controls")
        print()

    # The two arms must differ in the CREP people and in nothing else.
    a, b = frames["bc"], frames["bc_crep"]
    extra = set(b.IID) - set(a.IID)
    if not (set(a.IID) <= set(b.IID) and extra <= crep):
        raise SystemExit("REFUSING: bc is not bc_crep minus the CREP-flagged people. "
                         "The sensitivity arm would then measure more than the flag.")
    merged = a.merge(b, on="IID", suffixes=("", "_c"))
    if (merged.PHENO != merged.PHENO_c).any():
        raise SystemExit("REFUSING: someone changes case status between the arms.")
    print(f"verified: the arms differ by {len(extra):,} CREP-flagged women and nothing else")

    (OUT / "01_cohorts.json").write_text(json.dumps(report, indent=2) + "\n")
    print("written: cohort_bc.tsv, cohort_bc_crep.tsv, 01_cohorts.json")


if __name__ == "__main__":
    main()
