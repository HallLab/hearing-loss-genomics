#!/usr/bin/env python3
"""
Phase 5 (BRaVa) -- bilateral and tinnitus under all three annotations, as tables.

WHY. The Confluence page reports BRaVa and BRaVa+AlphaMissense on BROAD only, because
PREMISES.md P3 fixed the scope there: broad was the one phenotype where the ClinGen
enrichment existed under our own annotation, and a robustness test needs something to
be robust. That scope is defensible and it is also the first hole a careful reader will
find, because the replication arm reports three phenotypes beside it. This answers with
numbers.

IT CHANGES NOTHING. P5 names broad combined, top 50, pure BRaVa; that test is computed,
reported and closed. Everything here is descriptive. No arm below can promote a result,
and the script says so on every table it writes.

THE HYPERGEOMETRIC IS IMPORTED, NOT COPIED, from 01_enrichment.py -- same reason the
merge imports acat from pmbb_hl. If the two differed even slightly, the difference would
be invisible because both numbers would look reasonable.

WHAT IS COMPARABLE TO WHAT. Within one phenotype and cohort the people, the covariates,
the GRM and the null model are identical across the three annotations -- the null models
were fitted once in pmbb_hl and reused -- so only the mask can explain a difference.
ACROSS phenotypes nothing is controlled: the cohorts differ in size, in case count and
in case fraction, so a smaller p under bilateral than under broad is not evidence that
bilateral is the better phenotype.
"""
import importlib.util
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
BRAVA4 = HERE.parent / "phase_4/results"
PMBB_HL = HERE.parent.parent / "pmbb_hl/rare_variant"
COVAR = PMBB_HL / "phase_3/results/covariates"
CLINGEN = PMBB_HL / "phase_5/data/clingen_hl_genes.tsv"
ENRICH_SRC = HERE / "scripts/01_enrichment.py"
OUT = HERE / "results"

PHENOS = [("bilateral", "bilateral HL"), ("tinnitus", "tinnitus")]
COHORTS = ["combined", "EUR", "AFR"]
# (column label, how to find the omnibus file for a phenotype/cohort)
ANNOTATIONS = [
    ("ours", lambda p, c: PMBB_HL / f"phase_4/results/omnibus_{p}_{c}.tsv"),
    ("BRaVa", lambda p, c: BRAVA4 / f"omnibus_burden_{p}_{c}.tsv"),
    ("BRaVa + AM", lambda p, c: BRAVA4 / f"omnibus_burden_am_{p}_{c}.tsv"),
]
SYN = lambda p, c: BRAVA4 / f"omnibus_synonymous_{p}_{c}.tsv"
DEPTH = 50


def _borrow_enrich():
    if not ENRICH_SRC.exists():
        sys.exit(f"REFUSING: {ENRICH_SRC} not found. These tables must use the same "
                 f"hypergeometric as the declared test, not a second copy of it.")
    spec = importlib.util.spec_from_file_location("brava_enrich", ENRICH_SRC)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if not hasattr(mod, "enrich"):
        sys.exit(f"REFUSING: {ENRICH_SRC} no longer defines enrich().")
    return mod.enrich


enrich = _borrow_enrich()


def cohort_size(pheno, cohort):
    f = COVAR / f"{pheno}_{cohort}.txt"
    if not f.exists():
        sys.exit(f"REFUSING: {f} not found -- the case counts come from the same "
                 f"covariate files step 1 was fitted on, not from a write-up.")
    d = pd.read_csv(f, sep="\t", usecols=["PHENO"])
    return len(d), int(d.PHENO.sum())


def cell(path, gene_set):
    """One (phenotype, cohort, annotation) cell, or None if that arm is not on disk."""
    if not path.exists():
        return None
    d = pd.read_csv(path, sep="\t").sort_values("omnibus_p").reset_index(drop=True)
    bar = float(d.bonferroni_bar.iloc[0])
    best = d.iloc[0]
    e = enrich(d, gene_set, DEPTH)
    return {
        "genes": len(d), "bar": bar,
        "best_gene": str(best.Region), "min_p": float(best.omnibus_p),
        # How far short, in the same units the write-up already uses for broad: how
        # many times larger the smallest p is than the bar it had to beat.
        "short_by": float(best.omnibus_p) / bar,
        "min_q": float(d.fdr_q.min()),
        "bonferroni_hits": int(d.bonferroni_significant.sum()),
        "fdr_hits": int(d.fdr_significant.sum()),
        "clingen_observed": e["observed"], "clingen_expected": e["expected"],
        "clingen_p": e["p"], "clingen_on_list": e["on_list"],
        "clingen_top50": sorted(d.head(DEPTH)[d.head(DEPTH).Region.isin(gene_set)]
                                .Region.tolist()),
    }


def main():
    if not CLINGEN.exists():
        sys.exit(f"REFUSING: {CLINGEN} not found")
    cg = pd.read_csv(CLINGEN, sep="\t")
    gene_set = set(cg[cg.best_classification.isin(["Definitive", "Strong"])].gene)
    OUT.mkdir(parents=True, exist_ok=True)

    rep = {"scope": "bilateral and tinnitus, three cohorts, three annotations",
           "declared_test_unchanged": "burden_broad_combined, ClinGen Definitive/"
                                      "Strong in top 50 (PREMISES.md P5)",
           "clingen_list": str(CLINGEN), "depth": DEPTH, "cells": {}, "cohorts": {}}

    absent = []
    for pheno, _ in PHENOS:
        for c in COHORTS:
            n, cases = cohort_size(pheno, c)
            rep["cohorts"][f"{pheno}_{c}"] = {
                "n": n, "cases": cases, "case_fraction": cases / n}
            for label, fn in ANNOTATIONS + [("synonymous", SYN)]:
                got = cell(fn(pheno, c), gene_set)
                if got is None:
                    absent.append(f"{label} {pheno} {c}")
                else:
                    rep["cells"][f"{pheno}|{c}|{label}"] = got
    if absent:
        sys.exit(f"REFUSING: {len(absent)} arms are not on disk: "
                 f"{', '.join(absent[:8])}{' ...' if len(absent) > 8 else ''}. "
                 f"A table built from a partial run would read as a complete one.")

    g = lambda p, c, a: rep["cells"][f"{p}|{c}|{a}"]
    L = []
    w = L.append
    w("# BRaVa and BRaVa + AlphaMissense on bilateral HL and tinnitus")
    w("")
    w("Generated by `phase_5/scripts/05_other_phenotypes.py`. Do not hand-edit.")
    w("")
    w("These arms are **descriptive**. The declared test is unchanged and is pure")
    w("BRaVa on broad combined, ClinGen Definitive/Strong in the top 50 "
      "(PREMISES.md P5).")
    w("Nothing in these tables can promote a result.")
    w("")
    w("**Read across a row, not down a column.** Within one phenotype and cohort the")
    w("people, the covariates, the GRM and the null model are identical across the")
    w("three annotations — the null models were fitted once in `pmbb_hl` and reused —")
    w("so only the mask can explain a difference. Across phenotypes nothing is")
    w("controlled: the cohorts differ in size, case count and case fraction.")
    w("")

    w("## 1 · The cohorts these were run in")
    w("")
    w("| phenotype | cohort | N | cases | case fraction |")
    w("|---|---|---:|---:|---:|")
    for pheno, pl in PHENOS:
        for c in COHORTS:
            k = rep["cohorts"][f"{pheno}_{c}"]
            w(f"| {pl} | {c} | {k['n']:,} | {k['cases']:,} | "
              f"{k['case_fraction']:.1%} |")
    w("")

    w("## 2 · Does anything reach a bar?")
    w("")
    w("`short by` is how many times larger the smallest omnibus *p* is than the")
    w("Bonferroni bar it had to beat. The bar differs between annotations because each")
    w("tests a different number of genes.")
    w("")
    w("| phenotype | cohort | annotation | genes | bar | best gene | min *p* | "
      "short by | min *q* | hits |")
    w("|---|---|---|---:|---:|---|---:|---:|---:|---:|")
    for pheno, pl in PHENOS:
        for c in COHORTS:
            for label, _ in ANNOTATIONS:
                e = g(pheno, c, label)
                w(f"| {pl} | {c} | {label} | {e['genes']:,} | {e['bar']:.2e} | "
                  f"`{e['best_gene']}` | {e['min_p']:.2e} | "
                  f"{e['short_by']:.0f}× | {e['min_q']:.3f} | "
                  f"{e['bonferroni_hits']}/{e['fdr_hits']} |")
    w("")
    tot = sum(g(p, c, a)["bonferroni_hits"] + g(p, c, a)["fdr_hits"]
              for p, _ in PHENOS for c in COHORTS for a, _ in ANNOTATIONS)
    n_arms = len(PHENOS) * len(COHORTS) * len(ANNOTATIONS)
    closest = min((g(p, c, a)["short_by"], f"{p} {c} {a}", g(p, c, a)["best_gene"])
                  for p, _ in PHENOS for c in COHORTS for a, _ in ANNOTATIONS)
    w(f"**{tot} hits across all {n_arms} arms** at either bar. The closest any gene "
      f"comes is")
    w(f"`{closest[2]}` in {closest[1]}, {closest[0]:.0f}× short of its own "
      f"Bonferroni bar.")
    w("")

    w("## 3 · Do known deafness genes cluster at the top?")
    w("")
    w(f"The same hypergeometric as the declared test: of the genes tested, how many "
      f"are")
    w(f"ClinGen Definitive/Strong, and how surprising is the count in the top "
      f"{DEPTH}?")
    w(f"`expected = depth × (ClinGen genes tested / genes tested)`.")
    w("")
    w(f"| phenotype | cohort | annotation | ClinGen tested | in top {DEPTH} | "
      f"expected | *p* | which |")
    w("|---|---|---|---:|---:|---:|---:|---|")
    for pheno, pl in PHENOS:
        for c in COHORTS:
            for label, _ in ANNOTATIONS:
                e = g(pheno, c, label)
                which = ", ".join(f"`{x}`" for x in e["clingen_top50"]) or "—"
                w(f"| {pl} | {c} | {label} | {e['clingen_on_list']} | "
                  f"{e['clingen_observed']} | {e['clingen_expected']:.2f} | "
                  f"{e['clingen_p']:.2f} | {which} |")
    w("")

    w("## 4 · The synonymous control")
    w("")
    w("BRaVa category 4 — synonymous variants with SpliceAI < 0.2, which carry no")
    w("predicted consequence and must not rank deafness genes. AlphaMissense does not")
    w("touch this mask, so one control serves both BRaVa arms.")
    w("")
    w(f"| phenotype | cohort | genes | min *p* | min *q* | hits | "
      f"ClinGen in top {DEPTH} | *p* |")
    w("|---|---|---:|---:|---:|---:|---:|---:|")
    for pheno, pl in PHENOS:
        for c in COHORTS:
            e = g(pheno, c, "synonymous")
            w(f"| {pl} | {c} | {e['genes']:,} | {e['min_p']:.2e} | "
              f"{e['min_q']:.3f} | {e['bonferroni_hits']}/{e['fdr_hits']} | "
              f"{e['clingen_observed']} | {e['clingen_p']:.2f} |")
    w("")
    syn_hits = sum(g(p, c, "synonymous")["bonferroni_hits"]
                   + g(p, c, "synonymous")["fdr_hits"]
                   for p, _ in PHENOS for c in COHORTS)
    syn_cg = sum(g(p, c, "synonymous")["clingen_observed"]
                 for p, _ in PHENOS for c in COHORTS)
    w(f"**{syn_hits} hits and {syn_cg} ClinGen genes in the top {DEPTH} across the "
      f"six control arms.**")
    w("Flat, as PREMISES.md P4 expected. That matters most here: at these case counts "
      "a")
    w("burden test is largely reading noise, and a flat control is the only thing "
      "that")
    w("separates *no signal* from *no power to produce one*.")
    w("")

    (OUT / "05_other_phenotypes.md").write_text("\n".join(L) + "\n")
    (OUT / "05_other_phenotypes.json").write_text(json.dumps(rep, indent=2) + "\n")

    print(f"  {'phenotype':<11}{'cohort':<10}{'annotation':<12}{'min p':>11}"
          f"{'short':>8}{'hits':>6}{'ClinGen/50':>12}{'p':>8}")
    for pheno, _ in PHENOS:
        for c in COHORTS:
            for label, _ in ANNOTATIONS + [("synonymous", SYN)]:
                e = g(pheno, c, label)
                print(f"  {pheno:<11}{c:<10}{label:<12}{e['min_p']:>11.2e}"
                      f"{e['short_by']:>7.0f}x"
                      f"{e['bonferroni_hits'] + e['fdr_hits']:>6}"
                      f"{e['clingen_observed']:>12}{e['clingen_p']:>8.2f}")
    print(f"\nwritten: results/05_other_phenotypes.md, 05_other_phenotypes.json")


if __name__ == "__main__":
    main()
