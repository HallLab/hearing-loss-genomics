#!/usr/bin/env python3
"""
Phase 4 (BRaVa) -- merge, deduplicate, combine, apply the bars.

THE ARITHMETIC IS IMPORTED, NOT COPIED. `acat` comes from
`pmbb_hl/rare_variant/phase_4/scripts/04_merge_results.py` by import, and the
deduplication key and the Benjamini-Hochberg call are written here to match it exactly.
The whole point of this arm is that only the MASK differs; a merge that combined
p-values even slightly differently would contaminate the comparison with its own
arithmetic, and the difference would be invisible because both numbers would look
reasonable.

THREE SETS, ONE PASS

  burden      the pLOF/pDM grid -- 3 masks x 3 MAF = 9 cells per gene
  burden_am   the same grid with AlphaMissense added to pDM
  synonymous  the control -- 1 mask x 3 MAF = 3 cells per gene

AND EVERY PHENOTYPE PRESENT ON DISK, not just broad. The declared scope was broad alone
(PREMISES.md P3); bilateral and tinnitus were added on 2026-10-29 so that the page could
answer "where are those?" with a table. The phenotypes are DISCOVERED rather than listed
so that a cell which failed to run cannot be silently skipped by a hardcoded loop -- and
the three declared broad arms are required by name, so a discovery that finds nothing
refuses instead of writing an empty report.

The synonymous set is merged by the same code and judged against the same bars. It is
expected to produce nothing (PREMISES.md P4); running it through a separate path would
make a flat result less meaningful, because a different path could flatten it by itself.

DEDUPLICATION, as in pmbb_hl: a cell whose (max_MAF, MAC, Pvalue) matches another cell
of the same gene is the same test reported twice and enters the combination once. Note
this is the SAME-CUTOFF axis only; the open question about identical cells across
cutoffs (pmbb_hl phase 4 FINDINGS) is untouched here, deliberately, so that the two arms
are combined by identical rules.
"""
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parents[1]
STEP2 = HERE / "results/step2"
OUT = HERE / "results"
PMBB_HL_MERGE = (HERE.parent.parent / "pmbb_hl/rare_variant/phase_4/scripts"
                 / "04_merge_results.py")
# AFR added by the 2026-10-23 scope expansion (PREMISES.md addendum).
COHORTS = ["combined", "EUR", "AFR"]
# broad first, because it is the declared phenotype and the one every figure reads.
PHENOTYPES = ["broad", "bilateral", "tinnitus"]
# Present or not, these must exist: they are the arms the Confluence page reports.
REQUIRED = {f"{s}_broad_{c}" for s in ("burden", "burden_am", "synonymous")
            for c in COHORTS}
# burden_am is the presented arm from 2026-10-28 (PREMISES.md addendum); burden is the
# pure BRaVa standard, kept because the comparability argument and the declared test
# both rest on it.
SETS = {"burden": 9, "burden_am": 9, "synonymous": 3}
CHROMS = range(1, 23)
ALPHA = 0.05
Q_BAR = 0.10


def _borrow_acat():
    """Import pmbb_hl's acat rather than restating it. If that file moves or its
    function is renamed, this refuses instead of silently falling back to a local
    copy that could drift."""
    if not PMBB_HL_MERGE.exists():
        sys.exit(f"REFUSING: {PMBB_HL_MERGE} not found. The BRaVa arm combines "
                 f"p-values with pmbb_hl's function so the two are comparable; it "
                 f"will not substitute its own.")
    spec = importlib.util.spec_from_file_location("pmbb_hl_merge", PMBB_HL_MERGE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if not hasattr(mod, "acat"):
        sys.exit(f"REFUSING: {PMBB_HL_MERGE} no longer defines acat().")
    return mod.acat


acat = _borrow_acat()


def in_flight():
    try:
        # BOTH job names. The AFR expansion runs under bv_afr, so checking only
        # bv_s2 would let the merge start while chr17 was still being written.
        live = []
        for name in ("bv_s2", "bv_afr", "bv_am", "bv_oth"):
            out = subprocess.run(["bjobs", "-J", name], capture_output=True,
                                 text=True, timeout=60).stdout
            live += [l for l in out.splitlines() if " RUN " in l or " PEND " in l]
    except (FileNotFoundError, subprocess.TimeoutExpired):
        return None
    return live


def tags_for(sub):
    """Which (phenotype, cohort) cells of this set actually ran, in a fixed order.

    Read off the directory tree rather than assumed, because the two are not the same
    cross product: the broad arms ran in three separate submissions and the other two
    phenotypes in a fourth. A hardcoded loop over phenotypes would either crash on an
    arm that was never submitted or, worse, quietly omit one that was."""
    found = []
    for pheno in PHENOTYPES:
        for cohort in COHORTS:
            tag = f"{pheno}_{cohort}"
            d = STEP2 / sub / tag
            if d.is_dir() and any(d.glob(f"{tag}_chr*.txt")):
                found.append(tag)
    return found


def load(sub, tag):
    parts = []
    for c in CHROMS:
        f = STEP2 / sub / tag / f"{tag}_chr{c}.txt"
        if not f.exists():
            raise FileNotFoundError(f"{sub}/{tag} chr{c}: absent")
        d = pd.read_csv(f, sep="\t")
        if d.empty:
            raise ValueError(f"{sub}/{tag} chr{c}: header only")
        d["CHR"] = c
        parts.append(d)
    return pd.concat(parts, ignore_index=True)


def main():
    live = in_flight()
    if live:
        sys.exit(f"REFUSING: {len(live)} step 2 tasks still in flight.")
    OUT.mkdir(parents=True, exist_ok=True)
    have = {f"{sub}_{tag}" for sub in SETS for tag in tags_for(sub)}
    missing = sorted(REQUIRED - have)
    if missing:
        sys.exit(f"REFUSING: the declared broad arms are not on disk: "
                 f"{', '.join(missing)}. Discovery found {len(have)} arms; writing a "
                 f"report without the arms the write-up reports would make the merge "
                 f"look successful.")
    report = {"arms": {}, "acat_source": str(PMBB_HL_MERGE)}

    for sub, expect_cells in SETS.items():
        for tag in tags_for(sub):
            key = f"{sub}_{tag}"
            d = load(sub, tag)

            # SAIGE's own Cauchy row combines the cells INCLUDING duplicates; the
            # omnibus is recomputed here after removing them, as in pmbb_hl.
            cells = d[d.Group != "Cauchy"].copy()
            n_cells = len(cells)
            keyed = cells.assign(
                _k=list(zip(cells.max_MAF.astype(str),
                            cells.MAC.round(10), cells.Pvalue.round(12))))
            ded = keyed.drop_duplicates(subset=["Region", "_k"])
            n_dropped = n_cells - len(ded)

            om = (ded.groupby("Region")
                     .agg(omnibus_p=("Pvalue", lambda s: acat(s.values)),
                          best_cell_p=("Pvalue", "min"),
                          cells_used=("Pvalue", "size"),
                          CHR=("CHR", "first"))
                     .reset_index())
            bar = ALPHA / len(om)
            om["bonferroni_bar"] = bar
            om["bonferroni_significant"] = om.omnibus_p < bar
            rej, q, _, _ = multipletests(om.omnibus_p.values, alpha=Q_BAR,
                                         method="fdr_bh")
            om["fdr_q"], om["fdr_significant"] = q, rej
            om = om.sort_values("omnibus_p")

            om.to_csv(OUT / f"omnibus_{key}.tsv", sep="\t", index=False)
            cells.drop(columns=[c for c in cells.columns if c.startswith("_")]) \
                 .to_csv(OUT / f"cells_{key}.tsv", sep="\t", index=False)

            best = om.iloc[0]
            report["arms"][key] = {
                "genes": len(om), "cells": n_cells,
                "duplicate_cells_dropped": n_dropped,
                "median_cells_per_gene": float(om.cells_used.median()),
                "expected_cells_per_gene": expect_cells,
                "min_omnibus_p": float(best.omnibus_p),
                "best_gene": str(best.Region),
                "bonferroni_bar": float(bar),
                "bonferroni_hits": int(om.bonferroni_significant.sum()),
                "min_q": float(om.fdr_q.min()),
                "fdr_hits": int(om.fdr_significant.sum()),
            }
            e = report["arms"][key]
            print(f"  {key:<26}{e['genes']:>7,} genes  min p {e['min_omnibus_p']:.3e}  "
                  f"{e['best_gene']:<10} q {e['min_q']:.4f}  "
                  f"hits {e['bonferroni_hits']}/{e['fdr_hits']}  "
                  f"dup {e['duplicate_cells_dropped']:,}")

    (OUT / "03_merge.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"\nwritten: results/omnibus_*.tsv, cells_*.tsv, 03_merge.json")

    syn = {k: v for k, v in report["arms"].items() if k.startswith("synonymous")}
    noisy = [k for k, a in syn.items() if a["bonferroni_hits"] or a["fdr_hits"]]
    if noisy:
        print(f"\n  *** THE SYNONYMOUS CONTROL IS NOT FLAT in {', '.join(noisy)}. "
              f"PREMISES.md P4 expected nothing here. Something structural separates "
              f"cases from controls, and no other check in this project would have "
              f"caught it.")
    else:
        print(f"\n  synonymous control: flat in all {len(syn)} arms, as PREMISES.md "
              f"P4 expected")


if __name__ == "__main__":
    main()
