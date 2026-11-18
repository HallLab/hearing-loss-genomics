#!/usr/bin/env python3
"""
Phase 4 -- merge, deduplicate, combine, apply the bars. pmbb_hl_brava's rules exactly.

`acat` is imported from pmbb_hl, as pmbb_hl_brava imports it; the dedup key
(max_MAF, MAC rounded to 1e-10, Pvalue rounded to 1e-12) and the Benjamini-Hochberg
call are the same lines as pmbb_hl_brava/phase_4/scripts/03_merge_results.py. A merge
that differed by one rounding would be validating itself rather than that one.

Every arm is required by name: a missing chromosome refuses rather than shrinking the
gene count, which would also quietly loosen the Bonferroni bar the declared test uses.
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
TAGS = ["bc_combined", "bc_EUR", "bc_AFR", "bc_crep_combined"]
SETS = {"burden": 9, "burden_am": 9, "synonymous": 3}
CHROMS = range(1, 23)
ALPHA = 0.05
Q_BAR = 0.10


def _borrow_acat():
    if not PMBB_HL_MERGE.exists():
        sys.exit(f"REFUSING: {PMBB_HL_MERGE} not found; will not substitute a local acat.")
    spec = importlib.util.spec_from_file_location("pmbb_hl_merge", PMBB_HL_MERGE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if not hasattr(mod, "acat"):
        sys.exit(f"REFUSING: {PMBB_HL_MERGE} no longer defines acat().")
    return mod.acat


acat = _borrow_acat()


def in_flight():
    try:
        live = []
        for name in ("pc_s1", "pc_s2"):
            out = subprocess.run(["bjobs", "-J", name], capture_output=True,
                                 text=True, timeout=60).stdout
            live += [l for l in out.splitlines() if " RUN " in l or " PEND " in l]
    except (FileNotFoundError, subprocess.TimeoutExpired):
        return None
    return live


def load(sub, tag):
    parts = []
    for c in CHROMS:
        f = STEP2 / sub / tag / f"{tag}_chr{c}.txt"
        if not f.exists():
            raise SystemExit(f"REFUSING: {sub}/{tag} chr{c} absent")
        d = pd.read_csv(f, sep="\t")
        if d.empty:
            raise SystemExit(f"REFUSING: {sub}/{tag} chr{c} header only")
        d["CHR"] = c
        parts.append(d)
    return pd.concat(parts, ignore_index=True)


def main():
    live = in_flight()
    if live:
        sys.exit(f"REFUSING: {len(live)} tasks still in flight.")
    report = {"arms": {}, "acat_source": str(PMBB_HL_MERGE)}

    for sub, expect_cells in SETS.items():
        for tag in TAGS:
            key = f"{sub}_{tag}"
            d = load(sub, tag)
            cells = d[d.Group != "Cauchy"].copy()
            n_cells = len(cells)
            keyed = cells.assign(
                _k=list(zip(cells.max_MAF.astype(str),
                            cells.MAC.round(10), cells.Pvalue.round(12))))
            ded = keyed.drop_duplicates(subset=["Region", "_k"])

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
            cells.to_csv(OUT / f"cells_{key}.tsv", sep="\t", index=False)

            best = om.iloc[0]
            report["arms"][key] = {
                "genes": len(om), "cells": n_cells,
                "duplicate_cells_dropped": n_cells - len(ded),
                "expected_cells_per_gene": expect_cells,
                "min_omnibus_p": float(best.omnibus_p), "best_gene": str(best.Region),
                "bonferroni_bar": float(bar),
                "bonferroni_hits": int(om.bonferroni_significant.sum()),
                "fdr_hits": int(om.fdr_significant.sum()),
            }
            e = report["arms"][key]
            print(f"  {key:<28}{e['genes']:>7,} genes  min p {e['min_omnibus_p']:.3e}  "
                  f"{e['best_gene']:<10} hits {e['bonferroni_hits']}/{e['fdr_hits']}")

    (OUT / "03_merge.json").write_text(json.dumps(report, indent=2) + "\n")
    print("\nwritten: results/omnibus_*.tsv, cells_*.tsv, 03_merge.json")


if __name__ == "__main__":
    main()
