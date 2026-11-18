#!/usr/bin/env python3
"""
Phase 5 -- the declared test (PREMISES.md P5), and everything around it.

PRIMARY, and the only line that can say "validated":
    BRCA2, burden (pure BRaVa), bc_combined: omnibus p < that arm's Bonferroni bar,
    with a positive pLOF effect.

Everything else is printed beside it and labelled secondary or control. The verdict is
computed from the primary line alone, so no secondary result can be promoted into it.

LAMBDA here is median(chi2_1 of the omnibus p) / 0.4549. The omnibus is a Cauchy
combination of correlated cells, so this is a calibration indicator rather than a
textbook lambda -- read it comparatively (synonymous against burden, arm against arm),
not against 1.00 to the second decimal.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

HERE = Path(__file__).resolve().parents[1]
P4 = HERE.parent / "phase_4/results"
OUT = HERE / "results"

PARK = {"BRCA2": 1.72e-07, "BRCA1": 1.29e-04}
PRIMARY = ("burden", "bc_combined", "BRCA2")
SETS = ["burden", "burden_am", "synonymous"]
TAGS = ["bc_combined", "bc_EUR", "bc_AFR", "bc_crep_combined"]


def lam(p):
    return float(np.median(chi2.isf(p.clip(1e-300, 1), 1)) / chi2.ppf(0.5, 1))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows, cells_out, arms = [], [], {}
    for s in SETS:
        for t in TAGS:
            om = pd.read_csv(P4 / f"omnibus_{s}_{t}.tsv", sep="\t")
            om["rank"] = range(1, len(om) + 1)
            cells = pd.read_csv(P4 / f"cells_{s}_{t}.tsv", sep="\t")
            arms[f"{s}_{t}"] = {"genes": len(om), "bar": float(om.bonferroni_bar.iloc[0]),
                                "lambda": round(lam(om.omnibus_p), 3),
                                "bonferroni_hits": om.loc[om.bonferroni_significant,
                                                          "Region"].tolist()}
            for g in PARK:
                hit = om[om.Region == g]
                if hit.empty:
                    rows.append({"set": s, "arm": t, "gene": g, "omnibus_p": None})
                    continue
                r = hit.iloc[0]
                rows.append({"set": s, "arm": t, "gene": g,
                             "omnibus_p": float(r.omnibus_p), "rank": int(r["rank"]),
                             "of": len(om), "bar": float(r.bonferroni_bar),
                             "below_bar": bool(r.bonferroni_significant),
                             "fdr_q": float(r.fdr_q), "park_p": PARK[g]})
                c = cells[cells.Region == g][["Group", "max_MAF", "Pvalue", "BETA_Burden",
                                              "MAC_case", "MAC_control"]]
                cells_out.append(c.assign(set=s, arm=t, gene=g))

    tab = pd.DataFrame(rows)
    cells = pd.concat(cells_out, ignore_index=True)
    tab.to_csv(OUT / "01_brca.tsv", sep="\t", index=False)
    cells.to_csv(OUT / "01_brca_cells.tsv", sep="\t", index=False)

    s, t, g = PRIMARY
    prim = tab[(tab.set == s) & (tab.arm == t) & (tab.gene == g)].iloc[0]
    plof = cells[(cells.set == s) & (cells.arm == t) & (cells.gene == g)
                 & (cells.Group == "pLOF")]
    beta_pos = bool((plof.BETA_Burden > 0).all()) if len(plof) else False
    validated = bool(prim.below_bar) and beta_pos

    syn = tab[tab.set == "synonymous"]
    syn_brca_clean = not bool(syn.below_bar.fillna(False).any())
    syn_flat = all(not arms[f"synonymous_{t}"]["bonferroni_hits"] for t in TAGS)

    report = {"primary": {"set": s, "arm": t, "gene": g,
                          "omnibus_p": prim.omnibus_p, "bar": prim.bar,
                          "rank": int(prim["rank"]), "plof_beta_positive": beta_pos,
                          "park_p": PARK[g]},
              "VERDICT": "VALIDATED" if validated else "NOT VALIDATED",
              "controls": {"synonymous_brca_not_significant": syn_brca_clean,
                           "synonymous_exome_flat": syn_flat},
              "arms": arms}
    (OUT / "01_evaluate.json").write_text(json.dumps(report, indent=2, default=float) + "\n")

    pd.set_option("display.width", 200)
    print(tab.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
    print("\nlambda / Bonferroni hits by arm")
    for k, a in arms.items():
        print(f"  {k:<30} λ {a['lambda']:.3f}  hits {a['bonferroni_hits'][:8]}")
    print(f"\nPRIMARY  {g} {s} {t}: p = {prim.omnibus_p:.3e} vs bar {prim.bar:.3e}, "
          f"rank {int(prim['rank'])}, pLOF β > 0: {beta_pos}   (Park: {PARK[g]:.2e})")
    print(f"controls synonymous BRCA clean: {syn_brca_clean}; synonymous flat: {syn_flat}")
    print(f"\nVERDICT: {report['VERDICT']}")


if __name__ == "__main__":
    main()
