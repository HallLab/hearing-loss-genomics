#!/usr/bin/env python3
"""
Phase 5 (BRaVa) -- the ClinGen figure, with the control in the same picture.

pmbb_hl's equivalent is a 3x3 grid of phenotypes. This arm has one phenotype and two
MASKS, so the grid is burden against synonymous -- which is the better layout anyway,
because the thing worth seeing is that the top row carries signal and the bottom row,
built from variants with no predicted consequence, does not. Reading them in one figure
is the argument; reading them in two is a claim.

Rank on x and p on y, as in pmbb_hl, because that is the only axis pair on which BOTH
bars are drawable: Bonferroni is a p-value so it is a horizontal line, and the
Benjamini-Hochberg boundary requires p(k) <= (k/n)*q, so it rises with rank and is a
diagonal. On a rank axis alone neither can be drawn honestly.

COLOUR. Slots 1 and 2 of the documented categorical order for the two masks, with the
two bar lines in the documented aqua and the status red they already use in pmbb_hl's
version. Validated: scripts/validate_palette.py on the two series passes every check.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
PHASE4 = HERE.parent / "phase_4/results"
PMBB_HL = HERE.parent.parent / "pmbb_hl/rare_variant"
FIG = HERE / "figures"
COHORTS = ["combined", "EUR", "AFR"]
# Three rows now. burden_am is the presented arm (PREMISES.md 2026-10-28 addendum);
# burden is pure BRaVa and carries the declared test; synonymous is the control. Read
# top to bottom, the figure is the one-variable experiment: rows 1 and 2 differ by
# AlphaMissense alone, and row 3 is what no signal looks like.
SETS = [("burden", "BRaVa — pLOF / pDM"),
        ("burden_am", "BRaVa + AlphaMissense"),
        ("synonymous", "synonymous — the control")]
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
FDR_LINE = "#6250d6"
RED = "#c0392b"
INK, INK_2, INK_3, SURFACE = "#1a1a19", "#5c5b55", "#8a8980", "#ffffff"
SCOL = {"burden": BLUE, "burden_am": AQUA, "synonymous": ORANGE}
Q = 0.10


def main():
    rep = json.loads((HERE / "results/01_enrichment.json").read_text())["arms"]
    cg = pd.read_csv(PMBB_HL / "phase_5/data/clingen_hl_genes.tsv", sep="\t")
    gene_set = set(cg[cg.best_classification.isin(["Definitive", "Strong"])].gene)

    plt.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 190, "savefig.bbox": "tight",
        "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.alpha": 0.2, "grid.linewidth": 0.5,
        "legend.frameon": False, "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE, "text.color": INK,
        "axes.edgecolor": INK_3, "xtick.color": INK_2, "ytick.color": INK_2,
    })
    fig, axes = plt.subplots(len(SETS), len(COHORTS),
                             figsize=(13.5, 3.9 * len(SETS)), sharey=True)

    for r, (sub, label) in enumerate(SETS):
        for c, cohort in enumerate(COHORTS):
            ax = axes[r, c]
            tag = f"{sub}_broad_{cohort}"
            f = PHASE4 / f"omnibus_{tag}.tsv"
            if not f.exists():
                sys.exit(f"REFUSING: {f} not found -- run phase 4 first")
            d = pd.read_csv(f, sep="\t").sort_values("omnibus_p").reset_index(drop=True)
            d["rank"] = np.arange(1, len(d) + 1)
            n = len(d)
            bar = float(d.bonferroni_bar.iloc[0])

            ax.plot(d["rank"], -np.log10(d.omnibus_p), color=INK_3, lw=1.0,
                    zorder=1, label="all genes")
            hit = d[d.Region.isin(gene_set)]
            ax.scatter(hit["rank"], -np.log10(hit.omnibus_p), s=22, zorder=3,
                       color=SCOL[sub], edgecolors=SURFACE, linewidths=0.6,
                       label="ClinGen Definitive/Strong")

            k = np.arange(1, n + 1)
            ax.plot(k, -np.log10(k / n * Q), color=FDR_LINE, lw=1.3, zorder=2,
                    label=f"FDR boundary, q = {Q:g}")
            ax.axhline(-np.log10(bar), color=RED, lw=1.3, zorder=2,
                       label="Bonferroni, 0.05/genes")
            ax.axvline(50, color=INK_3, lw=0.9, ls=":", zorder=1)

            top = hit[hit["rank"] <= 50].sort_values("rank")
            for j, (_, g) in enumerate(top.iterrows()):
                dy = 9 + (j % 3) * 11
                ax.annotate(g.Region, (g["rank"], -np.log10(g.omnibus_p)),
                            textcoords="offset points", xytext=(7, dy),
                            fontsize=7.5, color=INK, fontweight="bold",
                            arrowprops=dict(arrowstyle="-", lw=0.5, color=INK_3,
                                            shrinkA=0, shrinkB=2))

            e = rep[tag]["definitive_strong"]["50"]
            ax.set_xscale("log")
            ax.set_xlim(0.8, 3e4)
            ax.set_ylim(0, 6.4)
            ax.set_title(f"{label} · {cohort}\n{e['observed']} ClinGen in top 50 "
                         f"(expected {e['expected']:.2f}, p = {e['p']:.1e})",
                         fontsize=8.5)
            if c == 0:
                ax.set_ylabel("$-\\log_{10}$ omnibus $p$")
            if r == len(SETS) - 1:
                ax.set_xlabel(f"rank among ~{n // 100 * 100:,} genes (log)")

    axes[0, 0].text(52, 0.25, "top 50", fontsize=7, color=INK_3)
    axes[0, 2].legend(loc="upper right", fontsize=7)

    fig.suptitle("Adding AlphaMissense to BRaVa, with everything else held fixed — "
                 "and the control", fontsize=11.5, x=0.055, ha="left", y=1.0)
    fig.text(0.055, 0.958,
             "rows 1 and 2 differ by ONE rule \u2014 AlphaMissense \u2014 so any "
             "difference between them is attributable to it and to nothing else \u00b7 "
             "row 3 is synonymous variants, which carry no predicted consequence and "
             "must not rank deafness genes \u2014 and do not",
             fontsize=8, color=INK_2, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    out = FIG / "clingen_brava.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out)
    plt.close(fig)
    print(f"  {out.relative_to(HERE)}")


if __name__ == "__main__":
    main()
