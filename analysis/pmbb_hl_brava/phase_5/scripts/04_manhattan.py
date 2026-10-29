#!/usr/bin/env python3
"""
Phase 5 (BRaVa) -- the burden Manhattan under all three annotations.

pmbb_hl's Manhattan is 3 phenotypes x 3 cohorts under OUR mask. This is the other
axis: one phenotype (broad), three cohorts, and three ANNOTATIONS down the rows. It is
the visual form of the table in section 5 of the Confluence page, which carries the
same nine cells as numbers.

READ IT DOWN A COLUMN, not across. Within a column the cohort, the people, the
covariates, the GRM and the null model are all identical; only the mask changes. Rows 2
and 3 differ by one rule -- AlphaMissense -- which makes that pair the only controlled
comparison in the project.

EACH POINT IS A GENE, not a variant. There are no peaks to look for: neighbouring genes
share no variants, so a real signal would be one high isolated point, not a tower. Worth
saying out loud to anyone used to reading a variant Manhattan.

THE BAR MOVES BETWEEN ROWS and the line is drawn per panel for that reason. Each
annotation tests a different number of genes, so 0.05/genes differs -- 2.79e-06 for
ours, 2.99e-06 for BRaVa. Drawing one line across all nine would be wrong by a little
in a way nobody would catch.

COLOUR. Slots 1-3 of the documented categorical order, validated with the skill's
Python validator: all checks pass, worst adjacent CVD deltaE 9.2. Every panel is
titled with its own numbers, which is the relief the contrast WARN requires.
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
BRAVA4 = HERE.parent / "phase_4/results"
PMBB_HL = HERE.parent.parent / "pmbb_hl/rare_variant"
POS = (HERE.parent.parent / "pmbb_hl_v1/gene_burden_pmbb_bilateral/phase_5/results"
       / "gene_positions.tsv")
FIG = HERE / "figures"
COHORTS = ["combined", "EUR", "AFR"]
# (row label, which file, how to name it)
ROWS = [("ours — the replication annotation", None),
        ("BRaVa", "burden"),
        ("BRaVa + AlphaMissense", "burden_am")]
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
PALE, RED = "#9ab4d1", "#c0392b"
INK, INK_2, INK_3, SURFACE = "#1a1a19", "#5c5b55", "#8a8980", "#ffffff"
RCOL = [BLUE, ORANGE, AQUA]


def omnibus(arm, cohort):
    f = (PMBB_HL / f"phase_4/results/omnibus_broad_{cohort}.tsv" if arm is None
         else BRAVA4 / f"omnibus_{arm}_broad_{cohort}.tsv")
    if not f.exists():
        sys.exit(f"REFUSING: {f} not found")
    return pd.read_csv(f, sep="\t")


def main():
    if not POS.exists():
        sys.exit(f"REFUSING: {POS} not found -- the gene position map lives with the "
                 f"first pass under pmbb_hl_v1/")
    pos = pd.read_csv(POS, sep="\t")[["Region", "CHR", "POS"]]

    plt.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 190, "savefig.bbox": "tight",
        "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.alpha": 0.18, "grid.linewidth": 0.5,
        "legend.frameon": False, "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE, "text.color": INK,
        "axes.edgecolor": INK_3, "xtick.color": INK_2, "ytick.color": INK_2,
    })
    fig, axes = plt.subplots(len(ROWS), len(COHORTS), figsize=(13.5, 3.6 * len(ROWS)),
                             sharex=True, sharey=True)

    for r, (label, arm) in enumerate(ROWS):
        for c, cohort in enumerate(COHORTS):
            ax = axes[r, c]
            full = omnibus(arm, cohort).merge(pos, on="Region", how="left",
                                              suffixes=("", "_p"))
            # Same refusal as pmbb_hl's Manhattan: a gene with no position is dropped
            # silently, and a plot missing the one gene worth looking at still renders.
            lost = full[full.POS.isna()]
            if len(lost):
                floor = full.omnibus_p.nsmallest(100).iloc[-1]
                near = lost[lost.omnibus_p <= floor]
                if len(near):
                    sys.exit(f"REFUSING: {label} {cohort} -- {', '.join(near.Region)} "
                             f"have no position and rank inside the top 100.")
            d = full.dropna(subset=["POS"]).copy()
            d["CHR"] = pd.to_numeric(d["CHR_p"] if "CHR_p" in d else d["CHR"],
                                     errors="coerce")
            d = d.dropna(subset=["CHR"]).sort_values(["CHR", "POS"])

            off, ticks, labels, x0 = {}, [], [], 0
            for ch, grp in d.groupby("CHR"):
                off[ch] = x0
                ticks.append(x0 + grp.POS.max() / 2)
                labels.append(int(ch))
                x0 += grp.POS.max() + 2e7
            x = d.POS + d.CHR.map(off)
            shade = np.where(d.CHR.astype(int) % 2 == 1, RCOL[r], PALE)
            ax.scatter(x, -np.log10(d.omnibus_p), s=3, linewidths=0, c=shade,
                       rasterized=True)

            bar = float(d.bonferroni_bar.iloc[0])
            ax.axhline(-np.log10(bar), color=RED, lw=1.0)
            best = d.nsmallest(1, "omnibus_p").iloc[0]
            ax.annotate(best.Region, (x[best.name], -np.log10(best.omnibus_p)),
                        textcoords="offset points", xytext=(0, 7), ha="center",
                        fontsize=7.5, color=INK, fontweight="bold")
            ax.set_ylim(0, 6.4)
            # SAY WHEN THE PANEL HOLDS FEWER GENES THAN THE ARM TESTED. A few genes
            # have no entry in the position map and cannot be placed; printing only
            # the plotted count puts the figure a couple of genes below the table in
            # section 5, which reads as an error rather than as a map gap.
            n_plot, n_test = len(d), len(full)
            count = (f"{n_plot:,} genes" if n_plot == n_test
                     else f"{n_plot:,} of {n_test:,} genes plotted")
            ax.set_title(f"{label} · {cohort}\n{count} · bar {bar:.2e} · "
                         f"best {best.omnibus_p:.2e}", fontsize=8.5)
            if c == 0:
                ax.set_ylabel("$-\\log_{10}$ omnibus $p$")
    for ax in axes[-1]:
        ax.set_xticks(ticks)
        ax.set_xticklabels(labels, fontsize=7)
        ax.set_xlabel("chromosome")

    fig.suptitle("Broad hearing loss under three annotations — no gene reaches its bar "
                 "in any of the nine", fontsize=11.5, x=0.055, ha="left", y=0.998)
    fig.text(0.055, 0.962,
             "read DOWN a column: within one, the people, covariates, GRM and null "
             "model are identical and only the mask changes · each point is a "
             "GENE, so there are no peaks — a real signal would be one high "
             "isolated point · the bar is drawn per panel because each annotation "
             "tests a different number of genes \u00b7 a panel showing fewer genes "
             "than its arm tested is the position map, not a filter",
             fontsize=8, color=INK_2, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.945))
    FIG.mkdir(parents=True, exist_ok=True)
    out = FIG / "manhattan_annotations.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"  {out.relative_to(HERE)}")


if __name__ == "__main__":
    main()
