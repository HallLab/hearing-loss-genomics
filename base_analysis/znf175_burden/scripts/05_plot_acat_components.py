"""Figure: what drives the BRaVa ACAT p - its three component masks, per release.

Panels  : BRaVa | BRaVa + AlphaMissense
Rows    : PMBB release; within each, one dot per component (pLOF, pDM, pLOF+pDM) and the ACAT
x       : -log10 p (primary model: Firth EUR+AFR, penalised LR)
Right   : carrier cases per component, so a p can be read against how many cases carry it

Input : results/znf175_burden_by_mask.tsv, results/znf175_burden_side_by_side.tsv (03_firth.R)
Output: results/znf175_burden_acat_components.png
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parents[1]
res = pd.read_csv(HERE / "results/znf175_burden_by_mask.tsv", sep="\t")
res = res[res.model == "Firth EUR+AFR (primary)"].set_index(["release", "mask"])
side = pd.read_csv(HERE / "results/znf175_burden_side_by_side.tsv", sep="\t").set_index("release")

RELS = ["F17", "v2.0", "v3.0", "v4.0"]
LABELS = ["Freeze17\n(Park's cohort)", "v2.0", "v3.0", "v4.0"]
# reference palette (light): categorical slots 1-3 for the components; ACAT in ink
COMP = [("pLOF", "pLOF (LOFTEE HC)", "#2a78d6"), ("pDM", "pDM", "#eb6834"),
        ("pLOF_pDM", "pLOF + pDM", "#1baf7a")]
INK, INK2, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e1", "#fcfcfb"
PANELS = [("brava", "BRaVa", "BRaVa_ACAT"), ("brava_am", "BRaVa + AlphaMissense", "BRaVa_AM_ACAT")]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": GRID,
                     "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False})

fig, axes = plt.subplots(1, 2, figsize=(13, 5.4), facecolor=SURFACE, sharey=True,
                         gridspec_kw={"wspace": 0.05, "left": 0.09, "right": 0.99, "top": 0.79, "bottom": 0.14})
y = np.arange(len(RELS))[::-1] * 1.0
OFF = {"pLOF": 0.22, "pDM": 0.07, "pLOF_pDM": -0.08}
XMAX = 7.6

for ax, (pre, name, acat) in zip(axes, PANELS):
    ax.set_facecolor(SURFACE)
    for yi, r in zip(y, RELS):
        xs = []
        for c, _, col in COMP:
            row = res.loc[(r, f"{pre}_{c}")]
            x = -np.log10(row.p)
            xs.append(x)
            ax.scatter(x, yi + OFF[c], s=60, color=col, edgecolor=SURFACE, lw=2, zorder=3)
        xa = -np.log10(side.loc[r, acat])
        ax.plot([min(xs), max(xs)], [yi - 0.23] * 2, color=GRID, lw=1.5, zorder=1)
        ax.scatter(xa, yi - 0.23, s=70, marker="D", color=INK, edgecolor=SURFACE, lw=2, zorder=3)
        cc = [int(res.loc[(r, f"{pre}_{c}"), "carrier_cases"]) for c, _, _ in COMP]
        ax.text(XMAX - 0.05, yi, f"carrier cases\n{cc[0]} · {cc[1]} · {cc[2]}", ha="right", va="center",
                fontsize=7.8, color=INK2, linespacing=1.4)
    for p, lab in [(0.05, "p = 0.05"), (2.5e-6, "exome-wide\n(2.5e-6)")]:
        ax.axvline(-np.log10(p), color=MUTED, lw=1, ls=(0, (3, 3)), zorder=0)
        ax.text(-np.log10(p) + 0.06, y[0] + 0.5, lab, fontsize=7.5, color=MUTED, va="top")
    ax.set_xlim(0, XMAX); ax.set_xticks(range(0, 7)); ax.set_ylim(y[-1] - 0.55, y[0] + 0.55)
    ax.set_yticks(y, LABELS); ax.tick_params(length=0)
    ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_xlabel("−log10 p  (further right = stronger)", color=INK2, loc="left")
    ax.set_title(name, loc="left", fontsize=10.5, color=INK, fontweight="bold")
    ax.spines["left"].set_color(GRID)

handles = [Line2D([], [], ls="", marker="o", ms=8, color=col, label=lab) for _, lab, col in COMP]
handles.append(Line2D([], [], ls="", marker="D", ms=7, color=INK, label="ACAT (combined)"))
fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.99, 0.955), ncol=4, frameon=False,
           fontsize=8.5, labelcolor=INK2, handletextpad=0.2, columnspacing=1.2)
fig.suptitle("ZNF175 × tinnitus: which BRaVa mask drives the combined p", x=0.09, ha="left", y=0.965,
             fontsize=13, color=INK, fontweight="bold")
fig.text(0.09, 0.865, "Each dot is one component mask's burden-test p; the diamond is their Cauchy (ACAT) "
         "combination. pLOF (HC) never has a carrier case,\nso the signal sits in pDM, which holds the LOFTEE LC "
         "last-exon truncations. Carrier cases listed as pLOF · pDM · pLOF+pDM.",
         fontsize=8.8, color=INK2, ha="left", va="center")
fig.text(0.09, 0.02, "Firth logistic, EUR + AFR (age, age², sex, PC1–10; ancestry-specific covariates), penalised-LR p. "
         "Exome-wide line = 0.05 / 20,000 genes. v2–v4 include the Freeze17 participants.",
         fontsize=7.5, color=MUTED, ha="left")
out = HERE / "results/znf175_burden_acat_components.png"
fig.savefig(out, dpi=200, facecolor=SURFACE)
print(out)
