"""Figure: absolute number of ZNF175 carriers among tinnitus cases and controls, by release and mask.

Rows    : PMBB release; within each, one bar for cases and one for controls
Columns : mask (Park pLOF, BRaVa pLOF+pDM, BRaVa + AlphaMissense)
Label   : "<carriers> of <group size> (<%>)"

Input : results/znf175_carriers_by_mask.tsv (04_carriers.py). Output: results/znf175_carriers_counts.png
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parents[1]
t = pd.read_csv(HERE / "results/znf175_carriers_by_mask.tsv", sep="\t", index_col=0)

COHORTS = ["F17 11K WES (Park)", "v2.0", "v3.0", "v4.0"]
LABELS = ["Freeze17\n(Park's cohort)", "v2.0", "v3.0", "v4.0"]
MASKS = [("park_pLOF", "Park pLOF"), ("brava_pLOF_pDM", "BRaVa (pLOF + pDM)"),
         ("brava_am_pLOF_pDM", "BRaVa + AlphaMissense")]
# reference palette (light): categorical slots 1-2; text / grid tokens
CASE, CTRL = "#2a78d6", "#eb6834"
INK, INK2, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e1", "#fcfcfb"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": GRID,
                     "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False})

fig, axes = plt.subplots(1, 3, figsize=(13, 5.6), facecolor=SURFACE, sharey=True,
                         gridspec_kw={"wspace": 0.08, "left": 0.09, "right": 0.985, "top": 0.8, "bottom": 0.13})
H = 0.36                                   # bar height; cases above, controls below the release line
y = np.arange(len(COHORTS))[::-1] * 1.2

for ax, (m, name) in zip(axes, MASKS):
    ax.set_facecolor(SURFACE)
    xmax = max(int(t.loc[f"{m} | carrier controls", c]) for c in COHORTS)
    for yi, c in zip(y, COHORTS):
        n_case, n_ctrl = int(float(t.loc["cases", c])), int(float(t.loc["controls", c]))
        a, b = int(t.loc[f"{m} | carrier cases", c]), int(t.loc[f"{m} | carrier controls", c])
        for val, n, yy, col in [(a, n_case, yi + H / 2 + 0.02, CASE), (b, n_ctrl, yi - H / 2 - 0.02, CTRL)]:
            ax.barh(yy, max(val, xmax * 0.004), height=H, color=col, edgecolor=SURFACE, lw=0)
            ax.text(val + xmax * 0.02, yy, f"{val} of {n:,} ({100 * val / n:.2f}%)",
                    va="center", fontsize=8, color=INK if col == CASE else INK2,
                    fontweight="bold" if col == CASE else "normal")
    ax.set_xlim(0, xmax * 1.75)
    ax.set_yticks(y, LABELS)
    ax.tick_params(length=0)
    ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_xlabel("number of carriers", color=INK2)
    ax.set_title(name, loc="left", fontsize=10.5, color=INK, fontweight="bold")
    for s in ("left",):
        ax.spines[s].set_color(GRID)

from matplotlib.patches import Patch
fig.legend(handles=[Patch(color=CASE, label="tinnitus cases"), Patch(color=CTRL, label="controls")],
           loc="upper right", bbox_to_anchor=(0.985, 0.955), ncol=2, frameon=False, fontsize=9, labelcolor=INK2)

fig.suptitle("ZNF175 carriers among tinnitus cases and controls, by PMBB release",
             x=0.09, ha="left", y=0.965, fontsize=13, color=INK, fontweight="bold")
fig.text(0.09, 0.875, "Each bar = people carrying ≥1 qualifying ZNF175 variant; label = carriers of group size (%). "
         "Freeze17: 3% of cases vs 0.2% of controls.\nFrom v2 on, the case and control percentages "
         "become nearly equal. BRaVa pLOF alone (LOFTEE HC): 0 carrier cases in every release.",
         fontsize=8.8, color=INK2, ha="left", va="center")
fig.text(0.09, 0.015, "Tinnitus = phecode 389.4, Park rule (≥2 dates; PheWAS controls); genotyped participants only. "
         "v2–v4 include the Freeze17 participants.", fontsize=7.5, color=MUTED, ha="left")
out = HERE / "results/znf175_carriers_counts.png"
fig.savefig(out, dpi=200, facecolor=SURFACE)
print(out)
