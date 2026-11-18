"""Figure: ZNF175 carriers among tinnitus cases vs controls, by release and mask.

A  dumbbell  - % carriers in cases vs controls per cohort (Park pLOF mask)
B  forest    - Fisher conditional OR + exact 95% CI per cohort, one panel per mask

Input : results/znf175_carriers_by_mask.tsv (04_carriers.py). Output: results/znf175_carriers_plot.png
Unadjusted (no ancestry / PCs / age / sex) - orientation only, not a burden test.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats.contingency import odds_ratio

HERE = Path(__file__).resolve().parents[1]
t = pd.read_csv(HERE / "results/znf175_carriers_by_mask.tsv", sep="\t", index_col=0)

COHORTS = ["F17 11K WES (Park)", "v2.0", "v3.0", "v4.0"]
LABELS = ["Freeze17 (Park)", "v2.0", "v3.0", "v4.0"]
MASKS = [("park_pLOF", "Park pLOF"), ("brava_pLOF_pDM", "BRaVa pLOF + pDM"),
         ("brava_am_pLOF_pDM", "BRaVa + AlphaMissense")]

# reference palette (light): series-1 blue; text / grid tokens
BLUE, BLUE_LIGHT = "#2a78d6", "#a9c8ef"
INK, INK2, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e1", "#fcfcfb"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": GRID,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False})


def row(m, c):
    a, b = int(t.loc[f"{m} | carrier cases", c]), int(t.loc[f"{m} | carrier controls", c])
    n1, n0 = int(float(t.loc["cases", c])), int(float(t.loc["controls", c]))
    return a, n1, b, n0


fig = plt.figure(figsize=(11, 4.6), facecolor=SURFACE)
gs = fig.add_gridspec(1, 4, width_ratios=[1.35, 1, 1, 1], wspace=0.12, left=0.11, right=0.98, top=0.76, bottom=0.17)
y = np.arange(len(COHORTS))[::-1]

# ---- A: dumbbell, Park pLOF ----
ax = fig.add_subplot(gs[0]); ax.set_facecolor(SURFACE)
for yi, c in zip(y, COHORTS):
    a, n1, b, n0 = row("park_pLOF", c)
    pc, pk = 100 * a / n1, 100 * b / n0
    ax.plot([pk, pc], [yi, yi], color=GRID, lw=2, zorder=1, solid_capstyle="round")
    ax.scatter(pk, yi, s=64, color=BLUE_LIGHT, edgecolor=SURFACE, lw=2, zorder=3)
    ax.scatter(pc, yi, s=64, color=BLUE, edgecolor=SURFACE, lw=2, zorder=3)
    ax.text(max(pc, pk) + 0.12, yi, f"{a}/{n1:,} vs {b}/{n0:,}", va="center", fontsize=7.5, color=INK2)
ax.set_yticks(y, LABELS); ax.set_xlim(0, 4.6); ax.set_ylim(-0.6, 3.5)
ax.set_xlabel("% carrying a Park pLOF")
ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True); ax.tick_params(length=0)
ax.scatter([], [], s=64, color=BLUE, label="tinnitus cases"); ax.scatter([], [], s=64, color=BLUE_LIGHT, label="controls")
ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.62), frameon=False, fontsize=8, handletextpad=0.2, labelcolor=INK2)
ax.set_title("A  Carrier rate, Park pLOF mask", loc="left", fontsize=10, color=INK, fontweight="bold")

# ---- B: forest, one panel per mask ----
for k, (m, name) in enumerate(MASKS):
    ax = fig.add_subplot(gs[k + 1], sharey=None); ax.set_facecolor(SURFACE)
    for yi, c in zip(y, COHORTS):
        a, n1, b, n0 = row(m, c)
        r = odds_ratio([[a, n1 - a], [b, n0 - b]])
        ci = r.confidence_interval(0.95)
        lo, hi = max(ci.low, 0.1), min(ci.high, 200)
        ax.plot([lo, hi], [yi, yi], color=BLUE, lw=2, solid_capstyle="round", zorder=2)
        ax.scatter(r.statistic, yi, s=56, color=BLUE, edgecolor=SURFACE, lw=2, zorder=3)
        if c == COHORTS[0] or c == COHORTS[-1]:
            ax.text(r.statistic, yi - 0.32, f"OR {r.statistic:.1f}", ha="center", va="top", fontsize=7.5, color=INK2)
    ax.axvline(1, color=MUTED, lw=1, ls=(0, (3, 3)), zorder=1)
    ax.set_xscale("log"); ax.set_xlim(0.1, 200); ax.set_ylim(-0.6, 3.5)
    ax.set_xticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
    ax.set_yticks(y, LABELS if False else [""] * len(y)); ax.tick_params(length=0)
    ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_xlabel("odds ratio (95% CI)")
    ax.set_title(("B  " if k == 0 else "") + name, loc="left", fontsize=10 if k == 0 else 9.5, color=INK, fontweight="bold" if k == 0 else "normal")

fig.suptitle("ZNF175 × tinnitus (phecode 389.4): the Park signal is confined to Freeze17",
             x=0.11, ha="left", y=0.97, fontsize=12, color=INK, fontweight="bold")
fig.text(0.11, 0.865, "Carriers of qualifying ZNF175 variants among tinnitus cases and PheWAS controls, genotyped participants per PMBB release.\n"
         "Panel B: odds ratio by mask. BRaVa pLOF alone (LOFTEE HC) is not shown: 0 carrier cases in every cohort.",
         fontsize=8.5, color=INK2, ha="left")
fig.text(0.11, 0.03, "Fisher exact, unadjusted (no ancestry/PCs/age/sex) — orientation only. "
         "v2–v4 include the Freeze17 participants (not independent). CI clipped to 0.1–200.",
         fontsize=7.5, color=MUTED, ha="left")
out = HERE / "results/znf175_carriers_plot.png"
fig.savefig(out, dpi=200, facecolor=SURFACE)
print(out)
