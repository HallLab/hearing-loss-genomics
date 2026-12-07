"""Figure: TCOF1 carriers among hearing-loss (phecode 389) cases and controls, with the burden test's OR and p.
Copy of ../znf175_burden/scripts/04_plot_counts_stats.py.

Same layout as 06_plot_counts.py, but every number comes from the model
population (EUR + AFR, unrelated, covariates present), so bars, OR and p describe the same people.

Rows    : PMBB release; within each, one bar for cases and one for controls
Columns : Hui pLOF+missense | BRaVa pLOF+pDM | BRaVa + AlphaMissense pLOF+pDM
Right   : OR (95% CI) and p of the primary model (Firth EUR+AFR, penalised LR) for the mask drawn;
          for the BRaVa columns also the scheme's ACAT p (pLOF, pDM, pLOF+pDM combined)

Input : results/tcof1_burden_by_mask.tsv, results/tcof1_burden_side_by_side.tsv (08_firth.R)
Output: results/tcof1_burden_counts_stats.png
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parents[1]
res = pd.read_csv(HERE / "results/tcof1_burden_by_mask.tsv", sep="\t")
res = res[res.model == "Firth EUR+AFR (primary)"].set_index(["release", "mask"])
side = pd.read_csv(HERE / "results/tcof1_burden_side_by_side.tsv", sep="\t").set_index("release")

RELS = ["F17", "v2.0", "v3.0", "v4.0"]
LABELS = ["Freeze17", "v2.0\n(Hui's release)", "v3.0", "v4.0"]
MASKS = [("hui_pLOF_missense", "Hui 2023 (pLOF + missense)", None),
         ("brava_pLOF_pDM", "BRaVa (pLOF + pDM)", "BRaVa_ACAT"),
         ("brava_am_pLOF_pDM", "BRaVa + AlphaMissense", "BRaVa_AM_ACAT")]
# reference palette (light): categorical slots 1-2; text / grid tokens
CASE, CTRL = "#2a78d6", "#eb6834"
INK, INK2, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e1", "#fcfcfb"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": GRID,
                     "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False})


def fmt_p(p):
    if p >= 0.1:
        return f"{p:.2f}"
    return f"{p:.2g}" if p >= 0.001 else f"{p:.1e}".replace("e-0", "e-")


def fmt_or(x):
    return f"{x:.0f}" if x >= 10 else f"{x:.1f}"


fig, axes = plt.subplots(1, 3, figsize=(16, 6.2), facecolor=SURFACE, sharey=True,
                         gridspec_kw={"wspace": 0.06, "left": 0.075, "right": 0.99, "top": 0.8, "bottom": 0.12})
H = 0.36
y = np.arange(len(RELS))[::-1] * 1.25

for ax, (m, name, acat) in zip(axes, MASKS):
    ax.set_facecolor(SURFACE)
    xmax = max(int(res.loc[(r, m), "carrier_controls"]) for r in RELS)
    for yi, r in zip(y, RELS):
        row = res.loc[(r, m)]
        n_case, n_ctrl = int(row.cases), int(row.n - row.cases)
        a, b = int(row.carrier_cases), int(row.carrier_controls)
        for val, n, yy, col in [(a, n_case, yi + H / 2 + 0.02, CASE), (b, n_ctrl, yi - H / 2 - 0.02, CTRL)]:
            ax.barh(yy, max(val, xmax * 0.004), height=H, color=col, lw=0)
            ax.text(val + xmax * 0.02, yy, f"{val} of {n:,} ({100 * val / n:.2f}%)", va="center", fontsize=8,
                    color=INK if col == CASE else INK2, fontweight="bold" if col == CASE else "normal")
        strong = row.p < 0.05
        stat = f"OR {fmt_or(row.OR)} ({fmt_or(row.OR_lo)}–{fmt_or(row.OR_hi)})\np = {fmt_p(row.p)}"
        if acat:
            stat += f"   ACAT p = {fmt_p(side.loc[r, acat])}"
        ax.text(xmax * 2.75, yi, stat, ha="right", va="center", fontsize=8.3, linespacing=1.5,
                color=INK if strong else MUTED, fontweight="bold" if strong else "normal")
    ax.set_xlim(0, xmax * 2.8)
    ax.set_yticks(y, LABELS)
    ax.tick_params(length=0)
    ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.set_xticks([t for t in ax.get_xticks() if t <= xmax * 1.05])
    ax.set_xlabel("number of carriers", color=INK2, loc="left")
    ax.set_title(name, loc="left", fontsize=10.5, color=INK, fontweight="bold")
    ax.spines["left"].set_color(GRID)

fig.legend(handles=[Patch(color=CASE, label="hearing-loss cases"), Patch(color=CTRL, label="controls")],
           loc="upper right", bbox_to_anchor=(0.99, 0.955), ncol=2, frameon=False, fontsize=9, labelcolor=INK2)
fig.suptitle("TCOF1 carriers and burden test among hearing-loss cases and controls, by PMBB release",
             x=0.075, ha="left", y=0.965, fontsize=13, color=INK, fontweight="bold")
fig.text(0.075, 0.875, "Bars = people with ≥1 qualifying TCOF1 allele (label: carriers of group size). Right: odds ratio "
         "(95% CI) and p of the burden test for the mask drawn; bold = p < 0.05.\nNo test reaches p < 0.05; the Hui mask comes closest in v2.0 (p = 0.053), Hui's release, and is null by v3. Freeze17 OR > 1 with 0 carrier cases is Firth's correction.",
         fontsize=8.8, color=INK2, ha="left", va="center")
fig.text(0.075, 0.008, "Hearing loss = phecode 389 (map 1.2, rolled up incl. tinnitus), ≥2 dates. EUR + AFR, unrelated, covariates present. Firth logistic "
         "(age, age², sex, PC1–10; ancestry-specific covariates), penalised-LR p.\nACAT = Cauchy of BRaVa pLOF, pDM, "
         "pLOF+pDM. v2–v4 include the Freeze17 participants.", fontsize=7.5, color=MUTED, ha="left")
out = HERE / "results/tcof1_burden_counts_stats.png"
fig.savefig(out, dpi=200, facecolor=SURFACE)
print(out)
