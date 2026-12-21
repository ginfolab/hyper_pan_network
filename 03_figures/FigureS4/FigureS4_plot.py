"""Draw Figure S4 from FigureS4_new_data_scheme2.csv (plain matplotlib + scipy).

Usage: python FigureS4_plot.py [FigureS4_new_data_scheme2.csv] [FigureS4.png]
Rows, top to bottom: RegulonDB operons, RC_strict, RC_extended, regulons, then the
units (modules + submodules) and hypergraph groups. The submodules are not drawn as a row of their own
(they are part of the units).
Each ridge: Gaussian KDE (Silverman bandwidth) of log10(size), scaled to the same peak height;
dashed tick = median size; text at right = median and maximum.
Text: axis label 10 pt, row names 9 pt, ticks and notes 8 pt at 7.2 in wide.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde

here = Path(__file__).resolve().parent
src = Path(sys.argv[1]) if len(sys.argv) > 1 else here / "FigureS4_new_data_scheme2.csv"
dst = Path(sys.argv[2]) if len(sys.argv) > 2 else here / "FigureS4.png"
plt.rcParams.update({"font.size": 10, "axes.labelsize": 10, "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400,
                     "savefig.bbox": "tight", "pdf.fonttype": 42})
d = pd.read_csv(src)
order = ["Operon", "RC_strict", "RC_extended", "Regulon", "Unit", "Group2"]
name = {"Submodule": "Submodule (11 modules\n> 20 genes split)", "Unit": "Unit (modules +\nsubmodules)",
        "Group2": "Group\n(hypergraph)"}
col = {"Submodule": "#737373", "Unit": "#969696", "Group2": "#4a6fa5",
       "Operon": "#9467bd", "RC_strict": "#ff7f0e", "RC_extended": "#8b0000", "Regulon": "#2ca02c"}
fig, ax = plt.subplots(figsize=(7.2, 6.6))
grid = np.linspace(0, 3, 600)
for k, t in enumerate(order):
    v = d.loc[d.Type == t, "Size"].to_numpy(float)
    y = gaussian_kde(np.log10(v), bw_method="silverman")(grid)
    y = y / y.max() * 0.9
    base = len(order) - 1 - k
    ax.fill_between(10 ** grid, base, base + y, color=col[t], alpha=0.75, lw=0, zorder=10 - k)
    ax.plot(10 ** grid, base + y, color="black", lw=0.8, zorder=10 - k)
    ax.plot([1, 1000], [base, base], color="#bbbbbb", lw=0.6, zorder=0)
    med = np.median(v)
    ym = np.interp(np.log10(med), grid, y)
    ax.plot([med, med], [base, base + ym], color="black", lw=0.9, ls="--", zorder=11)
    ax.text(990, base + 0.45, f"median {med:g}, max {v.max():g}", ha="right", va="center", fontsize=8,
            color="#444444", zorder=12)
ax.set_xscale("log"); ax.set_xlim(1, 1000)
ax.set_xticks([1, 10, 100, 1000]); ax.set_xticklabels(["1", "10", "100", "1000"])
ax.set_yticks([len(order) - 1 - k + 0.3 for k in range(len(order))])
ax.set_yticklabels([f"{name.get(t, t)}\nn = {int((d.Type == t).sum()):,}" for t in order], fontsize=9)
ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
ax.set_ylim(-0.1, len(order))
ax.set_xlabel("Size (number of genes, log scale)")
fig.tight_layout()
fig.savefig(dst)
