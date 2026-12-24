"""Figure S12: how often each dataset stays in its Figure 6 clade when units (bars) or datasets (dots) are resampled.
Usage: python FigureS12.py <FigureS12_datasets.csv> <FigureS12_subclades.csv> <out.png>
Rows are in the row order of Figure 6. Strips: subclade (outer) and clade (inner). 'together' = mean share of bootstraps
in which two datasets of a subclade fall in the same clade."""
import sys, itertools
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
d = pd.read_csv(sys.argv[1]); s = pd.read_csv(sys.argv[2])
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400, "savefig.bbox": "tight", "legend.frameon": False})
cl, br = d.Clade.values, d.Branch.values; order = list(dict.fromkeys(br)); assert len(order) == len(s)
lab, tog, num = (dict(zip(order, s[c])) for c in ("subclade", "together_bootstrap", "n")); assert all((br == b).sum() == num[b] for b in order)
pal = dict(zip(order, ["#B2182B", "#F4A582", "#1B7837", "#7FBC41", "#B8E186", "#35978F", "#9E9E9E", "#2166AC", "#92C5DE", "#5E3C99", "#E08214"]))
ccol = {"Clade_1": "#2166AC", "Clade_2": "#4D9221", "Clade_3": "#B2182B"}
runs, i = [], 0
for k, g in itertools.groupby(br): n = len(list(g)); runs.append((k, i, n)); i += n
big = {}
for k, st, n in runs:
    if k not in big or n > big[k][1]: big[k] = (st, n)
y = np.arange(len(d)); yb = [0] + [j for j in range(1, len(cl)) if cl[j] != cl[j - 1]] + [len(cl)]
fig, ax = plt.subplots(figsize=(6.62, 6.6)); fig.subplots_adjust(left=0.49, right=0.98, top=0.92, bottom=0.12)
ax.barh(y, d.stability_bootstrap_units, color=[ccol[c] for c in cl], height=0.9, alpha=0.85)
ax.scatter(d.stability_subsample_datasets, y, s=7, c="black", zorder=3); ax.axvline(0.9, color="#888888", ls="--", lw=0.6)
ax.set_ylim(len(y) - 0.5, -0.5); ax.set_xlim(0, 1.02); ax.set_yticks([])
for b in yb[1:-1]: ax.axhline(b - 0.5, color="black", lw=0.8)
for k, st, n in runs[1:]:
    if cl[st] == cl[st - 1]: ax.axhline(st - 0.5, color="#999999", lw=0.4, ls=":")
tr = ax.get_yaxis_transform()
for j in y:
    ax.add_patch(Rectangle((-0.045, j - 0.5), 0.03, 1, color=ccol[cl[j]], transform=tr, clip_on=False, lw=0))
    ax.add_patch(Rectangle((-0.09, j - 0.5), 0.03, 1, color=pal[br[j]], transform=tr, clip_on=False, lw=0))
for b, (st, n) in big.items():
    ax.text(-0.11, st + (n - 1) / 2, f"{lab[b]} ({num[b]})  together {tog[b]:.2f}", transform=tr, ha="right", va="center", fontsize=7, color="#333333")
for a, b in zip(yb[:-1], yb[1:]):
    c = cl[a]; ax.text(0.02, (a + b - 1) / 2, f"{c.replace('_', ' ')}  mean {d.stability_bootstrap_units[a:b].mean():.2f}", transform=tr, ha="left", va="center",
                       fontsize=8, color="white", fontweight="bold", bbox=dict(fc=ccol[c], ec="white", lw=0.5, pad=1.5), zorder=5)
ax.set_xlabel("Share of resamples in which the dataset\nstays in its Figure 6 clade")
ax.legend(handles=[Patch(color="#777777", label="bars: 1,000 bootstraps of units"), Line2D([], [], ls="", marker="o", ms=3, color="black", label="dots: 1,000 subsets of 80 % datasets"),
                   Line2D([0], [0], color="#888888", ls="--", lw=0.6, label="0.9")], loc="upper left", bbox_to_anchor=(-1.0, -0.1), ncol=3, fontsize=7)
fig.savefig(sys.argv[3])
