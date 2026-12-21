"""Draw Figure 2 from Figure2_new_data.csv (plain matplotlib).

Usage: python Figure2_plot.py [Figure2_new_data.csv] [Figure2.png] [Figure2_first_peaks.csv]

x axes match the earlier Figure 2 exactly (same data span, ggplot2's 5 % padding and breaks):
  A  U 1-100, breaks 0/25/50/75/100      B  U 1-98, breaks 0/25/50/75/100
  C  nodes 2-11,225, breaks 0/3000/6000/9000      D  U 5-70, breaks 20/40/60
Networks with fewer than 30 nodes are left out of panels A-C (Q and C are not meaningful there).
Lines only; the one marker is the star at each curve's first peak (green dotted line: U = 15).
Star = first peak of each curve: the first local maximum met when U increases
(in C, read from right to left), ignoring wiggles whose prominence is < 2.5 % of that curve's range.
Text: titles and axis labels 10 pt, legend 9 pt, ticks 8 pt (smallest 8 pt at 7.2 in wide).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.signal import find_peaks

here = Path(__file__).resolve().parent
data = Path(sys.argv[1]) if len(sys.argv) > 1 else here / "Figure2_new_data.csv"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else here / "Figure2.png"
peaks_out = Path(sys.argv[3]) if len(sys.argv) > 3 else here / "Figure2_first_peaks.csv"

PROM = 0.025     # minimum prominence, as a fraction of the curve's range
MIN_NODES = 30


def first_peak(y):
    """Index of the first peak of y (ordered by increasing U), or None."""
    y = np.asarray(y, float)
    ok = np.isfinite(y)
    if ok.sum() < 3:
        return None
    yy = y[ok]
    rng = np.nanmax(yy) - np.nanmin(yy)
    pk, _ = find_peaks(yy, prominence=PROM * rng if rng > 0 else None)
    if not len(pk):
        return None
    return np.flatnonzero(ok)[pk[0]]


def draw(ax, x, y, U, col, mk, ls, peak=None):
    """Line through every U; a star at the first peak; no other point markers."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ax.plot(x, y, color=col, ls=ls, lw=1.3)
    if peak is not None:
        ax.plot(x[peak], y[peak], ls="none", marker="*", color=col, ms=12, mec="black", mew=0.8, zorder=6)


plt.rcParams.update({"font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "legend.fontsize": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titlelocation": "left", "savefig.dpi": 400,
                     "savefig.bbox": "tight", "pdf.fonttype": 42})
d = pd.read_csv(data)
d.loc[d.n_nodes < MIN_NODES, ["modularity", "clustering"]] = float("nan")
M = [("Hyperedge_net", "Hyperedge-based (this study)", "#ff7f0e", "o", "-"),
     ("single_net_CorCut001", "Top 1% PCC", "#1d9bf7", "s", "-"),
     ("single_net_CorCut005", "Top 5% PCC", "#0b1f7a", "^", "-"),
     ("WGCNA", "WGCNA*", "#2a9d6f", "D", "--"),
     ("ICA", "ICA*", "#8c564b", "X", "--")]
fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.4))
(ax_a, ax_b), (ax_c, ax_d) = axs
peaks = []
for key, lab, col, mk, ls in M:
    s = d[d.method == key].sort_values("U").reset_index(drop=True)
    sa = s.dropna(subset=["modularity"]).reset_index(drop=True)
    pa = first_peak(sa.modularity)
    draw(ax_a, sa.U, sa.modularity, sa.U, col, mk, ls, pa)
    sb = s.dropna(subset=["clustering"]).reset_index(drop=True)
    pb = first_peak(sb.clustering)
    draw(ax_b, sb.U, sb.clustering, sb.U, col, mk, ls, pb)
    # C: read from right to left = from many nodes to few; nodes fall as U rises, so order by -nodes
    sc = sa.sort_values("n_nodes", ascending=False).reset_index(drop=True)
    pc = first_peak(sc.modularity)
    draw(ax_c, sc.n_nodes, sc.modularity, sc.U, col, mk, ls, pc)
    sd = s[(s.U >= 5) & (s.U <= 70)].dropna(subset=["operon_pairs_D"]).reset_index(drop=True)
    pd_ = first_peak(sd.operon_pairs_D)
    draw(ax_d, sd.U, sd.operon_pairs_D, sd.U, col, mk, ls, pd_)
    for panel, t, p, ycol in (("A", sa, pa, "modularity"), ("B", sb, pb, "clustering"),
                              ("C", sc, pc, "modularity"), ("D", sd, pd_, "operon_pairs_D")):
        peaks.append({"panel": panel, "method": key,
                      "U": None if p is None else int(t.U[p]),
                      "n_nodes": None if p is None else int(t.n_nodes[p]),
                      "value": None if p is None else float(t[ycol][p])})
pd.DataFrame(peaks).to_csv(peaks_out, index=False)

h15 = d[(d.method == "Hyperedge_net") & (d.U == 15)].iloc[0]
for ax in (ax_a, ax_b, ax_d):
    ax.axvline(15, color="darkgreen", ls=":", lw=1.0, zorder=0)
ax_c.axvline(h15.n_nodes, color="darkgreen", ls=":", lw=1.0, zorder=0)
ax_c.text(h15.n_nodes + 150, 1.0, f"U = 15 ({int(h15.n_nodes):,} nodes)", transform=ax_c.get_xaxis_transform(),
          fontsize=9, color="darkgreen", va="top")
ax_a.set(xlabel="Universality cutoff (U)", ylabel="Modularity (Q)", title="Modularity")
ax_b.set(xlabel="Universality cutoff (U)", ylabel="Clustering coefficient", title="Clustering coefficient")
ax_c.set(xlabel="Number of nodes", ylabel="Modularity (Q)", title="Modularity vs. network size")
ax_d.set(xlabel="Universality cutoff (U)", ylabel="Mapped operons (F ≥ 0.5)", title="Operons mapped by modules")
for ax in axs.flat:
    ax.margins(y=0.04)


def gg_lim(lo, hi):          # ggplot2 continuous default: 5 % of the data range on each side
    pad = 0.05 * (hi - lo)
    return lo - pad, hi + pad


# x axes of the earlier Figure 2 (data spans from Final_statistics.RDS / Operon_Detail_Scores_U5_70.RDS)
ax_a.set_xlim(*gg_lim(1, 100)); ax_a.set_xticks([0, 25, 50, 75, 100])
ax_b.set_xlim(*gg_lim(1, 98));  ax_b.set_xticks([0, 25, 50, 75, 100])
ax_c.set_xlim(*gg_lim(2, 11225)); ax_c.set_xticks([0, 3000, 6000, 9000])
ax_d.set_xlim(*gg_lim(5, 70));  ax_d.set_xticks([20, 40, 60])
ax_c.set_ylim(top=ax_c.get_ylim()[1] + 0.10)
for ax, l in zip(axs.flat, "ABCD"):
    ax.text(-0.18, 1.02, l, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom")
handles = [Line2D([], [], color=c, ls=ls, lw=1.3, label=l) for _, l, c, m, ls in M]
handles.append(Line2D([], [], color="darkgreen", ls=":", lw=1.0, label="U = 15"))
handles.append(Line2D([], [], ls="none", marker="*", ms=10, mfc="white", mec="black", mew=0.8, label="First peak"))
fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.01),
           handlelength=2.4, columnspacing=1.4)
fig.tight_layout(rect=(0, 0.085, 1, 1), h_pad=1.4, w_pad=1.6)
fig.savefig(out)
