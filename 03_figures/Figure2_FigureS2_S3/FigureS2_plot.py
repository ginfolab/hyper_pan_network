"""Figure S2: A density vs U, B scale-free R2 vs U, C modularity vs edge density across U.
Usage: python FigureS2_plot.py <FigureS2_new_data.csv> <Figure2_new_data.csv> <out.png>
A, B: networks with >= 10 nodes (FigureS2_new_data.csv, U >= 5). C: networks with >= 30 nodes (Figure2_new_data.csv, U >= 1).
C labels: Hyperedge-based is labelled at U = 15 only; every other method is labelled only at
its lowest edge density. 7.2 in wide; titles/labels 10 pt, legend 9 pt, ticks 8 pt."""
import sys, numpy as np, pandas as pd, matplotlib.pyplot as plt, matplotlib.colors as mc
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullLocator
s2f, f2f, dst = sys.argv[1:4]
plt.rcParams.update({"font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "legend.fontsize": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "savefig.dpi": 400, "savefig.bbox": "tight"})
order = ["Hyperedge_net", "single_net_CorCut001", "single_net_CorCut005", "WGCNA", "ICA"]
lab = {"Hyperedge_net": "Hyperedge-based (this study)", "single_net_CorCut001": "Top 1% PCC",
       "single_net_CorCut005": "Top 5% PCC", "WGCNA": "WGCNA*", "ICA": "ICA*"}
sty = {"Hyperedge_net": ("#ff7f0e", "o", "-"), "single_net_CorCut001": ("#1d9bf7", "s", "-"),
       "single_net_CorCut005": ("#0b1f7a", "^", "-"), "WGCNA": ("#2a9d6f", "D", "--"), "ICA": ("#8c564b", "X", "--")}
def dark(c, f=0.7): r = np.array(mc.to_rgb(c)); return tuple(r * f)
def draw_u(ax, x, y, U, col, mk, ls):            # A, B: one small marker per U
    ax.plot(x, y, color=col, ls=ls, lw=1.2, marker=mk, ms=2.6, mew=0)
s2 = pd.read_csv(s2f); s2 = s2[s2.n_nodes >= 10]
f2 = pd.read_csv(f2f); f2 = f2[f2.n_nodes >= 30]
fig = plt.figure(figsize=(7.2, 6.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.1])
axA, axB, axC = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
for m in order:
    s = s2[s2.method == m].sort_values("U"); c, mk, ls = sty[m]
    draw_u(axA, s.U, s.density, s.U, c, mk, ls)
    sb = s.dropna(subset=["ScaleFree_R2"]); draw_u(axB, sb.U, sb.ScaleFree_R2, sb.U, c, mk, ls)
axA.set_yscale("log"); axA.set_ylabel("Density"); axA.set_title("Network density")
axB.set_ylabel("Scale-free fit (R²)"); axB.set_title("Scale-free topology"); axB.set_yscale("log")
axB.yaxis.set_major_locator(FixedLocator([0.03, 0.1, 0.3, 1.0])); axB.yaxis.set_minor_locator(NullLocator())
axB.set_yticklabels(["0.03", "0.10", "0.30", "1.00"]); axB.set_ylim(0.02, 1.25)
for ax in (axA, axB):
    ax.set_xlabel("Universality cutoff (U)"); ax.axvline(15, color="darkgreen", ls=":", lw=1.0, zorder=0)
    ax.set_xlim(0, 106); ax.set_xticks([0, 20, 40, 60, 80, 100])
# C: one point per U; labelled points enlarged with a black edge
lab_pts = []
for m in order:
    s = f2[f2.method == m].sort_values("U"); c, mk, ls = sty[m]
    axC.plot(s.modularity, s.density, color=c, ls=ls, lw=1.0, alpha=0.65, zorder=2)
    axC.plot(s.modularity, s.density, ls="none", marker=mk, color=c, ms=2.6, mew=0, zorder=3)
    if m == "Hyperedge_net": keys = [15]
    else: keys = [int(s.loc[s.density.idxmin(), "U"])]
    for u in keys:
        r = s[s.U == u].iloc[0]; axC.plot(r.modularity, r.density, ls="none", marker=mk, color=c, ms=6.5, mec="black", mew=0.8, zorder=5)
        lab_pts.append((m, u, r.modularity, r.density))
off = {("Hyperedge_net", 1): (-14, 7), ("Hyperedge_net", 15): (6, -3), ("Hyperedge_net", 72): (-38, 7),
       ("single_net_CorCut001", "min"): (-16, -13), ("single_net_CorCut005", "min"): (-44, -3),
       ("WGCNA", "min"): (6, -11), ("ICA", "min"): (-8, -13)}
for m, u, x, y in lab_pts:
    k = (m, u) if m == "Hyperedge_net" else (m, "min")
    dx, dy = off.get(k, (6, 4))
    t = f"U = {u}"
    axC.annotate(t, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=8, color=dark(sty[m][0]), zorder=6)
axC.set_yscale("log"); axC.margins(x=0.04, y=0.08); axC.set_xlabel("Modularity (Q)"); axC.set_ylabel("Edge density")
axC.set_title("Modularity vs. edge density across U")
for ax, l in zip((axA, axB, axC), "ABC"):
    ax.text(-0.11 if ax is not axC else -0.05, 1.04, l, transform=ax.transAxes, fontsize=11, fontweight="bold")
h = [Line2D([], [], color=sty[m][0], marker=sty[m][1], ls=sty[m][2], lw=1.2, ms=5, mew=0, label=lab[m]) for m in order]
h.append(Line2D([], [], color="darkgreen", ls=":", lw=1.0, label="U = 15 (A, B)"))
axC.legend(handles=h, loc="upper right", ncol=2, frameon=False, handlelength=2.4, columnspacing=1.4)
fig.tight_layout(h_pad=1.6, w_pad=1.6); fig.savefig(dst)
