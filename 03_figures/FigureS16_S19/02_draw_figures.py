"""Draws Figures S16-S19. Colours in all four: blue = hyperedges, red = gene pairs. Reads data/, writes PNG files beside this script."""
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
O = Path(__file__).resolve().parent; D = O / "data"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 8, "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": .8, "xtick.major.width": .8, "ytick.major.width": .8, "xtick.major.size": 3, "ytick.major.size": 3, "savefig.dpi": 400})
def letter(ax, s, dx, dy=1.0): ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
# 1 phantom cliques
A1, B1 = pd.read_csv(D / "phantom_panelA_size_bins.csv"), pd.read_csv(D / "phantom_panelB_by_size.csv"); HE, GP = "#1F6FB2", "#D1352B"   # hyperedges, gene pairs
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.1)); fig.subplots_adjust(left=.085, right=.985, top=.93, bottom=.235, wspace=.27)
bins = list(A1[A1.group == "hyper"].bin); x = np.arange(len(bins))
for j, (k, c) in enumerate((("hyper", HE), ("clique", GP))): a.bar(x + (j - .5) * .4, A1[A1.group == k].frac, .4, color=c)
a.set_xticks(x); a.set_xticklabels([str(v).replace("-", "–") for v in bins], rotation=45, ha="right", rotation_mode="anchor"); a.set_ylim(0, .42); a.set_yticks([0, .1, .2, .3, .4]); a.set_ylabel("Fraction within each set"); a.set_xlabel("Gene-set size (genes)")
a.legend(handles=[Patch(color=HE, label="Hyperedges (n = 178,103; max 25 genes)"), Patch(color=GP, label="Maximal cliques of gene pairs\n(n = 2,745; max 45 genes)")], loc="upper right", fontsize=7.5, handlelength=1.4, borderaxespad=.1)
b.axhline(100, color="#6B6B6B", lw=1, ls="--", zorder=1); b.scatter(B1["size"], B1.pct, s=B1.n * .55, color=GP, alpha=.85, ec="white", lw=.6, zorder=3); b.set_ylim(80, 103); b.set_xlim(.5, 47); b.set_xticks(range(5, 50, 5)); b.set_ylabel("Phantom cliques (%)"); b.set_xlabel("Maximal-clique size (genes)")
b.legend(handles=[plt.scatter([], [], s=n * .55, color=GP, alpha=.85, ec="white", lw=.6, label=f"{n} cliques") for n in (25, 100, 400)], loc="lower right", labelspacing=.95, fontsize=7.5, borderpad=.6)
letter(a, "A", -.16); letter(b, "B", -.16); fig.savefig(O / "phantom_cliques.png"); plt.close(fig)
# 2 coverage
C = pd.read_csv(D / "coverage_pairs_vs_hyperedges.csv")   # written by coverage/04_coverage.py
ST = {"pairs": (GP, "o", "-", "Gene pairs, Louvain"), "pairs_weighted": ("#7E3F9D", "*", "-", "Gene pairs weighted by hyperedge support, Louvain"), "bipartite": (HE, "s", "-", "Hyperedge–gene bipartite network, Infomap"), "hypergraph_modularity": ("#E07B00", "^", "--", "Hypergraph modularity")}
fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.5)); fig.subplots_adjust(left=.09, right=.985, top=.965, bottom=.205, wspace=.22, hspace=.26)
for k, (ax, t) in enumerate(zip(axs.flat, ("Operon", "RC_extended", "RC_strict", "Regulon"))):
    top = 0
    for m in ("hypergraph_modularity", "bipartite", "pairs_weighted", "pairs"):
        c, mk, ls, _ = ST[m]; d = C[(C.method == m) & (C.Type == t)].sort_values("U"); lo, hi = d["mean"] - d["std"], d["mean"] + d["std"]
        ax.fill_between(d.U, lo, hi, color=c, alpha=.18, lw=0); ax.plot(d.U, d["mean"], color=c, ls=ls, marker=mk, ms=6 if mk == "*" else 3.8, lw=1.5, mec="white", mew=.35); top = max(top, hi.max())
    ax.set_xscale("log"); ax.set_xticks([5, 7, 10, 15, 20, 30, 40, 50]); ax.set_xticklabels([5, 7, 10, 15, 20, 30, 40, 50]); ax.xaxis.set_minor_locator(NullLocator()); ax.set_xlim(4.6, 54); ax.set_ylim(0, top * 1.06); ax.axvline(15, color="#6B6B6B", lw=.8, ls=(0, (2, 2)), zorder=0)
    ax.text(.975, .95, t, transform=ax.transAxes, ha="right", va="top", fontsize=9); letter(ax, "ABCD"[k], -.19, .985)
    if k % 2 == 0: ax.set_ylabel("Genes covered (F ≥ 0.5)")
    if k > 1: ax.set_xlabel("Universality cutoff U")
fig.legend(handles=[Line2D([], [], color=ST[m][0], ls=ST[m][2], marker=ST[m][1], ms=7 if ST[m][1] == "*" else 4.5, lw=1.5, label=ST[m][3]) for m in ("pairs", "pairs_weighted", "bipartite", "hypergraph_modularity")], loc="lower center", ncol=2, bbox_to_anchor=(.53, .015), columnspacing=2.2)
fig.savefig(O / "coverage_pairs_vs_hyperedges.png"); plt.close(fig)
# 3 submodules vs parent modules: number of RegulonDB terms matched by at least one unit
T = pd.read_csv(D / "submodules_vs_parent_modules.csv"); T = T[T.sub_terms.notna()]; fig, ax = plt.subplots(figsize=(5.4, 3.3)); fig.subplots_adjust(left=.12, right=.985, top=.97, bottom=.245); x = np.arange(len(T)); w = .4; CB, CG = HE, "#9A9A9A"
for j, (p, c) in enumerate((("sub_terms", CB), ("parent_terms", CG))):
    ax.bar(x + (j - .5) * w, T[p], w, color=c)
    for xi, vi in zip(x + (j - .5) * w, T[p]): ax.text(xi, vi + .66, f"{int(vi)}", ha="center", va="bottom", fontsize=8)
ax.scatter(x - w / 2, T.random_terms_mean, marker="_", s=130, color="black", lw=1.7, zorder=3); ax.set_xticks(x); ax.set_xticklabels(T.type, fontsize=8); ax.set_ylim(0, 55); ax.set_yticks(range(0, 56, 10)); ax.set_ylabel("RegulonDB terms matched (F ≥ 0.5)")
fig.legend(handles=[Patch(color=CB, label="Submodules (n = 60)"), Patch(color=CG, label="Parent modules, unsplit (n = 11)"), Line2D([], [], color="black", lw=1.7, label="Random division of the parent modules")], loc="lower center", ncol=2, bbox_to_anchor=(.53, .0), columnspacing=1.6)
fig.savefig(O / "submodules_vs_parent_modules.png"); plt.close(fig)
# 4 groups
G = pd.read_csv(D / "coregulation_of_grouped_pairs.csv", index_col=0); fig, ax = plt.subplots(figsize=(4.4, 3.7)); fig.subplots_adjust(left=.15, right=.985, top=.97, bottom=.2)
rows = (("hyperedges, all 65 groups", HE, "Hyperedge-based groups\n(65 groups, 214 units)"), ("pairs, all 55 groups", GP, "Pair-based groups\n(55 groups, 255 modules)"))
for i, (r, c, l) in enumerate(rows):
    o = G.loc[r]; ax.bar(i, o.prec, .52, color=c); ax.errorbar(i, o.null_mean, yerr=2 * o.null_sd, fmt="_", ms=22, mew=1.8, color=".15", ecolor=".45", capsize=4, zorder=4, label="Random expectation ± 2 SD" if i == 0 else None)
    ax.text(i, max(o.prec, o.null_mean + 2 * o.null_sd) + .008, f"{o.prec:.3f}\n{o.fold:.1f}× random, p = {o.p:.3f}", ha="center", va="bottom", fontsize=8)
ax.set_xticks([0, 1]); ax.set_xticklabels([l + f"\n{int(G.loc[r].co):,}/{int(G.loc[r].pairs):,} joined pairs" for r, _, l in rows]); ax.set_xlim(-.6, 1.6); ax.set_ylim(0, .36); ax.set_ylabel("Co-regulated fraction of joined pairs"); ax.legend(loc="upper right")
fig.savefig(O / "groups_pairs_vs_hyperedges.png"); plt.close(fig)
