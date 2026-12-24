"""Draw Figure S3 from FigureS3_new_data.csv and Figure2_first_peaks.csv (plain matplotlib).

Usage: python FigureS3_plot.py [FigureS3_new_data.csv] [Figure2_first_peaks.csv] [out_dir]
Writes FigureS3.png (five networks; draw can also make a single-network version).
A, B (hyperedge-based network only): precision and recall of the module-operon pairs counted in Fig 2D (one-to-one, F >= 0.5, at least two shared genes), mean over pairs and
t-based 95% CI of the mean (upper bound clipped at 1), U = 5-70; U values with < 5 mapped pairs are left out.
C (all five networks): recall against precision, one point per U, no connecting lines; the star marks the U of each network's
first peak in Fig 2D (Figure2_first_peaks.csv, panel D); a black-edged dot marks U = 15 of the
hyperedge-based network.
Text: axis labels 10 pt, legend 9 pt, ticks and point labels 8 pt (7.2 in wide).
"""
import sys
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

here = Path(__file__).resolve().parent
data = Path(sys.argv[1]) if len(sys.argv) > 1 else here / "FigureS3_new_data.csv"
peaks = Path(sys.argv[2]) if len(sys.argv) > 2 else here / "Figure2_first_peaks.csv"
out = Path(sys.argv[3]) if len(sys.argv) > 3 else here
plt.rcParams.update({"font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "legend.fontsize": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titlelocation": "left", "savefig.dpi": 400,
                     "savefig.bbox": "tight", "pdf.fonttype": 42})
d = pd.read_csv(data)
d = d[d.n_pairs >= 5]
pkD = pd.read_csv(peaks).query("panel == 'D'").set_index("method").U
top = d.loc[d.groupby("method").n_pairs.idxmax()].set_index("method").U      # a network without a peak: its highest value
pkD = {m: int(top[m] if pd.isna(u) else u) for m, u in pkD.items()}
ORDER = ["Hyperedge_net", "single_net_CorCut001", "single_net_CorCut005", "WGCNA", "ICA"]
LAB = {"Hyperedge_net": "Hyperedge-based (this study)", "single_net_CorCut001": "Top 1% PCC",
       "single_net_CorCut005": "Top 5% PCC", "WGCNA": "WGCNA*", "ICA": "ICA*"}
STY = {"Hyperedge_net": ("#ff7f0e", "o", "-"), "single_net_CorCut001": ("#1d9bf7", "s", "-"),
       "single_net_CorCut005": ("#0b1f7a", "^", "-"), "WGCNA": ("#2a9d6f", "D", "--"), "ICA": ("#8c564b", "X", "--")}
TCOL = {"Hyperedge_net": "#a84f00", "single_net_CorCut001": "#0a62a3", "single_net_CorCut005": "#0b1f7a",
        "WGCNA": "#1b6b4b", "ICA": "#7a463c"}
# label offsets (points) for the star labels in C
OFF = {"Hyperedge_net": (-32, 26), "single_net_CorCut001": (-6, 33), "single_net_CorCut005": (14, 22),
       "WGCNA": (-26, -26), "ICA": (-6, -22)}


def draw(methods, legend, ab_methods=("Hyperedge_net",)):
    """C shows every network in `methods`; A and B only those in `ab_methods`."""
    fig, (axA, axB, axC) = plt.subplots(1, 3, figsize=(7.2, 3.9 if legend else 4.0), gridspec_kw=dict(width_ratios=[1, 1, 1.25]))
    for m in methods:
        t = d[d.method == m].sort_values("U")
        c, mk, ls = STY[m]
        for ax, mu, lo, hi in ((axA, "P_mean", "P_lo", "P_hi"), (axB, "R_mean", "R_lo", "R_hi")):
            if m not in ab_methods:
                continue
            ax.fill_between(t.U, t[lo], t[hi].clip(upper=1.0), color=c, alpha=0.18 if len(ab_methods) == 1 else 0.12, lw=0)
            ax.plot(t.U, t[mu], color=c, ls=ls, lw=1.2)
        axC.plot(t.P_mean, t.R_mean, ls="none", marker=mk, color=c, ms=2.6, markeredgewidth=0, alpha=0.8, zorder=2)
        r = t[t.U == pkD[m]].iloc[0]
        axC.plot(r.P_mean, r.R_mean, ls="none", marker="*", color=c, ms=6, mec="black", mew=0.5, zorder=6)
        if m == "Hyperedge_net":                    # U = 15 of this study, a black-edged dot
            r15 = t[t.U == 15].iloc[0]
            axC.plot(r15.P_mean, r15.R_mean, ls="none", marker="o", color=c, ms=4.5, mec="black", mew=0.6, zorder=6)
            axC.annotate("U = 15", (r15.P_mean, r15.R_mean), xytext=(-14, -44), textcoords="offset points", fontsize=8,
                         color=TCOL[m], ha="center", va="center", zorder=7,
                         arrowprops=dict(arrowstyle="-", color=TCOL[m], lw=0.6, shrinkA=1, shrinkB=3),
                         bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85))
        dx, dy = OFF[m]
        axC.annotate(f"U = {pkD[m]}", (r.P_mean, r.R_mean), xytext=(dx, dy), textcoords="offset points",
                     fontsize=8, color=TCOL[m], ha="center", va="center", zorder=7,
                     arrowprops=dict(arrowstyle="-", color=TCOL[m], lw=0.6, shrinkA=1, shrinkB=3),
                     bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85))
    for ax in (axA, axB):
        ax.axvline(15, color="darkgreen", ls=":", lw=1.0, zorder=0)
        ax.set_xlabel("Universality cutoff (U)")
        ax.set_xlim(3, 72)
    axA.set_ylabel("Precision of mapped modules")
    axB.set_ylabel("Recall of mapped operons")
    axA.set_ylim(0.4, 1.03); axB.set_ylim(0.2, 1.03)
    axC.set(xlabel="Precision", ylabel="Recall")
    if len(methods) > 1:
        axC.set_xlim(0.52, 1.03); axC.set_ylim(0.45, 1.0)
    else:
        axC.set_xlim(0.7, 1.03); axC.set_ylim(0.2, 1.03)
    for ax, l in zip((axA, axB, axC), "ABC"):
        ax.text(-0.3, 1.04, l, transform=ax.transAxes, fontsize=11, fontweight="bold")
    if legend:
        h = [Line2D([], [], color=STY[m][0], ls=STY[m][2], marker=STY[m][1], ms=4, markeredgewidth=0, lw=1.3,
                    label=LAB[m]) for m in methods]
        h.append(Line2D([], [], color="darkgreen", ls=":", lw=1.0, label="U = 15 (A, B)"))
        h.append(Line2D([], [], ls="none", marker="*", ms=6, mfc="white", mec="black", mew=0.5, label="Peak of Fig 2D (C)"))
        fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.01),
                   handlelength=2.2, columnspacing=1.2)
        fig.tight_layout(rect=(0, 0.15, 1, 1), w_pad=1.2)
    else:
        fig.tight_layout(w_pad=1.2)
    return fig


if __name__ == "__main__":
    fig = draw(ORDER, True)
    fig.savefig(out / "FigureS3.png")
    plt.close(fig)
