"""Draw operon_aware_benchmark.png from the CSVs written by operon_aware_benchmark.R.
Usage: python operon_aware_benchmark_plot.py [folder with the CSVs] [output png]   (defaults: this script's folder)
Original layout (units vs genome adjacency blocks vs random units).
The two operon-level targets ("RC_ext. operon level", "Regulon operon level") are no longer drawn,
and the genome adjacency blocks are the same-strand blocks: maximal runs of consecutive core K-12 genes in
K12_genome_order.txt, split wherever the strand changes (set "directon" in operon_aware_benchmark_strand_counts.csv,
written by operon_aware_benchmark.R with strand_blocks.R; 886 blocks). Set BASELINE=adjacency to draw the old,
strand-blind blocks (694 blocks) instead."""
import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

TARGETS = ["Operon\n(gene level)", "RC_extended\n(multi-TU, gene level)", "Regulon\n(multi-TU, gene level)"]
SHORT = ["Operon", "RC_ext.\n≥2 operons", "Regulon\n≥2 operons"]
BASELINE = os.environ.get("BASELINE", "directon")   # set name in operon_aware_benchmark_strand_counts.csv
BLOCK_LABEL = {"directon": "Same-strand adjacency blocks", "adjacency": "Genome adjacency blocks"}[BASELINE]
UNITS, RANDOM = "Units (this study)", "Random size-matched units"
COLS = {UNITS: "#D55E00", "blocks": "#4A6FA5", RANDOM: "#B8B8B8"}
HATCH = {UNITS: "", "blocks": "//", RANDOM: ".."}


def draw(data_dir, out_png=None):
    data_dir = Path(data_dir)
    # paper figure rule: 7.2 in wide; axis labels 10 pt, legend and bar numbers 9 pt, tick labels 8 pt
    plt.rcParams.update({"font.size": 10, "axes.labelsize": 10, "axes.titlesize": 10, "xtick.labelsize": 8, "ytick.labelsize": 8,
                         "legend.fontsize": 9, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400,
                         "savefig.bbox": "tight", "axes.titlelocation": "left"})
    res = pd.read_csv(data_dir / "operon_aware_benchmark_long.csv")
    blk = pd.read_csv(data_dir / "operon_aware_benchmark_strand_counts.csv")
    rnd = pd.read_csv(data_dir / "operon_aware_benchmark_random_reps.csv")
    blk = blk[blk.set == BASELINE]
    nterm = res.drop_duplicates("target").set_index("target")["n_terms"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.7))   # same canvas as the previous version
    x = np.arange(len(TARGETS)); w = 0.27
    for ax, thr, letter in zip(axes, [0.8, 0.5], "AB"):
        yu = res[(res.threshold == thr) & (res.set == UNITS)].set_index("target")["count"].reindex(TARGETS).values
        yb = blk[blk.threshold == thr].set_index("target")["count"].reindex(TARGETS).values
        ax.bar(x - w, yu, w, color=COLS[UNITS], hatch=HATCH[UNITS], edgecolor="#333333", linewidth=0.5, label=UNITS)
        for xi, yi in zip(x - w - .03, yu):   # labels moved slightly apart so that neighbouring numbers do not touch
            ax.text(xi, yi, f"{yi}", ha="center", va="bottom", fontsize=9, color="#8A3B00")
        ax.bar(x, yb, w, color=COLS["blocks"], hatch=HATCH["blocks"], edgecolor="#333333", linewidth=0.5, label=BLOCK_LABEL)
        for xi, yi in zip(x + .035, yb):
            ax.text(xi, yi, f"{yi}", ha="center", va="bottom", fontsize=9, color="#2E4A70")
        g = rnd[rnd.threshold == thr].groupby("target")["count"]
        y = g.mean().reindex(TARGETS).values
        lo = g.quantile(.025).reindex(TARGETS).values; hi = g.quantile(.975).reindex(TARGETS).values
        ax.bar(x + w, y, w, color=COLS[RANDOM], hatch=HATCH[RANDOM], edgecolor="#555555", linewidth=0.5,
               label="Random size-matched units (mean, 95% range)")
        ax.errorbar(x + w, y, yerr=[np.clip(y - lo, 0, None), np.clip(hi - y, 0, None)], fmt="none",
                    ecolor="#333333", elinewidth=0.8, capsize=2)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{t}\n(n={nterm[tt]})" for t, tt in zip(SHORT, TARGETS)])
        ax.set_ylabel(f"RegulonDB terms matched\n(best F ≥ {thr})")
        ax.margins(y=0.12)
        ax.text(-0.25, 1.03, letter, transform=ax.transAxes, fontweight="bold", fontsize=11)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.01), columnspacing=1.0, handlelength=1.6)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    if out_png:
        fig.savefig(out_png)
    return fig


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    d = Path(sys.argv[1]) if len(sys.argv) > 1 else here
    draw(d, sys.argv[2] if len(sys.argv) > 2 else d / "operon_aware_benchmark.png")
