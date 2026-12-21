"""Draw complex_benchmark.png from the CSVs written by complex_benchmark.R.
Usage: python complex_benchmark_plot.py [folder with the CSVs] [output png]   (defaults: this script's folder)
Original layout (units vs genome adjacency blocks vs random units).
The operon-level target ("≥2 operons, operon level") is no longer drawn, and the genome adjacency
blocks are the same-strand blocks: maximal runs of consecutive core K-12 genes in K12_genome_order.txt, split wherever
the strand changes (set "directon" in complex_benchmark_strand_counts.csv, written by complex_benchmark.R with
strand_blocks.R; 886 blocks). Set BASELINE=adjacency to draw the old, strand-blind blocks (694 blocks) instead."""
import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

TARGETS = ["All complexes", "Multi-TU complexes"]
LABS = ["All\n(219)", "≥2 operons\n(97)"]
BASELINE = os.environ.get("BASELINE", "directon")   # set name in complex_benchmark_strand_counts.csv
BLOCK_LABEL = {"directon": "Same-strand adjacency blocks", "adjacency": "Genome adjacency blocks"}[BASELINE]
COLS = {"Units (this study)": "#1B6B73", "blocks": "#9AA5A8", "Random": "#D8DDDF"}


def draw(data_dir, out_png=None):
    data_dir = Path(data_dir)
    plt.rcParams.update({"font.size": 11, "axes.labelsize": 11, "axes.titlesize": 11, "xtick.labelsize": 9, "ytick.labelsize": 9,
                         "legend.fontsize": 10, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400,
                         "savefig.bbox": "tight", "axes.titlelocation": "left", "axes.titleweight": "normal"})
    res = pd.read_csv(data_dir / "complex_benchmark_long.csv"); rnd = pd.read_csv(data_dir / "complex_benchmark_random_reps.csv")
    blk = pd.read_csv(data_dir / "complex_benchmark_strand_counts.csv"); blk = blk[blk.set == BASELINE]
    res = pd.concat([res[res.set == "Units (this study)"], blk.assign(set="blocks")])
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3))
    for ax, thr, letter in zip(axes, [0.8, 0.5], "ab"):
        x = np.arange(len(TARGETS)); w = 0.27
        for k, s in enumerate(["Units (this study)", "blocks"]):
            v = [res.query("threshold==@thr and target==@t and set==@s")["count"].item() for t in TARGETS]
            ax.bar(x + (k - 1) * w, v, w, color=COLS[s], label=BLOCK_LABEL if s == "blocks" else "Units", edgecolor="none")
            for xi, vi in zip(x + (k - 1) * w, v):
                ax.text(xi, vi + 2, str(vi), ha="center", va="bottom", fontsize=9)
        r = rnd.query("threshold==@thr").groupby("target")["count"]
        m = [r.mean()[t] for t in TARGETS]; lo = [r.quantile(.025)[t] for t in TARGETS]; hi = [r.quantile(.975)[t] for t in TARGETS]
        ax.bar(x + w, m, w, color=COLS["Random"], edgecolor="#6B6B6B", linewidth=0.6, hatch="//", label="Random size-matched")
        ax.errorbar(x + w, m, yerr=[np.clip(np.subtract(m, lo), 0, None), np.clip(np.subtract(hi, m), 0, None)], fmt="none",
                    ecolor="#444", lw=0.8, capsize=2)
        ax.set_xticks(x); ax.set_xticklabels(LABS, fontsize=9); ax.set_ylim(0, 200 if thr == 0.5 else 130)   # 130: room for the legend above the bar labels
        ax.set_title(f"Best F ≥ {thr}", loc="left")
        ax.text(-0.2, 1.03, letter, transform=ax.transAxes, fontweight="bold", fontsize=12)
    axes[0].set_ylabel("Complexes matched")
    axes[0].legend(frameon=False, loc="upper right", bbox_to_anchor=(1.06, 1.03), fontsize=9)
    fig.tight_layout()
    if out_png:
        fig.savefig(out_png)
    return fig


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    d = Path(sys.argv[1]) if len(sys.argv) > 1 else here
    draw(d, sys.argv[2] if len(sys.argv) > 2 else d / "complex_benchmark.png")
