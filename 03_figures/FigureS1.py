"""Figure S1: samples, genes, edges and AP clusters of the 106 dataset networks (histograms, 15 bins).
PCC_statistics.RDS lists every significant gene pair in both directions, so edge_number is halved here.
Usage: python FigureS1.py <PCC_statistics.RDS> <output folder>"""
import sys, os, pyreadr, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 8, "pdf.fonttype": 42})
d = list(pyreadr.read_r(sys.argv[1]).values())[0]; d["edges_m"] = d.edge_number / 2 / 1e6
d[["data_name", "sample_count", "gene_number", "edges_m", "AP_cluster_count"]].rename(columns={"edges_m": "edges_million"}).to_csv(os.path.join(sys.argv[2], "FigureS1_data.csv"), index=False)
fig, ax = plt.subplots(2, 2, figsize=(7.2, 4.8))
for a, (c, t, x) in zip(ax.flat, [("sample_count", "A", "Samples per dataset"), ("gene_number", "B", "Genes per network"), ("edges_m", "C", "Edges per network (million)"), ("AP_cluster_count", "D", "AP clusters per dataset")]):
    a.hist(d[c], bins=15, color="#4C9F70", edgecolor="white", linewidth=.6); a.text(-.17, 1.02, t, transform=a.transAxes, fontsize=11, fontweight="bold", va="bottom"); a.set_xlabel(x, fontsize=9); a.set_ylabel("Number of datasets", fontsize=9); a.tick_params(labelsize=8)
    m = d[c].median(); a.text(.97, .93, f"median {m:,.1f}" if c == "edges_m" else f"median {m:,.0f}", transform=a.transAxes, ha="right", va="top", fontsize=8)
    for s in ("top", "right"): a.spines[s].set_visible(False)
fig.tight_layout(h_pad=1.6, w_pad=2); fig.savefig(os.path.join(sys.argv[2], "FigureS1.png"), dpi=300); fig.savefig(os.path.join(sys.argv[2], "FigureS1.pdf"))
