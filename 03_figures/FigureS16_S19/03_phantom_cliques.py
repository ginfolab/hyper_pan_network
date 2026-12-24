"""Maximal cliques of the core network of gene pairs and closed itemsets (hyperedges) at U >= 15 (Figure S16).
A clique is phantom when each of its gene pairs shares an AP cluster in at least 15 datasets, but the complete set does so in fewer than 15 (cliques of at least three genes).
Input: ../../05_data/AP_info_all_0.5.txt (columns batch_cluster, ID). Output: data/phantom_panelA_size_bins.csv, data/phantom_panelB_by_size.csv.
Needs igraph and pyfim (fim). Usage: python 03_phantom_cliques.py"""
from pathlib import Path
import fim, igraph as ig, pandas as pd
H = Path(__file__).resolve().parent; U = 15
ap = pd.read_csv(H / "../../05_data/AP_info_all_0.5.txt", sep="\t"); clusters = [list(d.ID) for _, d in ap.groupby("batch_cluster")]
closed = fim.fpgrowth(clusters, target="c", supp=-U, zmin=2, report="a"); pairs = fim.fpgrowth(clusters, target="s", supp=-U, zmin=2, zmax=2, report="a")
hyper = pd.Series([len(x[0]) for x in closed]); g = ig.Graph.TupleList([x[0] for x in pairs], directed=False); names = g.vs["name"]
cliques = [[names[v] for v in c] for c in g.maximal_cliques(min=2)]; size = pd.Series([len(c) for c in cliques])
where = {}                                                       # gene -> clusters that contain it (one cluster per dataset)
for i, c in enumerate(clusters):
    for x in c: where.setdefault(x, set()).add(i)
support = [len(set.intersection(*(where[x] for x in c))) for c in cliques]
bins, labels = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 25, 45], ["2", "3", "4", "5", "6", "7", "8", "9", "10", "11-15", "16-20", "21-25", "26-45"]
A = pd.concat([pd.cut(s, bins, labels=labels).value_counts().reindex(labels).rename_axis("bin").reset_index(name="N").assign(group=k, frac=lambda d: d.N / d.N.sum()) for k, s in (("clique", size), ("hyper", hyper))])
A[["group", "bin", "N", "frac"]].to_csv(H / "data/phantom_panelA_size_bins.csv", index=False)
B = pd.DataFrame({"size": size, "phantom": [s < U for s in support]}).query("size >= 3").groupby("size").phantom.agg(n="size", n_phantom="sum").reset_index(); B["pct"] = 100 * B.n_phantom / B.n
B.to_csv(H / "data/phantom_panelB_by_size.csv", index=False)
print(len(pairs), "gene pairs;", len(hyper), "hyperedges, largest", hyper.max(), ";", len(size), "maximal cliques, largest", size.max(), "; phantom:", B.n_phantom.sum(), "of", B.n.sum())
