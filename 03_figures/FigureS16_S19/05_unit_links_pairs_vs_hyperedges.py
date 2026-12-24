"""Links between units from gene pairs and from hyperedges at the same U (units with at most eight genes, the input of the group step).
Two units are linked by gene pairs when at least one gene pair between them has U >= u, and by hyperedges when a maximal itemset (>= 3 genes, U >= u) contains genes of both.
A link is co-regulated when at least half of the genes of each unit belong to the same RegulonDB term (as in Figure S19).
Usage:  python 05_unit_links_pairs_vs_hyperedges.py   (reads data/ and ../../05_data/AP_info_all_0.5.txt; writes data/unit_links_pairs_vs_hyperedges.csv)
Needs:  pandas, numpy, networkx and pyfim (fim)."""
import sys, itertools
from collections import defaultdict
from pathlib import Path
import fim, networkx as nx, numpy as np, pandas as pd
H = Path(__file__).resolve().parent; D = Path(sys.argv[1]) if len(sys.argv) > 1 else H / "data"; AP = sys.argv[2] if len(sys.argv) > 2 else H / "../../05_data/AP_info_all_0.5.txt"
U = pd.read_csv(D / "grp2_units_hyper.csv"); U = U[U.n <= 8].reset_index(drop=True); genes = [set(s.split(";")) for s in U.genes]; unit_of = {g: i for i, s in enumerate(genes) for g in s}
core = set(pd.read_csv(D / "core_genes_modules_k12.csv").Ec_clustid)
terms = [t for t in (set(x) & core for x in pd.read_csv(D / "regulondb_annotation_flat.csv").Term_clustid.str.split(r",\s*")) if len(t) >= 2]
ann = [{i for i, t in enumerate(terms) if len(s & t) >= 0.5 * len(s)} for s in genes]; co = lambda k: bool(ann[k[0]] & ann[k[1]])
ap = pd.read_csv(AP, sep="\t"); clusters = [list(d) for _, d in ap[ap.ID.isin(unit_of)].groupby("batch_cluster").ID]
strongest = defaultdict(int)                                                 # largest U of the gene pairs between two units
for (a, b), s in fim.fpgrowth(clusters, target="s", supp=-5, zmin=2, zmax=2, report="a"):
    k = tuple(sorted((unit_of[a], unit_of[b])))
    if k[0] != k[1]: strongest[k] = max(strongest[k], s)
share = lambda S: np.mean([co(k) for k in S]) if S else np.nan
largest = lambda S: max(map(len, nx.connected_components(nx.Graph(list(S)))))
rows = []
for u in (5, 7, 9, 11, 13, 15):
    hyper = set()
    for items, _ in fim.fpgrowth(clusters, target="m", supp=-u, zmin=3, report="a"): hyper |= set(itertools.combinations(sorted({unit_of[g] for g in items}), 2))
    pairs = {k for k, v in strongest.items() if v >= u}; top = sorted(pairs, key=lambda k: -strongest[k])[:len(hyper)]
    rows.append(dict(U=u, links_pairs=len(pairs), links_hyperedges=len(hyper), coregulated_pairs=share(pairs), coregulated_hyperedges=share(hyper), coregulated_only_pairs=share(pairs - hyper),
                     coregulated_strongest_pairs_same_number=share(top), units_pairs=len({x for k in pairs for x in k}), units_hyperedges=len({x for k in hyper for x in k}), largest_component_pairs=largest(pairs), largest_component_hyperedges=largest(hyper)))
n = len(U); print("units", n, "| co-regulated share of all unit pairs %.4f" % np.mean([co(k) for k in itertools.combinations(range(n), 2)]))
T = pd.DataFrame(rows); T.to_csv(D / "unit_links_pairs_vs_hyperedges.csv", index=False) if len(sys.argv) < 2 else T.to_csv("unit_links_pairs_vs_hyperedges.csv", index=False); print(T.round(3).to_string(index=False))
