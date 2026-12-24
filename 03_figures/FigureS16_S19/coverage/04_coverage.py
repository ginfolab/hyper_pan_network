"""Number of genes covered by matching RegulonDB terms for the modules in work/ (rule: see README.md). usage: python 04_coverage.py
Input: work/<method>_U<U>.csv, ../data/regulondb_annotation_flat.csv. Output: ../data/coverage_pairs_vs_hyperedges.csv (mean and SD of 50 seeds)."""
import numpy as np, pandas as pd
from pathlib import Path
H = Path(__file__).resolve().parent; MIN_SHARED, MIN_TERM, MIN_MODULE, TAU = 2, 2, 2, .5
R = pd.read_csv(H / "../data/regulondb_annotation_flat.csv"); TYPES = ["Operon", "RC_extended", "RC_strict", "Regulon"]; ty = R.Type.replace({"RC_only": "RC_strict", "RC_muti": "RC_extended"}).map(TYPES.index).values
G = [list(dict.fromkeys(x.strip() for x in s.split(","))) for s in R.Term_clustid]; T_all, G_all = np.repeat(np.arange(len(R)), [len(x) for x in G]), np.array([g for x in G for g in x])

def coverage(t, g, n_net, module, n_genes):
    """t, g: term-gene pairs of the network; n_net: network genes per term; module: module label of every network gene"""
    lab, mod = np.unique(module.astype(str), return_inverse=True); size = np.bincount(mod); key, k, shared = np.unique(t * len(lab) + mod[g], return_inverse=True, return_counts=True); term, m = key // len(lab), key % len(lab)
    F = 2 * shared / (size[m] + n_net[term]); F[(size[m] < MIN_MODULE) | (shared < MIN_SHARED)] = -1
    o = np.lexsort((m, -F, term)); best = np.zeros(len(key), bool); best[o[np.r_[True, term[o][1:] != term[o][:-1]]]] = True   # best module of each term
    hit = (best & (F >= TAU - 1e-9))[k]; C = np.zeros((len(TYPES), n_genes), bool); C[ty[t[hit]], g[hit]] = True; return C.sum(1)

out = []
for method in ("pairs", "pairs_weighted", "bipartite", "hypergraph_modularity"):
    for f in sorted((H / "work").glob(f"{method}_U*.csv"), key=lambda p: int(p.stem.split("_U")[1])):
        d = pd.read_csv(f, index_col=0); pos = pd.Series(np.arange(len(d)), index=d.index); keep = np.isin(G_all, d.index.values); t, g = T_all[keep], pos[G_all[keep]].values; n = np.bincount(t, minlength=len(R)); k = n[t] >= MIN_TERM
        X = np.array([coverage(t[k], g[k], n, d[c].values, len(d)) for c in d.columns]); out += [(method, a, int(f.stem.split("_U")[1]), x.mean(), x.std(ddof=1)) for a, x in zip(TYPES, X.T)]
pd.DataFrame(out, columns=["method", "Type", "U", "mean", "std"]).to_csv(H / "../data/coverage_pairs_vs_hyperedges.csv", index=False)
