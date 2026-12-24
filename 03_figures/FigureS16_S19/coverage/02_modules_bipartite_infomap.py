"""Modules from the bipartite network of genes and maximal itemsets (link weight U^2), Infomap of igraph (version 1.0 or later) at Markov time 1, best of 10 trials, 50 seeds.
usage: python 02_modules_bipartite_infomap.py [U,U,...]; NCORE processes (default 2). Output: work/bipartite_U<U>.csv (gene, one column per seed)."""
import os, sys, random, numpy as np, pandas as pd, igraph as ig, multiprocessing as mp
from pathlib import Path
assert int(ig.__version__.split('.')[0]) >= 1, 'igraph 1.0 or later is needed (see README.md)'
H = Path(__file__).resolve().parent / "work"
US = [int(u) for u in sys.argv[1].split(",")] if len(sys.argv) > 1 else [5, 6, 7, 8, 9, 10, 11, 12, 15, 20, 25, 30, 35, 40, 45, 50]

def one(seed):
    ig.set_random_number_generator(random); random.seed(seed)
    return NET.community_infomap(edge_weights=W, trials=10).membership[:N]

if __name__ == "__main__":
    for U in US:
        d = pd.read_csv(H / f"maximal_U{U}.csv"); sets = [x.split(",") for x in d.Itemsets]; genes = sorted({g for x in sets for g in x}); ix = {g: i for i, g in enumerate(genes)}; N = len(genes)
        NET = ig.Graph(n=N + len(sets), edges=[(ix[g], N + k) for k, x in enumerate(sets) for g in x]); W = [float(u) ** 2 for x, u in zip(sets, d.Universality) for _ in x]
        with mp.get_context("fork").Pool(int(os.environ.get("NCORE", "2"))) as p: M = p.map(one, range(1, 51), chunksize=1)
        pd.DataFrame(np.array(M).T, index=pd.Index(genes, name="gene"), columns=range(1, 51)).to_csv(H / f"bipartite_U{U}.csv"); print(U, len(sets), N, flush=True)
