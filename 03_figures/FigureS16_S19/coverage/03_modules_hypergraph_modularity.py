"""Modules by hypergraph modularity (Kaminski et al. 2019) of the maximal itemsets: weight U^2, gamma = 2, 50 seeds.
Start: Louvain (resolution gamma, first level) on the weighted clique expansion, in which a hyperedge of d genes adds w/(d - 1) to each of its pairs; then the single-gene moves of hypergraph_moves.c.
usage: python 03_modules_hypergraph_modularity.py [U,U,...]. Output: work/hypergraph_modularity_U<U>.csv (gene, one column per seed)."""
import sys, random, ctypes as C, subprocess, itertools, numpy as np, pandas as pd, igraph as ig
from math import comb
from pathlib import Path
H = Path(__file__).resolve().parent; W = H / "work"; GAMMA, SWEEPS = 2.0, 20
US = [int(u) for u in sys.argv[1].split(",")] if len(sys.argv) > 1 else [5, 6, 7, 8, 9, 10, 11, 12, 15, 20, 25, 30, 35, 40, 45, 50]
subprocess.run(["gcc", "-O3", "-shared", "-fPIC", "-o", W / "hypergraph_moves.so", H / "hypergraph_moves.c"], check=True); LIB = C.CDLL(str(W / "hypergraph_moves.so"))
ptr = lambda a: a.ctypes.data_as(C.c_void_p)
for U in US:
    d = pd.read_csv(W / f"maximal_U{U}.csv"); sets = [x.split(",") for x in d.Itemsets]; w = d.Universality.values.astype(float) ** 2; genes = sorted({g for x in sets for g in x}); ix = {g: i for i, g in enumerate(genes)}
    mem = [sorted(ix[g] for g in x) for x in sets]; size = np.array([len(m) for m in mem]); nE, nV = len(mem), len(genes)
    eptr = np.r_[0, np.cumsum(size)].astype(np.int64); emem = np.concatenate(mem).astype(np.int32); o = np.argsort(emem, kind="stable"); gedge = np.repeat(np.arange(nE), size)[o].astype(np.int32); gptr = np.r_[0, np.cumsum(np.bincount(emem, minlength=nV))].astype(np.int64)
    code, val = [], []
    for k in np.unique(size):                                                     # weighted clique expansion
        e = np.flatnonzero(size == k); M = np.array([mem[i] for i in e], np.int64); a, b = np.array(list(itertools.combinations(range(k), 2))).T
        code.append((M[:, a] * nV + M[:, b]).ravel()); val.append(np.repeat(w[e] / (k - 1), len(a)))
    code, inv = np.unique(np.concatenate(code), return_inverse=True); g = ig.Graph(n=nV, edges=np.c_[code // nV, code % nV].tolist()); pw = np.bincount(inv, np.concatenate(val)).tolist()
    tot = np.bincount(size, w); T = [(k, c, tot[k] * c / k * comb(int(k), c)) for k in np.unique(size) for c in range(int(k) // 2 + 1, int(k) + 1)]; D, Cc, Wt = (np.array(x, t) for x, t in zip(zip(*T), (np.int32, np.int32, float))); ig.set_random_number_generator(random); out = {}
    for seed in range(1, 51):
        random.seed(seed); m = np.array(g.community_multilevel(weights=pw, resolution=GAMMA, return_levels=True)[0].membership, np.int32)
        rng = np.random.default_rng(seed); perm = np.concatenate([rng.permutation(nV) for _ in range(SWEEPS)]).astype(np.int32)
        LIB.moves(nE, nV, ptr(eptr), ptr(emem), ptr(gptr), ptr(gedge), ptr(w), ptr(m), C.c_double(GAMMA), SWEEPS, ptr(perm), len(T), ptr(D), ptr(Cc), ptr(Wt), int(size.max())); out[seed] = np.unique(m, return_inverse=True)[1]
    pd.DataFrame(out, index=pd.Index(genes, name="gene")).to_csv(W / f"hypergraph_modularity_U{U}.csv"); print(U, nE, nV, flush=True)
