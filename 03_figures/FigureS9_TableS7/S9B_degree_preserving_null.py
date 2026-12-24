"""Two null models for the Figure S9B edge types (IM, IG, CG, Acc), Clade 2 against Clade 1.
D: degree-preserving rewiring of each dataset network (double edge swaps, 10 attempted swaps per edge; the weight stays with the edge)
L: unit labels permuted among the unit genes (unit sizes, groups and regions kept)
1,000 replicates each. Inputs: the cached top-5% networks (edge_cache/*.rds, written by S9B_permutation_null.R), the unit and
group tables, and the Figure 6 clades and regions.
Build:  gcc -O3 -march=native -o S9B_degree_preserving_null S9B_degree_preserving_null.c
Usage:  python S9B_degree_preserving_null.py <New_Escherichia_coli folder> <work folder> [--analyse-only]
Output: S9B_nulls_shift.csv (Clade 2 - Clade 1 shift per unit), S9B_nulls_dataset_level.csv (datasets as replicates)
Needs numpy, pandas, scipy, pyreadr. About 35 min on 4 cores."""
import sys, os, glob, subprocess, warnings
import numpy as np, pandas as pd
from scipy import stats
warnings.filterwarnings("ignore")
ROOT, W = sys.argv[1].rstrip("/") + "/", sys.argv[2]
HERE = os.path.dirname(os.path.abspath(__file__)); EDGES = ["IM", "IG", "CG", "Acc"]; NREP, NPROC = 1000, 4
F6 = ROOT + "Figure6_scheme2_2026-12-17/"; S9 = ROOT + "FigureS9B_scheme2/"
clade = pd.read_csv(F6 + "Dataset_Clade_Mapping_scheme2.txt", sep="\t").set_index("Dataset").Clade
region = pd.read_csv(F6 + "Unit_Region_Mapping_scheme2.txt", sep="\t").set_index("Unit").Region
p = lambda f: os.path.join(W, f)

def prepare():
    import pyreadr
    units = pd.read_csv(S9 + "inputs/units_666_genes.csv"); grp = pd.read_csv(S9 + "inputs/groups_65_units.csv").set_index("unit").group
    gid = lambda s: [int(x.split("_")[1]) for x in s.split(";")]
    E = {}
    for f in sorted(glob.glob(S9 + "edge_cache/*.rds")):
        d = list(pyreadr.read_r(f).values())[0]; n = str(d.dataset.iloc[0])
        if clade[n] != "Clade_3": E[n] = (d.a.values.astype(np.int32), d.b.values.astype(np.int32), d.w.values.astype(np.float32))
    names = sorted(E, key=lambda k: -len(E[k][0])); U = list(units.unit)
    NG = max(max(max(E[k][0].max(), E[k][1].max()) for k in names), max(max(gid(s)) for s in units.genes)) + 1
    gu = np.full(NG, -1, np.int32)
    for i, s in enumerate(units.genes): gu[gid(s)] = i
    ugi = pd.factorize(pd.Series([grp.get(u, "Iso_" + u) for u in U]))[0].astype(np.int32)
    ev = [u for u in U if u in region.index]; evi = np.array([U.index(u) for u in ev], np.int32); pool = np.flatnonzero(gu >= 0).astype(np.int32)
    with open(p("data.bin"), "wb") as f:
        np.array([len(names), NG, len(U), len(ev), len(pool)], np.int32).tofile(f)
        for x in (gu, ugi, evi, pool): x.tofile(f)
        for k in names:
            a, b, w = E[k]; nd = np.unique(np.r_[a, b]); np.array([len(nd), len(a)], np.int32).tofile(f); nd.astype(np.int32).tofile(f)
            np.searchsorted(nd, a).astype(np.int32).tofile(f); np.searchsorted(nd, b).astype(np.int32).tofile(f); w.tofile(f)
    pd.Series(names).to_csv(p("datasets.csv"), index=False); pd.Series(ev).to_csv(p("units.csv"), index=False)

def simulate():
    exe = os.path.join(HERE, "S9B_degree_preserving_null"); run = lambda *a: subprocess.Popen([exe, "data.bin", *map(str, a)], cwd=W)
    assert run("O", 0, 1, 0, "obs.bin", "obs.log").wait() == 0
    n = NREP // NPROC
    for mode, q in (("L", 0), ("D", 10)):
        ps = [run(mode, i * n, (i + 1) * n, q, f"{mode}{i}.bin", f"{mode}{i}.log") for i in range(NPROC)]
        assert all(x.wait() == 0 for x in ps)

if "--analyse-only" not in sys.argv: prepare(); simulate()

ds = pd.read_csv(p("datasets.csv")).iloc[:, 0].tolist(); un = pd.read_csv(p("units.csv")).iloc[:, 0].tolist(); nd, nu = len(ds), len(un)
C = np.array([clade[d] for d in ds]); c1, c2 = C == "Clade_1", C == "Clade_2"; RG = np.array([region[u] for u in un])
load = lambda f: np.fromfile(f, np.float32).reshape(-1, nd, nu, 6)          # V, K, IM, IG, CG, Acc
O = load(p("obs.bin"))[0].astype(float); m = np.zeros(nd)
with open(p("data.bin"), "rb") as f:                                            # total edge weight of each network
    h = np.fromfile(f, np.int32, 5); f.seek(4 * (5 + int(h[1:].sum())))
    for d in range(nd): q = np.fromfile(f, np.int32, 2); f.seek(4 * int(q[0]) + 8 * int(q[1]), 1); m[d] = np.fromfile(f, np.float32, q[1]).astype(float).sum()
def keep(A): return (A[..., 0] >= 3) & (A[..., 2] / m[:, None] - (A[..., 1] / (2 * m[:, None])) ** 2 >= 0)   # as in Figure S9B
M0 = keep(O); F = np.array([2, 2, 2, 1.0])                                      # per-gene strength: 2 IM, 2 IG, 2 CG, Acc
SC = {"Regions 1-2": ["Region_1", "Region_2"], "Region 1": ["Region_1"], "Region 2": ["Region_2"], "Region 3": ["Region_3"]}
def rrb(d):
    z = d[d != 0]; k = stats.rankdata(np.abs(z)); return (k[z > 0].sum() - k[z < 0].sum()) / k.sum() if len(z) else 0.0
def shifts(A, mask):
    X = A[..., 2:] * F / np.where(mask, A[..., 0], np.nan)[..., None]; a, b = np.nanmean(X[c1], 0), np.nanmean(X[c2], 0)
    ok = mask[c1].any(0) & mask[c2].any(0); out = []
    for s, r in SC.items():
        sel = ok & np.isin(RG, r)
        for j in range(4): dd = b[sel, j] - a[sel, j]; out.append((np.median(dd), rrb(dd), a[sel, j].mean(), b[sel, j].mean(), sel.sum()))
    return np.array(out)
two = lambda z, o: min(1.0, 2 * min((1 + (z <= o).sum()) / (len(z) + 1), (1 + (z >= o).sum()) / (len(z) + 1)))
obs = shifts(O, M0); rows = []; keys = [(s, e) for s in SC for e in EDGES]; ED = np.zeros((nd, nu, 6)); ndeg = 0
for mode, lab in (("D", "degree-preserving"), ("L", "label permutation")):
    R = []
    for f in sorted(glob.glob(p(mode + "[0-9].bin"))):
        for A in load(f):
            A = A.astype(float); R.append(shifts(A, M0 if mode == "D" else keep(A)))     # D keeps the observed unit-dataset pairs
            if mode == "D": ED += A; ndeg += 1
    R = np.array(R); print(lab, "replicates", len(R))
    for i, (s, e) in enumerate(keys):
        z = R[:, i]; o = obs[i]; q = np.quantile(z, [.025, .975], axis=0)
        rows.append(dict(null=lab, scope=s, edge=e, n_units=int(o[4]), replicates=len(R), observed_median_shift=o[0], null_median_shift=z[:, 0].mean(), null_shift_lo=q[0, 0], null_shift_hi=q[1, 0], p_median_shift=two(z[:, 0], o[0]),
                         observed_r=o[1], null_r=z[:, 1].mean(), null_r_lo=q[0, 1], null_r_hi=q[1, 1], p_r=two(z[:, 1], o[1]), observed_C1=o[2], observed_C2=o[3], null_C1=z[:, 2].mean(), null_C2=z[:, 3].mean()))
pd.DataFrame(rows).to_csv(p("S9B_nulls_shift.csv"), index=False)
ED /= ndeg; rows = []                                                            # datasets as replicates, summed over the units of a scope
for s, r in SC.items():
    sel = M0[c1].any(0) & M0[c2].any(0) & np.isin(RG, r); mk = M0[:, sel][..., None]
    o, e0 = np.where(mk, O[:, sel], 0).sum(1), np.where(mk, ED[:, sel], 0).sum(1); so, se = o[:, 2:] * F / o[:, [1]], e0[:, 2:] * F / e0[:, [1]]
    for j, e in enumerate(EDGES):
        ra, ok = o[:, 2 + j] / e0[:, 2 + j], e0[:, 2 + j] > 0; u = lambda x: stats.mannwhitneyu(x[c1 & ok], x[c2 & ok]).pvalue
        rows.append(dict(scope=s, edge=e, datasets_C1=int((c1 & ok).sum()), datasets_C2=int((c2 & ok).sum()), obs_exp_C1=np.median(ra[c1 & ok]), obs_exp_C2=np.median(ra[c2 & ok]), p_obs_exp=u(ra),
                         share_C1=np.median(so[c1 & ok, j]), share_C2=np.median(so[c2 & ok, j]), p_share=u(so[:, j]), expected_share_C1=np.median(se[c1 & ok, j]), expected_share_C2=np.median(se[c2 & ok, j])))
pd.DataFrame(rows).to_csv(p("S9B_nulls_dataset_level.csv"), index=False)
