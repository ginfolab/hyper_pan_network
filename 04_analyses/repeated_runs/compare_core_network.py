"""Core network and clades of Figure 6 when the repeated runs of a sample are averaged in six datasets (run average_repeated_runs.R first).
Usage: python compare_core_network.py <AP_info_all_0.5.txt> <AP_info_runs_averaged.txt> <New_Escherichia_coli folder>
U is counted again with the new AP clusters of the six datasets. For the clades, Q_c of the 152 units is computed for these datasets as in 03_figures and the
matrix of Figure 6 is clustered again (Ward linkage, three clusters). Needs numpy, pandas, scipy, python-calamine and gcc; uses ../dataset_covariates/subsampling_network.c."""
import sys, ctypes, subprocess, tempfile
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import linkage, fcluster
from python_calamine import CalamineWorkbook
old, new = [pd.read_csv(f, sep="\t") for f in sys.argv[1:3]]; base = Path(sys.argv[3]); here = Path(__file__).resolve().parent
genes = sorted(set(old.ID) | set(new.ID)); code = {g: i for i, g in enumerate(genes)}; M = 10 ** 6
def pairs(t):
    out = []
    for _, v in t.groupby("batch_cluster").ID:
        a = np.sort(np.array([code[g] for g in v], np.int64)); i, j = np.triu_indices(len(a), 1); out.append(a[i] * M + a[j])
    return np.concatenate(out)
def core(P): u, c = np.unique(np.concatenate(P), return_counts=True); return u[c >= 15]
d_old, d_new = old.batch_cluster.str.split("_").str[0], new.batch_cluster.str.split("_").str[0]; six = set(d_new)
keep = pairs(old[~d_old.isin(six)]); a = core([keep, pairs(old[d_old.isin(six)])]); b = core([keep, pairs(new)]); n = lambda e: len(np.unique(np.concatenate([e // M, e % M])))
print(f"core network: {len(a)} pairs, {n(a)} genes; with averaged runs {len(b)} pairs, {n(b)} genes; {np.isin(a, b).sum()} of the {len(a)} pairs kept ({100 * np.isin(a, b).mean():.1f}%)")
so = Path(tempfile.mkdtemp()) / "net.so"; subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", "-o", str(so), str(here.parent / "dataset_covariates/subsampling_network.c"), "-lm"], check=True); C = ctypes.CDLL(str(so))
arr = lambda t: np.ctypeslib.ndpointer(t, flags="C"); I = ctypes.c_int
C.hist.argtypes = [arr(np.float32), I, I, I, arr(np.int64)]; C.net.argtypes = [arr(np.float32), I, I, ctypes.c_float, arr(np.int32), arr(np.float64), arr(np.float64)]; C.net.restype = ctypes.c_double
raw = pd.read_csv(base / "FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv"); units = sorted(raw.Community.unique()); ug = pd.read_csv(base / "FigureS9B_scheme2/inputs/units_666_genes.csv").set_index("unit").genes.str.split(";")
unit_of = {g: i for i, u in enumerate(units) for g in ug[u]}; size = np.array([len(ug[u]) for u in units]); clade = pd.read_csv(base / "Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt", sep="\t").set_index("Dataset").Clade
Q = raw.pivot(index="Dataset", columns="Community", values="Modularity").loc[clade.index, units].astype(float); lg = lambda q: np.log10(np.where(q > 0, q, np.nan) / size ** 1.525 + 1e-6); top = np.nanmax(lg(Q.values)); scale = lambda q: np.nan_to_num((lg(q) + 6) / (top + 6))
B = 200000; edge = np.arange(B + 1) / B; book = CalamineWorkbook.from_path(str(base / "PCC/New_pangenome_Escherichia_coli_TPM5.xlsx")); runs = pd.read_csv(here / "runs_of_the_same_sample.csv").set_index("run").geo_sample; V = scale(Q.values)
def qc(d):
    t = book.get_sheet_by_name(d).to_python(); s = [runs[v] for v in t[0][1:]]; g = pd.Series(["Ec_" + str(r[0]).rsplit("&", 1)[1].replace("Ec_", "") for r in t[1:]]); k = ~g.duplicated().values
    x = pd.DataFrame(np.array([r[1:] for r in t[1:]], float)[k], index=g[k]).T.groupby(s).mean().T; x = x[(x >= 5).any(axis=1)]; m = x.shape[1]; z = x.values - x.values.mean(1, keepdims=True); nr = np.linalg.norm(z, axis=1); ok = nr > 1e-9 * (1 + x.values.max(1))
    z = np.ascontiguousarray((z[ok] / nr[ok][:, None]).astype(np.float32)); u = np.array([unit_of.get(v, -1) for v in x.index[ok]], np.int32); G = len(z); h = np.zeros(B + 1, np.int64); C.hist(z, G, m, B, h); above = h[::-1].cumsum()[::-1]
    p = 2 * stats.t.sf(edge * np.sqrt((m - 2) / np.maximum(1 - edge ** 2, 1e-15)), m - 2); cut = edge[np.searchsorted(-above, -int(above[np.argmax(p < 0.05 * above / h.sum())] * 0.05))]; E, S = np.zeros(len(units)), np.zeros(G); w = C.net(z, G, m, cut, u, E, S)
    q = E / w - (np.bincount(u[u >= 0], S[u >= 0], len(units)) / (2 * w)) ** 2; q[np.bincount(u[(u >= 0) & (S > 0)], minlength=len(units)) < 3] = np.nan; return q
for d in sorted(six): V[list(clade.index).index(d)] = scale(qc(d))
l = fcluster(linkage(V, "ward"), 3, "maxclust"); t = pd.crosstab(clade.values, l); name = {c: t[c].idxmax() for c in t}; now = np.array([name[c] for c in l]); print(pd.crosstab(clade.values, now, rownames=["Figure 6"], colnames=["averaged runs"])); print("datasets in another clade:", (now != clade.values).sum())
