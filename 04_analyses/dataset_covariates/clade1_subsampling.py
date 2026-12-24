"""Does the sample count explain the low modularity of Clade 3? The Clade 1 datasets are reduced to the sample counts of Clade 3 and Q_c is computed again.
Usage: python clade1_subsampling.py <New_Escherichia_coli folder> [output folder] [draws, default 100]
From every Clade 1 dataset with more than k samples, k samples are drawn at random without replacement (k = 22, the median of Clade 3, and k = 15, the smallest number of samples
of a dataset). Correlations, network (BH FDR < 0.05, top 5% by |r|) and Q_c are computed as for the full datasets; the units are kept. The datasets are then clustered as in Figure 6.
Inputs under the folder: PCC/New_pangenome_Escherichia_coli_TPM5.xlsx; FigureS9B_scheme2/inputs/units_666_genes.csv and Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv;
Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt. Needs numpy, pandas, scipy, python-calamine and gcc. About 8 minutes for 100 draws on two cores."""
import sys, ctypes, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import linkage, fcluster
from python_calamine import CalamineWorkbook
base = Path(sys.argv[1]); out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("."); DRAWS = int(sys.argv[3]) if len(sys.argv) > 3 else 100; out.mkdir(parents=True, exist_ok=True)
src = Path(__file__).with_name("subsampling_network.c"); so = (out / "subsampling_network.so").resolve()
subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", "-o", str(so), str(src), "-lm"], check=True); C = ctypes.CDLL(str(so))
arr = lambda t: np.ctypeslib.ndpointer(t, flags="C"); I = ctypes.c_int
C.hist.argtypes = [arr(np.float32), I, I, I, arr(np.int64)]; C.net.argtypes = [arr(np.float32), I, I, ctypes.c_float, arr(np.int32), arr(np.float64), arr(np.float64)]; C.net.restype = ctypes.c_double
raw = pd.read_csv(base / "FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv"); units = sorted(raw.Community.unique())
genes = pd.read_csv(base / "FigureS9B_scheme2/inputs/units_666_genes.csv").set_index("unit").genes.str.split(";"); unit_of = {g: i for i, u in enumerate(units) for g in genes[u]}; size = np.array([len(genes[u]) for u in units])
clade = pd.read_csv(base / "Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt", sep="\t").set_index("Dataset").Clade; names = list(clade.index); cl = clade.values
book = CalamineWorkbook.from_path(str(base / "PCC/New_pangenome_Escherichia_coli_TPM5.xlsx")); X, U = {}, {}
for d in names:
    s = book.get_sheet_by_name(d).to_python()[1:]; g = pd.Series(["Ec_" + str(r[0]).rsplit("&", 1)[1].replace("Ec_", "") for r in s]); k = ~g.duplicated().values
    X[d] = np.array([r[1:] for r in s], float)[k]; U[d] = np.array([unit_of.get(x, -1) for x in g[k]], np.int32)
B = 200000; edge = np.arange(B + 1) / B
def qc(d, cols=None):
    x = X[d] if cols is None else X[d][:, cols]; n = x.shape[1]; z = x - x.mean(1, keepdims=True); nr = np.linalg.norm(z, axis=1); ok = nr > 1e-9 * (1 + np.abs(x).max(1))
    z = np.ascontiguousarray((z[ok] / nr[ok][:, None]).astype(np.float32)); u = U[d][ok].copy(); G = len(z); h = np.zeros(B + 1, np.int64); C.hist(z, G, n, B, h)
    above = h[::-1].cumsum()[::-1]; p = 2 * stats.t.sf(edge * np.sqrt((n - 2) / np.maximum(1 - edge ** 2, 1e-15)), n - 2); sig = p < 0.05 * above / h.sum()      # BH from the histogram of |r|
    if not sig.any(): return np.full(len(units), np.nan)
    cut = edge[np.searchsorted(-above, -int(above[np.argmax(sig)] * 0.05))]; E, S = np.zeros(len(units)), np.zeros(G); m = C.net(z, G, n, cut, u, E, S)
    q = E / m - (np.bincount(u[u >= 0], S[u >= 0], len(units)) / (2 * m)) ** 2; q[np.bincount(u[(u >= 0) & (S > 0)], minlength=len(units)) < 3] = np.nan; return q
with ThreadPoolExecutor(2) as ex: full = np.array(list(ex.map(qc, names)))
ref = raw.pivot(index="Dataset", columns="Community", values="Modularity").loc[names, units].values.astype(float)
print("full datasets against the stored Q_c: same missing cells", (np.isnan(ref) == np.isnan(full)).all(), "| smallest correlation", min(np.corrcoef(a[~np.isnan(a)], b[~np.isnan(a)])[0, 1] for a, b in zip(ref, full)))
lg = lambda q: np.log10(np.where(q > 0, q, np.nan) / size ** 1.525 + 1e-6)
top = np.nanmax(lg(full)); scale = lambda q: np.nan_to_num((lg(q) + 6) / (top + 6)); V = scale(full); value, cohesive = V.mean(1), (np.nan_to_num(full) > 0).mean(1)      # the values of Figure 6
i1, i3 = np.where(cl == "Clade_1")[0], np.where(cl == "Clade_3")[0]; print(pd.DataFrame({"clade": cl, "mean_value": value, "share_cohesive": cohesive}).groupby("clade").median().round(3))
def draw(a):
    i, k, b = a; n = X[names[i]].shape[1]; return qc(names[i], np.sort(np.random.default_rng([2026, k, b, i]).choice(n, k, replace=False)))
rows = []
for k in (22, 15):
    red = [i for i in i1 if X[names[i]].shape[1] > k]; jobs = [(i, k, b) for b in range(DRAWS) for i in red]
    with ThreadPoolExecutor(2) as ex: R = np.array(list(ex.map(draw, jobs))).reshape(DRAWS, len(red), -1)
    med, moved, per = [], [], []
    for b in range(DRAWS):
        W, c = V.copy(), cohesive.copy(); W[red] = scale(R[b]); c[red] = (np.nan_to_num(R[b]) > 0).mean(1); med.append((np.median(W.mean(1)[i1]), np.median(c[i1]))); per.append((W.mean(1)[red], c[red]))
        l = fcluster(linkage(W, "ward"), 3, "maxclust"); moved.append((l[i1] == np.bincount(l[i3]).argmax()).sum())
    med = np.array(med); q = np.quantile(med, [.025, .5, .975], axis=0).round(3); print(f"{k} samples: {len(red)} of {len(i1)} Clade 1 datasets reduced; median mean value {q[1, 0]} ({q[0, 0]}-{q[2, 0]}); median share cohesive {q[1, 1]} ({q[0, 1]}-{q[2, 1]}); Clade 1 datasets in the cluster of Clade 3: median {np.median(moved)}, maximum {max(moved)}")
    per = np.array(per).mean(0); rows += [(names[i], X[names[i]].shape[1], k, value[i], cohesive[i], per[0, j], per[1, j]) for j, i in enumerate(red)]
pd.DataFrame(rows, columns=["Dataset", "samples", "samples_drawn", "mean_value_full", "share_cohesive_full", "mean_value_subsampled", "share_cohesive_subsampled"]).round(4).to_csv(out / "clade1_subsampling_per_dataset.csv", index=False)
