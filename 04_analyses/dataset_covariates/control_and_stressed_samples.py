"""Networks from control samples only, from stressed samples only, and from equal mixtures of both, in eight series.
Usage: python control_and_stressed_samples.py <New_Escherichia_coli folder> [output folder] [draws, default 100]
control_and_stressed_samples.csv (next to this script) lists the samples: series, run, GEO sample, block (strain or genotype, and experiment), arm and condition, from the GEO sample
records and the run tables of the European Nucleotide Archive. Blocks without one of the two arms are not used. Every network of a series has the same number of samples from each
block, namely the smaller of its two arms; samples are drawn at random where an arm has more. A mixture takes half of the samples of each block from either arm. Correlations, network
(BH FDR < 0.05, top 5% by |r|) and Q_c are computed as for the full datasets, and the units and groups are kept.
Inputs under the folder: PCC/New_pangenome_Escherichia_coli_TPM5.xlsx; FigureS9B_scheme2/inputs/units_666_genes.csv and Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv.
Needs numpy, pandas, scipy, python-calamine and gcc. About 3 minutes on two cores."""
import sys, ctypes, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from scipy import stats
from python_calamine import CalamineWorkbook
base = Path(sys.argv[1]); out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("."); DRAWS = int(sys.argv[3]) if len(sys.argv) > 3 else 100; out.mkdir(parents=True, exist_ok=True)
src = Path(__file__).with_name("control_and_stressed_network.c"); so = (out / "control_and_stressed_network.so").resolve()
subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", "-o", str(so), str(src), "-lm"], check=True); C = ctypes.CDLL(str(so))
arr = lambda t: np.ctypeslib.ndpointer(t, flags="C"); I = ctypes.c_int
C.hist.argtypes = [arr(np.float32), I, I, I, arr(np.int64)]; C.net.argtypes = [arr(np.float32), I, I, ctypes.c_float, arr(np.int32), arr(np.int32)] + [arr(np.float64)] * 3; C.net.restype = ctypes.c_double
raw = pd.read_csv(base / "FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv"); units = sorted(raw.Community.unique())
genes = pd.read_csv(base / "FigureS9B_scheme2/inputs/units_666_genes.csv").set_index("unit").genes.str.split(";"); unit_of = {g: i for i, u in enumerate(units) for g in genes[u]}; size = np.array([len(genes[u]) for u in units])
group = raw.drop_duplicates("Community").set_index("Community").Group[units].astype(str); group_of = np.where(group.str.startswith("Iso"), -1, pd.factorize(group)[0]).astype(np.int32)
ref = raw.pivot(index="Dataset", columns="Community", values="Modularity")[units].astype(float)
samples = pd.read_csv(Path(__file__).with_name("control_and_stressed_samples.csv")); book = CalamineWorkbook.from_path(str(base / "PCC/New_pangenome_Escherichia_coli_TPM5.xlsx"))
B = 200000; edge = np.arange(B + 1) / B
def network(x, unit):
    n = x.shape[1]; z = x - x.mean(1, keepdims=True); nr = np.linalg.norm(z, axis=1); ok = nr > 1e-9 * (1 + np.abs(x).max(1))
    z = np.ascontiguousarray((z[ok] / nr[ok][:, None]).astype(np.float32)); u = unit[ok].copy(); G = len(z); h = np.zeros(B + 1, np.int64); C.hist(z, G, n, B, h)
    above = h[::-1].cumsum()[::-1]; p = 2 * stats.t.sf(edge * np.sqrt((n - 2) / np.maximum(1 - edge ** 2, 1e-15)), n - 2); sig = p < 0.05 * above / h.sum()      # BH from the histogram of |r|
    cut = edge[np.searchsorted(-above, -int(above[np.argmax(sig)] * 0.05))]; E, S, T = np.zeros(len(units)), np.zeros(G), np.zeros(4)
    m = C.net(z, G, n, cut, u, np.where(u >= 0, group_of[u], -1).astype(np.int32), E, S, T)
    q = E / m - (np.bincount(u[u >= 0], S[u >= 0], len(units)) / (2 * m)) ** 2; q[np.bincount(u[(u >= 0) & (S > 0)], minlength=len(units)) < 3] = np.nan; return q, T / T.sum()
lg = lambda q: np.log10(np.where(q > 0, q, np.nan) / size ** 1.525 + 1e-6); top = np.nanmax(lg(ref.values))                                                          # the values of Figure 6
def summary(q, T): return [np.nan_to_num((lg(q) + 6) / (top + 6)).mean(), (np.nan_to_num(q) > 0).mean(), *T]
cols = ["mean_modularity", "share_cohesive", "share_IM", "share_IG", "share_CG", "share_Acc"]; rows = []
for d, s in samples.groupby("series"):
    t = book.get_sheet_by_name(d).to_python(); runs = [str(v) for v in t[0][1:]]; t = t[1:]; g = pd.Series(["Ec_" + str(r[0]).rsplit("&", 1)[1].replace("Ec_", "") for r in t]); k = ~g.duplicated().values
    X = np.array([r[1:] for r in t], float)[k]; unit = np.array([unit_of.get(v, -1) for v in g[k]], np.int32); at = {v: i for i, v in enumerate(runs)}
    q, T = network(X, unit); r0 = ref.loc[d].values; print(d, "stored Q_c reproduced:", (np.isnan(q) == np.isnan(r0)).all(), round(np.corrcoef(q[~np.isnan(q)], r0[~np.isnan(q)])[0, 1], 6)); rows.append((d, "full dataset", len(runs), 1, *summary(q, T), *[np.nan] * 12))
    arms = [[np.array([at[v] for v in b.run[b.arm == a]]) for a in ("control", "stressed")] for _, b in s.groupby("block")]; arms = [a for a in arms if min(map(len, a)) > 0]; size_of = [min(map(len, a)) for a in arms]
    for w, name in enumerate(("control samples", "stressed samples", "mixture")):
        sets = []
        for i in range(DRAWS):
            rng = np.random.default_rng([2026, w, i]); v = []
            for j, (a, m) in enumerate(zip(arms, size_of)):
                half = (m + (i + j) % 2) // 2; take = ((m, 0), (0, m), (half, m - half))[w]; v += [rng.choice(x, y, replace=False) for x, y in zip(a, take)]
            sets.append(tuple(np.sort(np.concatenate(v))))
        sets = sorted(set(sets))
        with ThreadPoolExecutor(2) as ex: R = np.array(list(ex.map(lambda v: summary(*network(X[:, list(v)], unit)), sets)))
        lo, md, hi = np.quantile(R, [.025, .5, .975], axis=0); rows.append((d, name, sum(size_of), len(sets), *md, *lo, *hi))
tab = pd.DataFrame(rows, columns=["series", "network", "samples_per_network", "networks"] + cols + [c + "_2.5pct" for c in cols] + [c + "_97.5pct" for c in cols]).round(4)
tab.to_csv(out / "control_and_stressed_networks.csv", index=False); print(tab.iloc[:, :10].to_string(index=False))
