"""Split of the modularity difference between clades (Table S7, G) and size of the dataset networks.
Qc = IM/m - (K/2m)^2 (IM, edge weight within the unit; K, summed strength of its genes; m, total edge weight of the network), so exactly
  log Qc = log(within-unit density) + log(gene pairs present) - log(m) + log(1 - expected/observed within-unit weight).
Each term is averaged over the datasets of a clade, then over the units; 95% intervals from 10,000 bootstraps of the datasets within clades.
Usage: python S9B_modularity_split.py <New_Escherichia_coli folder> <output folder>
Inputs: FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv, FigureS9B_scheme2/edge_cache/*.rds, Figure 6 clade and region tables.
Output: network_size_by_dataset.csv, S9B_modularity_split.csv"""
import sys, glob, numpy as np, pandas as pd
R, OUT = sys.argv[1].rstrip("/") + "/", sys.argv[2].rstrip("/") + "/"
clade = pd.read_csv(R + "Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt", sep="\t").set_index("Dataset").Clade
region = pd.read_csv(R + "Figure6_scheme2_2026-12-17/Unit_Region_Mapping_scheme2.txt", sep="\t").set_index("Unit").Region
try: N = pd.read_csv(OUT + "network_size_by_dataset.csv")
except FileNotFoundError:
    import pyreadr
    rows = []
    for f in sorted(glob.glob(R + "FigureS9B_scheme2/edge_cache/*.rds")):
        d = list(pyreadr.read_r(f).values())[0]; rows.append((str(d.dataset.iloc[0]), len(np.unique(np.r_[d.a.values, d.b.values])), len(d), float(d.w.sum())))
    N = pd.DataFrame(rows, columns=["Dataset", "genes", "edges", "total_edge_weight"]); N.insert(1, "Clade", N.Dataset.map(clade)); N["density"] = 2 * N.edges / (N.genes * (N.genes - 1))
    N.to_csv(OUT + "network_size_by_dataset.csv", index=False)
T = pd.read_csv(R + "FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv"); T = T[T.Community.isin(region.index) & (T.Valid_Nodes >= 3) & (T.Modularity > 0)]
pairs, m = T.Valid_Nodes * (T.Valid_Nodes - 1) / 2, T.Dataset.map(N.set_index("Dataset").total_edge_weight)
P = pd.DataFrame({"Dataset": T.Dataset, "Unit": T.Community, "Q_c": np.log(T.Modularity), "within-unit density": np.log((T.d_S_IM + T.d_U_IM) / pairs), "gene pairs present": np.log(pairs), "total edge weight (1/m)": -np.log(m)})
P["expected edge weight"] = P["Q_c"] - P.iloc[:, 3:].sum(axis=1); assert P["expected edge weight"].max() <= 0
parts = list(P.columns[2:]); ds, us = N.Dataset.tolist(), sorted(P.Unit.unique()); A = np.stack([P.pivot(index="Dataset", columns="Unit", values=c).reindex(index=ds, columns=us).values for c in parts])
C, G = np.array([clade[d] for d in ds]), np.array([region[u] for u in us])
def diff(sel, a, b):
    x = np.nanmean(A[:, b][:, :, sel], 1) - np.nanmean(A[:, a][:, :, sel], 1); ok = np.isfinite(x).all(0); x = x[:, ok].mean(1); return np.append(x, x[1] + x[2]), ok.sum()
import warnings; warnings.filterwarnings("ignore"); rng = np.random.default_rng(2026); out = []; a = np.flatnonzero(C == "Clade_1")
for c in ("Clade_2", "Clade_3"):
    b = np.flatnonzero(C == c)
    for s, r in {"Regions 1-2": ["Region_1", "Region_2"], "Region 1": ["Region_1"], "Region 2": ["Region_2"], "Region 3": ["Region_3"], "All 152 units": ["Region_1", "Region_2", "Region_3"]}.items():
        sel = np.isin(G, r); e, n = diff(sel, a, b); B = np.array([diff(sel, rng.choice(a, len(a)), rng.choice(b, len(b)))[0] for _ in range(10000)])
        q = np.exp(np.quantile(B, [.025, .975], axis=0)); h = 100 * np.quantile(B / B[:, [0]], [.025, .975], axis=0)
        for j, k in enumerate(parts + ["within-unit edge weight (density + pairs)"]):
            out.append(dict(contrast=f"{c.replace('_', ' ')} vs Clade 1", scope=s, n_units=n, part=k, fold=np.exp(e[j]), fold_lo=q[0, j], fold_hi=q[1, j], share_pct=100 * e[j] / e[0], share_lo=h[0, j], share_hi=h[1, j]))
S = pd.DataFrame(out); S.to_csv(OUT + "S9B_modularity_split.csv", index=False); print(S[S.scope.isin(["Regions 1-2", "All 152 units"])].round(2).to_string())
from scipy import stats
z = np.nanmean(A[0] - np.nanmean(A[0], 0), 1); print("mean log Qc of a dataset vs total edge weight:", stats.spearmanr(z, N.total_edge_weight), "| vs density:", stats.spearmanr(z, N.density))
print(N.groupby("Clade")[["genes", "edges", "total_edge_weight", "density"]].median(), N.density.describe(), stats.kruskal(*[g.density for _, g in N.groupby("Clade")]), sep="\n")
