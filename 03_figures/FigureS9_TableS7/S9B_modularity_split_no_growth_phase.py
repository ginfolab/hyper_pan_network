"""Clade 2 against Clade 1: Q_c and within-unit density without the growth-phase series (units of Regions 1 and 2).
Same terms and averaging as S9B_modularity_split.py: log values averaged over the datasets of a clade, then over the units; 95% intervals from 10,000 bootstraps of the datasets within clades.
Growth-phase series = datasets whose samples cover different growth phases (column Growth_phase_series of Table S1); growth-state designs = growth_state in column Design_axis.
Usage: python S9B_modularity_split_no_growth_phase.py <New_Escherichia_coli folder> <Additional file 2 (Table S1), .xlsx> [output.csv]"""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore"); R = sys.argv[1].rstrip("/") + "/"; F = R + "Figure6_scheme2_2026-12-17/"
clade = pd.read_csv(F + "Dataset_Clade_Mapping_scheme2.txt", sep="\t").set_index("Dataset").Clade
region = pd.read_csv(F + "Unit_Region_Mapping_scheme2.txt", sep="\t").set_index("Unit").Region
cov = pd.read_excel(sys.argv[2], sheet_name="Supp. Table S1", header=1).drop_duplicates("Dataset").set_index("Dataset").loc[clade.index]
T = pd.read_csv(R + "FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv"); T = T[T.Community.isin(region.index) & (T.Valid_Nodes >= 3) & (T.Modularity > 0)]
pairs = T.Valid_Nodes * (T.Valid_Nodes - 1) / 2
P = pd.DataFrame({"Dataset": T.Dataset, "Unit": T.Community, "Q_c": np.log(T.Modularity), "density": np.log((T.d_S_IM + T.d_U_IM) / pairs)})
ds, us = clade.index.tolist(), sorted(P.Unit.unique()); A = np.stack([P.pivot(index="Dataset", columns="Unit", values=c).reindex(index=ds, columns=us).values for c in ("Q_c", "density")])
C = clade.values; phase = cov.Growth_phase_series.astype(float).values == 1; state = (cov.Design_axis == "growth_state").values; sel = np.array([region[u] in ("Region_1", "Region_2") for u in us])
def diff(a, b):
    x = np.nanmean(A[:, b][:, :, sel], 1) - np.nanmean(A[:, a][:, :, sel], 1); return x[:, np.isfinite(x).all(0)].mean(1)
rng, out = np.random.default_rng(2026), []
for name, keep in (("all datasets", phase | True), ("without growth-phase series", ~phase), ("without growth-phase series and growth-state designs", ~phase & ~state)):
    a, b = np.flatnonzero((C == "Clade_1") & keep), np.flatnonzero((C == "Clade_2") & keep); e = np.exp(diff(a, b))
    q = np.exp(np.quantile([diff(rng.choice(a, len(a)), rng.choice(b, len(b))) for _ in range(10000)], [.025, .975], axis=0))
    out += [dict(datasets=name, n_clade1=len(a), n_clade2=len(b), measure=m, fold=e[j], lo=q[0, j], hi=q[1, j]) for j, m in enumerate(("Q_c", "within-unit density"))]
S = pd.DataFrame(out); print(S.round(3).to_string())
if len(sys.argv) > 3: S.to_csv(sys.argv[3], index=False)
