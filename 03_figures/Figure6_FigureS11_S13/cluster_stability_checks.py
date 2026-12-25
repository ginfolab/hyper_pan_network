"""How much of the structure of Figure 6 is reproduced under resampling, and the growth-medium result without subregions or subclades.
Usage:  python cluster_stability_checks.py <New_Escherichia_coli folder> <Additional file 2, .xlsx> [output folder]
Inputs: Figure6_scheme2_2026-12-17/ with Figure6_Heatmap_Matrix_Ordered_scheme2.csv, Dataset_Clade_Mapping_scheme2.txt, Unit_Region_Mapping_scheme2.txt (Figure6.R)
        and Dendrogram_branches_k16.csv (dataset tree cut at k = 16); Additional file 2 (Tables S1 and S5).
1. Number of clades: adjusted Rand index between the groups of all data and those of 1,000 bootstraps of the units and 1,000 subsets of 80% of the datasets.
2. Subclades and subregions as clusters: Jaccard similarity to the best-matching cluster of each bootstrap (units for subclades, datasets for subregions),
   against data without structure (every column permuted); share of bootstraps in which two datasets fall in the same clade.
3. Growth medium: units chosen by gene function (at least half of the genes have a TIGR role in amino-acid, purine or pyrimidine biosynthesis);
   share of these units that is cohesive (Q_c > 0) in datasets grown in minimal and in rich medium, relative to the other units of the same datasets.
Outputs: number_of_clades.csv, subclade_subregion_jaccard.csv, medium_units_by_function.csv. Seed 2026."""
import re, sys
from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.stats import mannwhitneyu
from sklearn.metrics import adjusted_rand_score as ari
base = Path(sys.argv[1]) / "Figure6_scheme2_2026-12-17"; book = sys.argv[2]; out = Path(sys.argv[3]) if len(sys.argv) > 3 else Path("."); out.mkdir(parents=True, exist_ok=True)
heat = pd.read_csv(base / "Figure6_Heatmap_Matrix_Ordered_scheme2.csv", index_col=0).sort_index().sort_index(axis=1); X = heat.fillna(0).values; nD, nU = X.shape
clade = pd.read_csv(base / "Dataset_Clade_Mapping_scheme2.txt", sep="\t").set_index("Dataset").Clade.reindex(heat.index).values
sub = pd.read_csv(base / "Unit_Region_Mapping_scheme2.txt", sep="\t").set_index("Unit").SubRegion.reindex(heat.columns).values
branch = pd.read_csv(base / "Dendrogram_branches_k16.csv").set_index("Dataset").Branch_label.reindex(heat.index).values
clusters = lambda M, k: fcluster(linkage(M, "ward"), k, "maxclust")
rng = np.random.default_rng(2026); B = 1000

# 1. number of clades
rows = []
for k in range(2, 7):
    ref = clusters(X, k)
    boot = np.array([ari(ref, clusters(X[:, rng.integers(0, nU, nU)], k)) for _ in range(B)]); part = []
    for _ in range(B):
        r = np.sort(rng.choice(nD, int(round(0.8 * nD)), replace=False)); part.append(ari(ref[r], clusters(X[r], k)))
    part = np.array(part); rows.append((k, np.median(boot), np.mean(boot > 0.8), np.median(part), np.mean(part > 0.8)))
N = pd.DataFrame(rows, columns=["clades", "ARI_bootstrap_units", "share_above_0.8_bootstrap", "ARI_80pct_datasets", "share_above_0.8_80pct"]).round(3)
N.to_csv(out / "number_of_clades.csv", index=False); print(N.to_string(index=False))
print("two groups:", pd.crosstab(clusters(X, 2), clade).to_dict("list"))

# 2. subclades and subregions as clusters
def jaccard(M, names, k, runs):
    """mean Jaccard similarity of each named group of rows to the best-matching cluster over bootstraps of the columns"""
    G = {g: names == g for g in dict.fromkeys(names)}; J = {g: 0.0 for g in G}
    for _ in range(runs):
        lab = clusters(M[:, rng.integers(0, M.shape[1], M.shape[1])], k); C = np.array([lab == u for u in np.unique(lab)])
        for g, v in G.items(): J[g] += ((C & v).sum(1) / (C | v).sum(1)).max() / runs
    return pd.Series(J)
def no_structure(M, k, matrices=10, runs=100):
    J = []
    for _ in range(matrices):
        P = np.column_stack([rng.permutation(c) for c in M.T]); J += list(jaccard(P, clusters(P, k), k, runs))
    return np.mean(J)
T = []
for what, M, names, k in (("subclade", X, branch, 16), ("subregion", X.T, sub, 10)):
    j, e = jaccard(M, names, k, B), no_structure(M, k); T += [(what, g, int((names == g).sum()), v, e) for g, v in j.sort_index().items()]
T = pd.DataFrame(T, columns=["type", "group", "n", "jaccard", "no_structure"]).round(3); T.to_csv(out / "subclade_subregion_jaccard.csv", index=False); print(T.to_string(index=False))
same = np.zeros((nD, nD))
for _ in range(B):
    lab = clusters(X[:, rng.integers(0, nU, nU)], 3); same += (lab[:, None] == lab[None, :]) / B
a, b = np.triu_indices(nD, 1)
for c in sorted(set(clade)):
    m = (clade[a] == c) & (clade[b] == c); s = branch[a] == branch[b]
    print(c, "two datasets in the same clade: same subclade %.2f, different subclades %.2f" % (same[a, b][m & s].mean(), same[a, b][m & ~s].mean()))

# 3. growth medium, units chosen by gene function
S1 = pd.read_excel(book, sheet_name="Supp. Table S1", header=1).drop_duplicates("Dataset").set_index("Dataset").reindex(heat.index); S5 = pd.read_excel(book, sheet_name="Supp. Table S5", header=1)
S5["unit"] = S5.Submodule.where(S5.Submodule.isin(heat.columns), S5.Module); S5 = S5[S5.unit.isin(heat.columns)]
role = S5.tigr_anno.map(lambda s: any(re.fullmatch(r"tigr_(1\.\d+|2\.3|2\.4)", x.strip()) for x in str(s).split(";")))
share = role.groupby(S5.unit).mean().reindex(heat.columns); cohesive = heat.gt(0); medium = S1.Medium_class; lab = S1.Lab_group; big = lab[lab != "other"].value_counts().index[0]
R = []
for cut in (0.5, 1 / 3, 2 / 3):
    units = share.index[share >= cut]
    if cut == 0.5: print(len(units), "units:", ", ".join(units))
    x = cohesive[units].mean(axis=1); other = cohesive[cohesive.columns.difference(units)].mean(axis=1); rel = x - other
    for scope, keep in (("all datasets", lab.notna()), ("without the largest laboratory", lab != big), ("Clades 1 and 2", pd.Series(clade != "Clade_3", heat.index))):
        m, r = keep & (medium == "MIN"), keep & (medium == "RICH"); k = m | r
        Z = pd.DataFrame({"const": 1.0, "minimal": m[k].astype(float), "log_n": np.log10(S1.Sample_Count[k].astype(float)), "mapping": S1.Median_mapping_rate_pct[k].astype(float), "other": other[k]})
        if (lab[k] == big).any(): Z["largest_lab"] = (lab[k] == big).astype(float)
        f = sm.OLS(x[k], Z).fit()
        R.append((round(cut, 2), len(units), scope, m.sum(), r.sum(), x[m].median(), x[r].median(), mannwhitneyu(x[m], x[r]).pvalue, rel[m].median(), rel[r].median(), mannwhitneyu(rel[m], rel[r]).pvalue, f.params["minimal"], f.pvalues["minimal"]))
R = pd.DataFrame(R, columns="cutoff units scope n_minimal n_rich share_minimal share_rich p relative_minimal relative_rich p_relative adjusted p_adjusted".split())
R.to_csv(out / "medium_units_by_function.csv", index=False, float_format="%.4g"); print(R.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
