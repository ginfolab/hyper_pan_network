"""Stability of the clades, subregions and regions of Figure 6 under resampling, and undetected modules as missing values (Figure S12).
Usage:  python clade_resampling.py <New_Escherichia_coli folder> [output folder]
Inputs under the New_Escherichia_coli folder: Figure6_scheme2_2026-12-17/ with Figure6_Heatmap_Matrix_Ordered_scheme2.csv, Dataset_Clade_Mapping_scheme2.txt
  and Unit_Region_Mapping_scheme2.txt (Figure6.R) and Dendrogram_branches_k16.csv (dataset tree cut at k = 16);
  FigureS9B_scheme2/inputs/units_666_genes.csv and FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv (FigureS9B_edge_counts.R);
  tpm_unit_summary.npz (block_four_step_check.py; share of the genes of each unit detected in each dataset), in the output folder or in the Figure 6 folder.
Outputs: FigureS12_datasets.csv and FigureS12_subclades.csv (drawn by FigureS12.py), Unit_subregion_stability.csv, Clade_number_PAC.csv, Cell_classes_by_clade.csv,
  Clades_undetected_as_missing.csv.
Every resample is clustered as in Figure 6 (Euclidean distance, Ward) and its clusters are matched to those of Figure 6 by maximum overlap (Hungarian algorithm).
Seed 2026; 1,000 resamples (300 per number of clusters for the PAC)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import squareform
from sklearn.metrics import adjusted_rand_score as ari
base = Path(sys.argv[1]); F6 = base / "Figure6_scheme2_2026-12-17"; out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("."); out.mkdir(parents=True, exist_ok=True)
fig6 = pd.read_csv(F6 / "Figure6_Heatmap_Matrix_Ordered_scheme2.csv", index_col=0).fillna(0); S = fig6.sort_index().sort_index(axis=1); X = S.values
clade = pd.read_csv(F6 / "Dataset_Clade_Mapping_scheme2.txt", sep="\t").set_index("Dataset").Clade.reindex(S.index).values
region = pd.read_csv(F6 / "Unit_Region_Mapping_scheme2.txt", sep="\t").set_index("Unit").reindex(S.columns)
branch = pd.read_csv(F6 / "Dendrogram_branches_k16.csv").set_index("Dataset").Branch_label.reindex(S.index).values
clus = lambda M, k: fcluster(linkage(M, "ward"), k, "maxclust")
ref_r, tree_c = clus(X, 3), linkage(X.T, "ward"); ref_c, ref_R = fcluster(tree_c, 10, "maxclust"), fcluster(tree_c, 3, "maxclust")
assert ari(clade, ref_r) == 1 and ari(region.SubRegion, ref_c) == 1 and ari(region.Region, ref_R) == 1
def match(ref, lab):
    ur, ul = np.unique(ref), np.unique(lab); C = np.array([[np.sum((ref == a) & (lab == b)) for b in ul] for a in ur])
    i, j = linear_sum_assignment(-C); m = {ul[q]: ur[p] for p, q in zip(i, j)}
    return np.array([m.get(x, -1) for x in lab])
rng = np.random.default_rng(2026); B = 1000; nR, nC = X.shape
# clades: bootstrap of the units, then random 80% of the datasets
boot = np.zeros(nR); together = np.zeros((nR, nR)); sub = np.zeros(nR); seen = np.zeros(nR)
for _ in range(B):
    lab = clus(X[:, rng.integers(0, nC, nC)], 3); boot += match(ref_r, lab) == ref_r; together += lab[:, None] == lab[None, :]
for _ in range(B):
    r = np.sort(rng.choice(nR, int(round(0.8 * nR)), replace=False)); lab = clus(X[r], 3); sub[r] += match(ref_r[r], lab) == ref_r[r]; seen[r] += 1
boot /= B; sub /= seen; together /= B
# subregions and regions: bootstrap of the datasets, then random 80% of the units
cb = np.zeros(nC); Rb = np.zeros(nC); cs = np.zeros(nC); Rs = np.zeros(nC); seen = np.zeros(nC)
for _ in range(B):
    Z = linkage(X[rng.integers(0, nR, nR)].T, "ward"); cb += match(ref_c, fcluster(Z, 10, "maxclust")) == ref_c; Rb += match(ref_R, fcluster(Z, 3, "maxclust")) == ref_R
for _ in range(B):
    c = np.sort(rng.choice(nC, int(round(0.8 * nC)), replace=False)); Z = linkage(X[:, c].T, "ward"); seen[c] += 1
    cs[c] += match(ref_c[c], fcluster(Z, 10, "maxclust")) == ref_c[c]; Rs[c] += match(ref_R[c], fcluster(Z, 3, "maxclust")) == ref_R[c]
# proportion of ambiguous clustering (consensus between 0.1 and 0.9) over the number of clusters
def pac(M, ks, runs=300):
    res, n = {}, len(M)
    for k in ks:
        same, both = np.zeros((n, n)), np.zeros((n, n))
        for _ in range(runs):
            r = np.sort(rng.choice(n, int(round(0.8 * n)), replace=False)); lab = clus(M[r], k); same[np.ix_(r, r)] += lab[:, None] == lab[None, :]; both[np.ix_(r, r)] += 1
        c = (same / np.maximum(both, 1))[np.triu_indices(n, 1)]; res[k] = np.mean((c > 0.1) & (c < 0.9))
    return res
P = [(kind, k, v) for kind, M, ks in (("datasets", X, range(2, 8)), ("units", X.T, range(3, 15))) for k, v in pac(M, ks).items()]
pd.DataFrame(P, columns=["clustered", "k", "PAC"]).round(4).to_csv(out / "Clade_number_PAC.csv", index=False)
D = pd.DataFrame({"Dataset": S.index, "Clade": clade, "Branch": branch, "stability_bootstrap_units": boot.round(3), "stability_subsample_datasets": sub.round(3)}).set_index("Dataset").loc[fig6.index].reset_index()
D.to_csv(out / "FigureS12_datasets.csv", index=False)
NAME = {"C3-i": "C3-i mixed, low yield", "C3-ii (non-standard libraries)": "C3-ii rich or +aa medium", "C2-i (diverse/clinical strains, older)": "C2-i strain sets", "C2-ii (starvation/stationary-rich)": "C2-ii mixed designs",
        "C2-iii (miniBac-seq lab)": "C2-iii M63 minimal", "C2-iv (growth-condition compendia; CRP/flagella high)": "C2-iv carbon/growth series", "C1-singleton": "C1 unassigned", "C1-nucleoid/supercoiling": "C1 LB mutant series",
        "C1-ALE (evolved strains; Fur/ModE high)": "C1 M9 ALE / knockouts", "C1-single-perturbation compendia (ppGpp/ribosome high)": "C1 perturbation series", "C1-antimicrobial/anaerobic": "C1 M9 mixed designs"}
rows = []
for b in dict.fromkeys(D.Branch):
    m = np.where(branch == b)[0]; n = len(m); T = together[np.ix_(m, m)]
    rows.append((NAME[b], clade[m[0]], n, boot[m].mean(), sub[m].mean(), (T.sum() - n) / (n * (n - 1))))
pd.DataFrame(rows, columns=["subclade", "clade", "n", "mean_stability_bootstrap", "mean_stability_subsample", "together_bootstrap"]).round(5).to_csv(out / "FigureS12_subclades.csv", index=False)
pd.DataFrame({"Unit": S.columns, "SubRegion": region.SubRegion.values, "subregion_bootstrap": cb / B, "subregion_subsample": cs / seen, "region_bootstrap": Rb / B, "region_subsample": Rs / seen}).round(3).to_csv(out / "Unit_subregion_stability.csv", index=False)
print("mean share of resamples in the Figure 6 clade (units, datasets):", {c: (round(boot[clade == c].mean(), 2), round(sub[clade == c].mean(), 2)) for c in np.unique(clade)})
# why a unit is not cohesive in a dataset; reclustering with undetected units as missing values (pairwise-complete distance)
n = pd.read_csv(base / "FigureS9B_scheme2/inputs/units_666_genes.csv").set_index("unit").n.reindex(S.columns)
raw = pd.read_csv(base / "FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv", usecols=["Dataset", "Community", "Modularity", "Valid_Nodes"])
Q, V = (raw.pivot(index="Dataset", columns="Community", values=v).reindex_like(S).values for v in ("Modularity", "Valid_Nodes"))
npz = next(p for p in (out / "tpm_unit_summary.npz", F6 / "tpm_unit_summary.npz") if p.exists()); det = np.load(npz, allow_pickle=True)
genes = (pd.DataFrame(det["det"], index=fig6.index, columns=fig6.columns).reindex_like(S) * n).round().values
kind = np.select([Q > 0, np.nan_to_num(V) >= 3, genes >= 3], ["cohesive", "Qc <= 0", "< 3 genes in the network, genes detected"], "< 3 genes detected")
pd.crosstab(pd.Series(np.repeat(clade, nC), name="Clade"), kind.ravel(), normalize="index").round(4).to_csv(out / "Cell_classes_by_clade.csv")
Y = X.copy(); Y[genes < 3] = np.nan; ok = ~np.isnan(Y); dist = np.zeros((nR, nR))
for i in range(nR):
    for j in range(i + 1, nR):
        m = ok[i] & ok[j]; dist[i, j] = dist[j, i] = np.sqrt(((Y[i, m] - Y[j, m]) ** 2).sum() * nC / m.sum())
new = match(ref_r, clus(squareform(dist, checks=False), 3)); name = dict(zip(ref_r, clade)); T = pd.crosstab(pd.Series(clade, name="Figure 6"), pd.Series([name[x] for x in new], name="undetected units missing"))
T.to_csv(out / "Clades_undetected_as_missing.csv"); print(T)
