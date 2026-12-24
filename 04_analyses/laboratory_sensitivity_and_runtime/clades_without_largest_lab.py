"""Do the clades of Figure 6 depend on the laboratory with the most datasets?
Usage: python clades_without_largest_lab.py <Figure6_scheme2_2026-12-17 folder> <dataset_lab.csv>
Clusters the datasets without that laboratory as in Figure 6 (Euclidean distance, Ward, three clusters) and compares the result with 1,000 removals
of the same number of random datasets (seed 2026)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
F6 = Path(sys.argv[1]); S = pd.read_csv(F6 / "Figure6_Heatmap_Matrix_Ordered_scheme2.csv", index_col=0).fillna(0).sort_index().sort_index(axis=1); X = S.values
clade = pd.read_csv(F6 / "Dataset_Clade_Mapping_scheme2.txt", sep="\t").set_index("Dataset").Clade.reindex(S.index).values
lab = pd.read_csv(sys.argv[2]).set_index("Dataset").lab.reindex(S.index); big = lab.value_counts().index[0]; keep = np.where((lab != big).values)[0]
clus = lambda idx: fcluster(linkage(X[idx], "ward"), 3, "maxclust")
def main_cluster(idx):
    l = clus(idx); return [pd.Series(l[clade[idx] == c]).value_counts().index[0] for c in ("Clade_1", "Clade_2", "Clade_3")]
print("removed:", big, len(X) - len(keep)); print(pd.crosstab(clade[keep], clus(keep)))
rng = np.random.default_rng(2026); R = [main_cluster(np.sort(rng.choice(len(X), len(keep), replace=False))) for _ in range(1000)]
print("random removals in which Clades 1 and 2 share their main cluster:", np.mean([a == b for a, b, _ in R]), "| Clade 3 separate:", np.mean([c not in (a, b) for a, b, c in R]))
