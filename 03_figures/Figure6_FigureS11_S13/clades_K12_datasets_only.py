"""Dataset clades from the K-12 datasets only.

Input:  Additional file 2 (Tables S1 and S6).
Method: the scaled modularity matrix of Figure 6 (106 datasets x 152 units) is reduced to the
        datasets in which all samples are K-12 strains (column K12_strain_status = ALL, 93 datasets)
        and clustered as in Figure 6 (Euclidean distance, Ward.D2, three clusters). Clusters are matched
        to the clades by maximum overlap. The same is done for 500 random subsets of 93 datasets.
Usage:  python clades_K12_datasets_only.py Additional_file_2.xlsx
"""
import sys
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.optimize import linear_sum_assignment

x = pd.ExcelFile(sys.argv[1])
s1 = x.parse("Supp. Table S1", header=1); s6 = x.parse("Supp. Table S6", header=1)
s1 = s1[s1.Clade.astype(str).str.startswith("Clade_")].set_index("Dataset")
s6 = s6[s6.Clade.astype(str).str.startswith("Clade_") & s6.Unit.notna()]
m = s6.pivot(index="Dataset", columns="Unit", values="Scaled_value").astype(float)
clade = s1.Clade.loc[m.index]

def cluster(a, k=3):
    return fcluster(linkage(a.values, "ward"), k, "maxclust")   # scipy "ward" = R "ward.D2"

def matched(a, b):
    t = pd.crosstab(np.asarray(a), np.asarray(b)); r, c = linear_sum_assignment(-t.values)
    return int(t.values[r, c].sum()), t

n, t = matched(clade, cluster(m)); print("All datasets: %d of %d in their Figure 6 clade" % (n, len(m)))
k12 = s1.index[s1.K12_strain_status == "ALL"]; k12 = m.index[m.index.isin(k12)]
n, t = matched(clade[k12], cluster(m.loc[k12])); print("K-12 datasets only: %d of %d" % (n, len(k12))); print(t)
rng = np.random.default_rng(1); share = []
for _ in range(500):
    s = rng.choice(m.index, len(k12), replace=False)
    share.append(matched(clade[s], cluster(m.loc[s]))[0] / len(k12))
print("Random subsets of the same size: mean %.3f, 95%% range %.3f-%.3f" % (np.mean(share), *np.percentile(share, [2.5, 97.5])))
