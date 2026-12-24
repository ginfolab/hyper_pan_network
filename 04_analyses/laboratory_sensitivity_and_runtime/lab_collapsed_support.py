# sensitivity of the core network to series from the same laboratory.
# Pair support U = number of datasets in which two genes share an AP cluster (q = 0.5);
# lab support = number of distinct laboratories with at least one such dataset.
import sys, numpy as np, pandas as pd
from pathlib import Path
# Usage: python lab_collapsed_support.py <New_Escherichia_coli folder> <Dataset_covariates_lab_axis.csv> [output folder]
root = Path(sys.argv[1])
here = Path(sys.argv[3]) if len(sys.argv) > 3 else Path.cwd()
here.mkdir(parents=True, exist_ok=True)
ap = pd.read_csv(root / "PCC/APcluster_info/AP_info_all_0.5.txt", sep="\t")
ap["ds"] = ap.batch_cluster.str.rsplit("_", n=1).str[0]
cv = pd.read_csv(sys.argv[2])
def labname(r):
    if r.lab_group != "other": return r.lab_group
    if isinstance(r.lab_GEO, str) and r.lab_GEO.strip(): return r.institute + " | " + r.lab_GEO.strip()
    return r.institute
cv["lab"] = cv.apply(labname, axis=1)
lab = dict(zip(cv.Dataset, cv.lab))
assert set(ap.ds) == set(lab), (set(ap.ds) ^ set(lab))
units = pd.read_csv(root / "FigureS9B_scheme2/inputs/units_666_genes.csv")
ugenes = {u: g.split(";") for u, g in zip(units.unit, units.genes)}
genes = sorted(ap.ID.unique())  # all genes: reproduces the published U >= 15 core (9,764 pairs, 2,604 genes)
gi = {g: i for i, g in enumerate(genes)}; N = len(genes)
ds_pairs = {}
for ds, sub in ap.groupby("ds"):
    keys = []
    for _, cl in sub.groupby("batch_cluster"):
        idx = np.sort(np.fromiter((gi[g] for g in cl.ID), int))
        if len(idx) < 2: continue
        a, b = np.triu_indices(len(idx), 1)
        keys.append(idx[a].astype(np.int64) * N + idx[b])
    ds_pairs[ds] = np.unique(np.concatenate(keys)) if keys else np.array([], np.int64)
def support(dss):
    k, c = np.unique(np.concatenate([ds_pairs[d] for d in dss]), return_counts=True)
    return pd.Series(c, index=k)
U = support(list(ds_pairs))
labs = sorted(set(lab.values()))
lab_pairs = [np.unique(np.concatenate([ds_pairs[d] for d in ds_pairs if lab[d] == L])) for L in labs]
k, c = np.unique(np.concatenate(lab_pairs), return_counts=True)
LU = pd.Series(c, index=k).reindex(U.index, fill_value=0)
sbrg = [d for d in ds_pairs if lab[d] == "UCSD SBRG (Palsson)"]
U_noS = support([d for d in ds_pairs if d not in sbrg]).reindex(U.index, fill_value=0)
core = U.index[U >= 15]
out = []
def add(k, v): out.append((k, v)); print(k, v)
add("datasets", len(ds_pairs)); add("laboratories", len(labs))
vc = pd.Series(lab).value_counts()
add("labs with 1 dataset", int((vc == 1).sum())); add("labs with >=3 datasets", int((vc >= 3).sum()))
add("largest lab datasets", f"{vc.index[0]}: {vc.iloc[0]}")
add("core edges U>=15", len(core)); add("core genes", len(np.unique(np.concatenate([core.values // N, core.values % N]))))
rU = U[core].rank(); rL = LU[core].rank()
add("Spearman U vs lab support (core edges)", round(np.corrcoef(rU, rL)[0, 1], 3))
add("core edges supported by >=5 labs", round(float((LU[core] >= 5).mean()), 4))
# lab threshold giving the closest number of edges to the core network
best = min(range(2, 40), key=lambda L: abs(int((LU >= L).sum()) - len(core)))
labset = set(LU.index[LU >= best]); coreset = set(core)
add("matched lab threshold", best); add("edges at matched lab threshold", len(labset))
add("Jaccard core vs lab-collapsed", round(len(coreset & labset) / len(coreset | labset), 3))
add("share of core edges kept", round(len(coreset & labset) / len(coreset), 4))
# leave the largest lab out, threshold scaled to the remaining datasets
thr = 15 * (len(ds_pairs) - len(sbrg)) / len(ds_pairs)
noS = set(U_noS.index[U_noS >= round(thr)])
add("SBRG-out threshold", round(thr)); add("SBRG-out share of core edges kept", round(len(coreset & noS) / len(coreset), 4))
add("SBRG-out Jaccard", round(len(coreset & noS) / len(coreset | noS), 3))
# per unit: share of the unit's internal core edges kept under each variant
rows = []
for u, gs in ugenes.items():
    idx = sorted(gi[g] for g in gs)
    if len(idx) < 2: continue
    a, b = np.triu_indices(len(idx), 1)
    kk = np.array(idx)[a].astype(np.int64) * N + np.array(idx)[b]
    inner = [x for x in kk if x in coreset]
    if not inner: continue
    rows.append((u, len(idx), len(inner), np.mean([x in labset for x in inner]), np.mean([x in noS for x in inner])))
pu = pd.DataFrame(rows, columns=["unit", "n_genes", "core_edges", "kept_lab_collapsed", "kept_SBRG_out"])
pu.to_csv(here / "unit_edges_kept_lab_sensitivity.csv", index=False)
add("units with internal core edges", len(pu))
for col in ["kept_lab_collapsed", "kept_SBRG_out"]:
    add(f"{col}: median share per unit", round(pu[col].median(), 3))
    add(f"{col}: units keeping >=80%", f"{int((pu[col] >= 0.8).sum())} / {len(pu)}")
pd.DataFrame(out, columns=["measure", "value"]).to_csv(here / "lab_sensitivity_summary.csv", index=False)
pd.Series(lab).rename("lab").rename_axis("Dataset").to_csv(here / "dataset_lab.csv")
# reference: drop 19 random datasets (as many as the largest lab), same threshold, 5,000 draws; only the core edges are needed
names = list(ds_pairs); has = np.array([np.isin(core.values, ds_pairs[d]) for d in names], np.int16); total = has.sum(0)
rng = np.random.default_rng(2026)
ref = np.array([((total - has[rng.choice(len(names), len(sbrg), replace=False)].sum(0)) >= round(thr)).mean() for _ in range(5000)])
extra = [("random 19-dataset drop: share of core edges kept, mean", round(ref.mean(), 4)),
         ("random 19-dataset drop: 2.5-97.5%", f"{np.quantile(ref, .025):.4f}-{np.quantile(ref, .975):.4f}"),
         ("SBRG-out percentile among random drops", round(float((ref <= len(coreset & noS) / len(coreset)).mean()), 3))]
for k, v in extra: print(k, v)
pd.DataFrame(out + extra, columns=["measure", "value"]).to_csv(here / "lab_sensitivity_summary.csv", index=False)
