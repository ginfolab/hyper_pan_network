
"""technical and design covariates vs Figure 6 clades and modularity.
Usage: python dataset_covariates.py <New_Escherichia_coli folder> [output folder]
Inputs: Figure6_Heatmap_Matrix_Ordered_scheme2.csv (106 x 152, the clustered values; NaN = inactive -> 0 as in clustering),
Dataset_Clade_Mapping_scheme2.txt, FigureS9B_scheme2/TableS1_cladefix_sample_counts.csv (samples used, K-12 strain status, K-12 genome recall),
Dataset_features_curated.csv (mapping rate, multi-strain flag), Dataset_covariates_lab_axis.csv (lab, hand-assigned sample axis),
dataset_depth_expressed.csv (from ccfep1 Salmon readcount.txt / TPM.txt: median mapped reads per sample,
genes with median TPM >= 1, K-12 genes with median TPM >= 1).
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import linkage, fcluster
import statsmodels.api as sm
import warnings; warnings.filterwarnings("ignore")
base = Path(sys.argv[1]); F6 = base / "Figure6_scheme2_2026-12-17"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else F6 / "dataset_covariates"
rng = np.random.default_rng(2026)
X = pd.read_csv(F6 / "Figure6_Heatmap_Matrix_Ordered_scheme2.csv", index_col=0); ids = X.index
cl = pd.read_csv(F6 / "Dataset_Clade_Mapping_scheme2.txt", sep="\t").set_index("Dataset").Clade.reindex(ids)
s1 = pd.read_csv(base / "FigureS9B_scheme2" / "TableS1_cladefix_sample_counts.csv").set_index("Dataset").reindex(ids)
ft = pd.read_csv(F6 / "Dataset_features_curated.csv").set_index("Dataset").reindex(ids)
cv = pd.read_csv(F6 / "Dataset_covariates_lab_axis.csv").set_index("Dataset").reindex(ids)
dp = pd.read_csv(F6 / "dataset_covariates" / "dataset_depth_expressed.csv").set_index("Dataset").reindex(ids)
labn = cv.lab_group.value_counts()
T = pd.DataFrame({
    "Clade": cl,
    "n_samples": s1.Sample_Count,
    "median_mapped_reads": dp.median_mapped_reads,
    "mapping_rate_pct": ft.mapping,
    "n_genes_expressed": dp.n_genes_tpm1,
    "k12_genes_expressed_frac": dp.n_k12_genes_tpm1 / 3759,
    "k12_genome_recall": s1.K12_genome_coverage_Recall,
    "k12_strain": s1.K12_strain_status.fillna("Uncertain").map(lambda v: "K-12" if v == "ALL" else "non-K-12 or mixed"),
    "lab": cv.lab_group.map(lambda v: v if (v != "other" and labn[v] >= 3) else "other"),
    "design": np.where(ft.multi_strain.fillna(False).astype(bool), "strain panel", cv.axis3.fillna("unknown")),
}, index=ids)
M = X.fillna(0.0)
T["mean_modularity_profile"] = M.mean(1)            # mean Figure 6 value over the 152 units (inactive = 0)
T["active_fraction"] = X.notna().mean(1)
T.to_csv(out / "TableS_dataset_covariates.csv")
cont = ["n_samples", "median_mapped_reads", "mapping_rate_pct", "n_genes_expressed", "k12_genes_expressed_frac", "k12_genome_recall"]
logv = {"n_samples", "median_mapped_reads"}
cat = ["k12_strain", "lab", "design"]
print("covariate table:", T.shape, "| missing per column:", T.isna().sum()[T.isna().sum() > 0].to_dict())

# ---------- 1. one covariate at a time, vs clade and vs the mean modularity profile ----------
def perm_p(stat_fun, y, x, n=10000):
    o = stat_fun(y, x); c = 0
    for _ in range(n):
        c += stat_fun(rng.permutation(y), x) >= o
    return o, (c + 1) / (n + 1)
rows = []
for v in cont:
    x = np.log10(T[v]) if v in logv else T[v]; ok = x.notna()
    H = lambda y, xx: stats.kruskal(*[xx[y == g] for g in np.unique(y)]).statistic
    h, p = perm_p(H, T.Clade[ok].values, x[ok].values, 5000)
    rho, pr = stats.spearmanr(x[ok], T.mean_modularity_profile[ok])
    med = T[ok].groupby("Clade")[v].median()
    rows.append(dict(covariate=v, test_clade="Kruskal-Wallis H (permutation)", stat=h, p_clade=p, **{f"median_{k}": med.get(k) for k in ["Clade_1", "Clade_2", "Clade_3"]},
                     rho_mean_modularity=rho, p_mean_modularity=pr))
for v in cat:
    tab = pd.crosstab(T[v], T.Clade)
    C = lambda y, xx: stats.chi2_contingency(pd.crosstab(xx, y))[0]
    c2, p = perm_p(C, T.Clade.values, T[v].values, 5000)
    kw = stats.kruskal(*[T.mean_modularity_profile[T[v] == g] for g in T[v].unique()])
    rows.append(dict(covariate=v, test_clade="chi-square (permutation)", stat=c2, p_clade=p, rho_mean_modularity=np.nan, p_mean_modularity=kw.pvalue))
    tab.to_csv(out / f"crosstab_clade_{v}.csv")
U = pd.DataFrame(rows); U.to_csv(out / "covariates_univariate.csv", index=False)
print("\n== one covariate at a time"); print(U.round(4).to_string(index=False))

# ---------- design matrix ----------
Zc = pd.DataFrame({v: (np.log10(T[v]) if v in logv else T[v]) for v in cont})
Zc = Zc.fillna(Zc.median()); Zc = (Zc - Zc.mean()) / Zc.std()
Zd = pd.get_dummies(T[cat], drop_first=True).astype(float)
Z = pd.concat([Zc, Zd], axis=1); groups = {v: [v] for v in cont}
for v in cat: groups[v] = [c for c in Zd.columns if c.startswith(v + "_")]
Z1 = sm.add_constant(Z)

# ---------- 2. mean modularity profile ~ all covariates (OLS) ----------
y = T.mean_modularity_profile.values
fit = sm.OLS(y, Z1).fit(); r2 = fit.rsquared
null = np.array([sm.OLS(rng.permutation(y), Z1).fit().rsquared for _ in range(2000)])
print("\n== mean modularity profile ~ covariates: R2 %.3f (adj %.3f), permutation p %.4f" % (r2, fit.rsquared_adj, (np.sum(null >= r2) + 1) / 2001))
part = []
for g, cols in groups.items():
    red = sm.OLS(y, sm.add_constant(Z.drop(columns=cols))).fit()
    F = ((red.ssr - fit.ssr) / len(cols)) / (fit.ssr / fit.df_resid)
    part.append(dict(covariate=g, partial_R2=(red.ssr - fit.ssr) / red.ssr, F=F, p=stats.f.sf(F, len(cols), fit.df_resid)))
P = pd.DataFrame(part); P.to_csv(out / "covariates_meanmodularity_OLS.csv", index=False); print(P.round(4).to_string(index=False))

# ---------- 3. clade ~ all covariates (multinomial logit) and Clade 3 vs rest ----------
yc = T.Clade.map({"Clade_1": 0, "Clade_2": 1, "Clade_3": 2}).values
try:
    mn = sm.MNLogit(yc, Z1).fit(disp=0, maxiter=500, method="bfgs")
    print("\n== clade ~ covariates (multinomial logit): McFadden pseudo-R2 %.3f, LR p %.2g" % (mn.prsquared, mn.llr_pvalue))
except Exception as ex:
    print("multinomial failed:", ex)
y3 = (yc == 2).astype(int)
lg = sm.Logit(y3, Z1).fit(disp=0, maxiter=500, method="bfgs")
print("== Clade 3 vs rest (logit): pseudo-R2 %.3f; covariates with p < 0.05:" % lg.prsquared)
print(pd.DataFrame({"coef": lg.params, "p": lg.pvalues})[lg.pvalues < 0.05].round(4).to_string())

# ---------- 4. variance of the modularity profile explained by the covariates; residual re-clustering ----------
Mc = M - M.mean(0)
B_, *_ = np.linalg.lstsq(Z1.values, Mc.values, rcond=None)
fitted = Z1.values @ B_; R = Mc.values - fitted
r2m = 1 - (R ** 2).sum() / (Mc.values ** 2).sum()
nullm = []
for _ in range(1000):
    Zp = Z1.values[rng.permutation(len(Z1))]
    Bp, *_ = np.linalg.lstsq(Zp, Mc.values, rcond=None); Rp = Mc.values - Zp @ Bp
    nullm.append(1 - (Rp ** 2).sum() / (Mc.values ** 2).sum())
nullm = np.array(nullm)
print("\n== modularity profile (106 x 152): covariates explain %.1f%% of the variance (permutation mean %.1f%%, 95th %.1f%%, p %.4f); %.1f%% remains"
      % (100 * r2m, 100 * nullm.mean(), 100 * np.percentile(nullm, 95), (np.sum(nullm >= r2m) + 1) / 1001, 100 * (1 - r2m)))
# by covariate block
for nm, cols in [("technical (samples, depth, mapping, expressed genes, K-12 recall, K-12 strain)", cont + groups["k12_strain"]), ("lab", groups["lab"]), ("design", groups["design"])]:
    Zr = sm.add_constant(Z.drop(columns=cols)).values; Br, *_ = np.linalg.lstsq(Zr, Mc.values, rcond=None)
    print("   unique share of %s: %.1f%%" % (nm, 100 * (((Mc.values - Zr @ Br) ** 2).sum() - (R ** 2).sum()) / (Mc.values ** 2).sum()))
def ari(a, b):
    from math import comb
    t = pd.crosstab(a, b).values; s = sum(comb(int(n), 2) for n in t.ravel())
    sa = sum(comb(int(n), 2) for n in t.sum(1)); sb = sum(comb(int(n), 2) for n in t.sum(0)); tot = comb(int(t.sum()), 2)
    e = sa * sb / tot; return (s - e) / ((sa + sb) / 2 - e)
orig = fcluster(linkage(M.values, "ward"), 3, "maxclust")
print("\ncheck: Ward on the Figure 6 matrix reproduces the clades, ARI %.3f" % ari(orig, T.Clade.values))
res = fcluster(linkage(R + M.mean(0).values, "ward"), 3, "maxclust")
ct = pd.crosstab(T.Clade, pd.Series(res, index=ids, name="residual_cluster"))
print("residual clustering vs clades: ARI %.3f" % ari(res, T.Clade.values)); print(ct)
stab = pd.read_csv(F6 / "Bootstrap_2026-12-19" / "Figure6_clade_stability_per_dataset.csv") if (F6 / "Bootstrap_2026-12-19" / "Figure6_clade_stability_per_dataset.csv").exists() else None
pd.DataFrame({"Clade": T.Clade, "residual_cluster": res}).to_csv(out / "covariates_residual_clusters.csv")
pd.DataFrame({"R2_profile": [r2m], "perm_mean": [nullm.mean()], "perm_95": [np.percentile(nullm, 95)], "ARI_residual_vs_clade": [ari(res, T.Clade.values)]}).to_csv(out / "covariates_profile_variance.csv", index=False)
