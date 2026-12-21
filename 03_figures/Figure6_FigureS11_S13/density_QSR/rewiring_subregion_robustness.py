
"""Rewiring evidence at dataset branch (subclade) x subregion, several definitions + robustness.
Rewiring here = in one branch, a subregion's units are both tighter inside (within-unit) and more connected to the
other units of their group (IG). Only the 70 units that share a group with other units are used (an isolated unit
has no IG). Each measure is double-centred (dataset means, then unit means); block value = mean over the branch's
datasets x the subregion's units; z = value / SD of 5,000 permutations of branch labels (seed 1, same permutations
for both measures). Joint statistic = min(z_within, z_IG); one-sided p = share of permutations with min >= observed.
Methods
 A  within = log2 IM density, IG = log2 IG density (density = (|r| sum + eps) / possible pairs), eps 0.5   [primary]
 B  within = Figure 6 modularity (inactive = 0), IG = log2 IG density
 C  within = log2 IM density, IG = log2(1 + IG strength per present gene)          (S9B-style normalisation)
 D  as A, each measure first turned into a within-dataset percentile across units  (removes dataset-wide scale, e.g. mapping rate)
 E1/E2  as A with eps 0.1 / 2
 U  unit level: share of the block's units whose own branch mean is > 0 for both measures (as A), permutation p
Robustness for every block: LOO = both z stay > 0 when any one dataset of the branch is left out;
boot = share of 500 unit bootstraps (resampling units within the subregion) with both block values > 0.
Usage: python rewiring_subregion_robustness.py <New_Escherichia_coli folder> [output folder]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
base = Path(sys.argv[1]); F6 = base / "Figure6_scheme2_2026-12-17"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parent
X = pd.read_csv(F6 / "Figure6_Heatmap_Matrix_Ordered_scheme2.csv", index_col=0)
ur = pd.read_csv(F6 / "Unit_Region_Mapping_scheme2.txt", sep="\t").set_index("Unit").reindex(X.columns)
brs = pd.read_csv(F6 / "Dendrogram_branches_k16.csv").set_index("Dataset").Branch_label.reindex(X.index)
blocks = pd.read_csv(F6 / "Branch_subregion_blocks.csv")
d = pd.read_csv(base / "FigureS9B_scheme2" / "Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv")
d = d.merge(pd.read_csv(F6 / "Density_ratio_2026-12-21" / "possible_pairs_IG_CG.csv"), on=["Dataset", "Community"])
ok = d.Valid_Nodes >= 3; iso = d.Group.astype(str).str.startswith("Iso")
IG = 2 * (d.d_S_IG + d.d_U_IG); IM = d.d_S_IM + d.d_U_IM
grouped = [u for u in X.columns if not iso[d.Community == u].iloc[0]]
def cell(vals, mask):
    s = pd.Series(np.where(mask, vals, np.nan), index=d.index); d["_t"] = s
    return d.pivot(index="Dataset", columns="Community", values="_t").reindex(index=X.index, columns=grouped)
def im_dens(eps): return cell(np.log2((IM + eps) / d.Possible_IM_Edges.where(d.Possible_IM_Edges > 0)), ok & ~iso)
def ig_dens(eps): return cell(np.log2((IG + eps) / d.possible_IG.where(d.possible_IG > 0)), ok & ~iso & (d.possible_IG > 0))
ig_pg = cell(np.log2(1 + IG / d.Valid_Nodes.where(d.Valid_Nodes > 0)), ok & ~iso)
mod = X[grouped].fillna(0.0)
pct = lambda M: M.rank(axis=1, pct=True)
SUBS = sorted(ur.SubRegion.unique(), key=lambda s: [int(v) for v in s.split("_")[1].split(".")])
BR = list(dict.fromkeys(blocks.branch)); lab = brs.values
Bm = np.stack([(lab == x).astype(float) for x in BR], 1)
usub = ur.SubRegion.reindex(grouped).values
Cm = np.stack([(usub == s).astype(float) for s in SUBS], 1)
NP = 5000; rng = np.random.default_rng(1); perms = [rng.permutation(len(lab)) for _ in range(NP)]
def centre(M):
    D = M.sub(M.mean(1), axis=0); D = D.sub(D.mean(0), axis=1).values; K = ~np.isnan(D)
    return np.where(K, D, 0.0), K.astype(float)
def bval(D0, K, r, C=Cm):
    with np.errstate(invalid="ignore", divide="ignore"): return (Bm.T @ D0[r] @ C) / (Bm.T @ K[r] @ C)
def joint(MA, MB):
    A, Bb = centre(MA), centre(MB); idx = np.arange(len(lab))
    oA, oB = bval(*A, idx), bval(*Bb, idx)
    nA = np.stack([bval(*A, p) for p in perms]); nB = np.stack([bval(*Bb, p) for p in perms])
    sA, sB = nA.std(0), nB.std(0); zA, zB = oA / sA, oB / sB
    jo = np.minimum(zA, zB); jn = np.minimum(nA / sA, nB / sB)
    p = ((jn >= jo).sum(0) + 1) / (NP + 1); p[np.isnan(jo)] = np.nan
    return zA, zB, p, A, Bb
def bh(p):
    p = np.asarray(p, float); q = np.full(p.shape, np.nan); k = ~np.isnan(p); v = p[k]; o = np.argsort(v); r = np.empty_like(v)
    r[o] = np.minimum.accumulate((v[o] * len(v) / np.arange(1, len(v) + 1))[::-1])[::-1]; q[k] = np.minimum(r, 1); return q
methods = {"A": (im_dens(0.5), ig_dens(0.5)), "B": (mod, ig_dens(0.5)), "C": (im_dens(0.5), ig_pg),
           "D": (pct(im_dens(0.5)), pct(ig_dens(0.5))), "E1": (im_dens(0.1), ig_dens(0.1)), "E2": (im_dens(2), ig_dens(2))}
res = {}
for k, (MA, MB) in methods.items():
    res[k] = joint(MA, MB); print(k, "joint p<0.05:", int(np.nansum(res[k][2] < 0.05)), "| min q %.3f" % np.nanmin(bh(res[k][2].ravel())))
zA, zB, pA, (A0, AK), (B0, BK) = res["A"]
# unit-level concordance (method A): per unit, branch mean of centred values
def unit_means(D0, K, r):
    with np.errstate(invalid="ignore", divide="ignore"): return (Bm.T @ D0[r]) / (Bm.T @ K[r])
def ushare(r):
    a, b = unit_means(A0, AK, r), unit_means(B0, BK, r)
    both = ((a > 0) & (b > 0)).astype(float); valid = (~np.isnan(a) & ~np.isnan(b)).astype(float)
    with np.errstate(invalid="ignore", divide="ignore"): return (np.nan_to_num(both) @ Cm) / (valid @ Cm)
uo = ushare(np.arange(len(lab))); un = np.stack([ushare(p) for p in perms[:2000]])
up = ((un >= uo).sum(0) + 1) / (2001); up[np.isnan(uo)] = np.nan
# robustness of method A blocks
loo = np.ones_like(zA, bool)
sA = np.stack([bval(A0, AK, p) for p in perms]).std(0); sB = np.stack([bval(B0, BK, p) for p in perms]).std(0)
for i, b in enumerate(BR):
    rows = np.where(lab == b)[0]
    for r in rows:
        keep = np.setdiff1d(np.arange(len(lab)), [r]); Bk = Bm[keep]
        with np.errstate(invalid="ignore", divide="ignore"):
            a = (Bk.T @ A0[keep] @ Cm) / (Bk.T @ AK[keep] @ Cm); c = (Bk.T @ B0[keep] @ Cm) / (Bk.T @ BK[keep] @ Cm)
        loo[i] &= (a[i] > 0) & (c[i] > 0)
sidx = [np.where(Cm[:, j] == 1)[0] for j in range(len(SUBS))]; boot = np.zeros_like(zA)
for _ in range(500):
    idx = np.concatenate([rng.choice(ix, len(ix)) for ix in sidx])
    Cb = np.zeros((len(idx), len(SUBS)))
    o = 0
    for j, ix in enumerate(sidx): Cb[o:o + len(ix), j] = 1; o += len(ix)
    a = bval(A0[:, idx], AK[:, idx], np.arange(len(lab)), Cb); c = bval(B0[:, idx], BK[:, idx], np.arange(len(lab)), Cb)
    boot += (a > 0) & (c > 0)
boot /= 500
st = blocks.set_index(["branch", "subregion"]).status; zmod = blocks.set_index(["branch", "subregion"]).z
nds = pd.Series(lab).value_counts()
rows = []
for i, b in enumerate(BR):
    for j, s in enumerate(SUBS):
        r = dict(branch=b, subregion=s, n_datasets=int(nds[b]), n_grouped_units=int(Cm[:, j].sum()),
                 modularity_z_all_units=zmod.get((b, s)), modularity_status=st.get((b, s)),
                 z_within_A=zA[i, j], z_IG_A=zB[i, j])
        for k in res: r["p_" + k] = res[k][2][i, j]
        r.update(p_unit_share=up[i, j], unit_share=uo[i, j], loo_both_positive=bool(loo[i, j]), boot_both_positive=boot[i, j])
        rows.append(r)
T = pd.DataFrame(rows); T["q_A"] = bh(T.p_A.values)
pc = ["p_" + k for k in res] + ["p_unit_share"]
T["n_methods_p05"] = (T[pc] < 0.05).sum(1); T["n_methods_valid"] = T[pc].notna().sum(1)
T["robust"] = (T.p_A < 0.05) & T.loo_both_positive & (T.boot_both_positive >= 0.9) & (T.n_methods_p05 >= 5)
T.sort_values(["n_methods_p05", "p_A"], ascending=[False, True]).to_csv(out / "Rewiring_subregion_robustness.csv", index=False)
cols = ["branch", "subregion", "n_datasets", "n_grouped_units", "z_within_A", "z_IG_A"] + pc + ["q_A", "loo_both_positive", "boot_both_positive", "n_methods_p05", "modularity_z_all_units", "modularity_status"]
pd.set_option("display.width", 250)
print(T[T.n_methods_p05 >= 2].sort_values(["n_methods_p05", "p_A"], ascending=[False, True])[cols].round(3).to_string(index=False))
print("robust blocks:", int(T.robust.sum()))
