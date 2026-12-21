
"""Rewiring with same-subregion links.
Hypothesis: in one dataset branch (subclade), a subregion's units are tighter inside AND more connected to the
other units of the same subregion. All 152 units (every unit has a subregion).
Per dataset x unit (edges of the top-5 % network, |r| weights, from FigureS9B_scheme2/edge_cache; table
subregion_edges_per_unit.csv, made by an R cell; IM sums equal the S9B table to 5e-13):
  within density = (IM + eps) / (n(n-1)/2);  SR density = (edges to genes of the other units of the same subregion + eps) / (n x their present genes)
  OSR density = same for units of other subregions (152-unit genes only); n = unit genes present (>= 3).
Statistic as the block figure: double-centring, block mean, z from 5,000 permutations of branch labels (seed 1).
Joint = min(z_within, z_SR), one-sided permutation p; BH over blocks.
Methods: A log densities eps 0.5 [primary]; B within = Figure 6 modularity; C per-gene strength log2(1 + sum / n);
D within-dataset percentiles; E1/E2 eps 0.1 / 2; U unit-level share of units with both > 0.
Specificity: z of log2(SR density / OSR density); variation-adjusted joint test (residuals on V, both centred).
Robustness: leave-one-dataset-out (both > 0), 500 unit bootstraps within subregion (share with both > 0).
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
e = pd.read_csv(out / "subregion_edges_per_unit.csv")
lng = pd.read_csv(F6 / "Variation_2026-12-18" / "Module_variation_matrix_long.csv")
V = lng.pivot_table(index="Dataset", columns="Unit", values="log2_rel_variation", aggfunc="first").reindex(index=X.index, columns=X.columns)
ok = e.n_present >= 3
def cell(v, m):
    e["_t"] = np.where(m, v, np.nan); return e.pivot(index="Dataset", columns="Community", values="_t").reindex(index=X.index, columns=X.columns)
lg = lambda w, p, eps: np.log2((e[w] + eps) / e[p].where(e[p] > 0))
within = lambda eps: cell(lg("IM_w", "possible_IM", eps), ok)
sr = lambda eps: cell(lg("SR_w", "possible_SR", eps), ok & (e.possible_SR > 0))
osr = cell(lg("OSR_w", "possible_OSR", 0.5), ok & (e.possible_OSR > 0))
pg = lambda w: cell(np.log2(1 + e[w] / e.n_present.where(e.n_present > 0)), ok)
pct = lambda M: M.rank(axis=1, pct=True)
SUBS = sorted(ur.SubRegion.unique(), key=lambda s: [int(v) for v in s.split("_")[1].split(".")])
BR = list(dict.fromkeys(blocks.branch)); lab = brs.values
Bm = np.stack([(lab == x).astype(float) for x in BR], 1); Cm = np.stack([(ur.SubRegion.values == s).astype(float) for s in SUBS], 1)
NP = 5000; rng = np.random.default_rng(1); perms = [rng.permutation(len(lab)) for _ in range(NP)]; idx0 = np.arange(len(lab))
def centre(M):
    D = M.sub(M.mean(1), axis=0); D = D.sub(D.mean(0), axis=1).values; K = ~np.isnan(D); return np.where(K, D, 0.0), K.astype(float)
def bval(D0, K, r, C=Cm, Bx=Bm):
    with np.errstate(invalid="ignore", divide="ignore"): return (Bx.T @ D0[r] @ C) / (Bx.T @ K[r] @ C)
def ztab(P):
    o = bval(*P, idx0); n = np.stack([bval(*P, p) for p in perms]); return o, n, n.std(0)
def joint(MA, MB):
    A, Bb = centre(MA), centre(MB); oA, nA, sA = ztab(A); oB, nB, sB = ztab(Bb)
    jo = np.minimum(oA / sA, oB / sB); jn = np.minimum(nA / sA, nB / sB)
    p = ((jn >= jo).sum(0) + 1) / (NP + 1); p[np.isnan(jo)] = np.nan
    return oA / sA, oB / sB, p, A, Bb, sA, sB
def bh(p):
    p = np.asarray(p, float); q = np.full(p.shape, np.nan); k = ~np.isnan(p); v = p[k]; o = np.argsort(v); r = np.empty_like(v)
    r[o] = np.minimum.accumulate((v[o] * len(v) / np.arange(1, len(v) + 1))[::-1])[::-1]; q[k] = np.minimum(r, 1); return q
meth = {"A": (within(0.5), sr(0.5)), "B": (X.fillna(0.0), sr(0.5)), "C": (pg("IM_w"), pg("SR_w")),
        "D": (pct(within(0.5)), pct(sr(0.5))), "E1": (within(0.1), sr(0.1)), "E2": (within(2), sr(2))}
res = {k: joint(*v) for k, v in meth.items()}
for k in res: print(k, "joint p<0.05: %d | min q %.3f" % (np.nansum(res[k][2] < 0.05), np.nanmin(bh(res[k][2].ravel()))))
zA, zB, pA, (A0, AK), (B0, BK), sA, sB = res["A"]
def umean(D0, K, r):
    with np.errstate(invalid="ignore", divide="ignore"): return (Bm.T @ D0[r]) / (Bm.T @ K[r])
def ushare(r):
    a, b = umean(A0, AK, r), umean(B0, BK, r); both = ((a > 0) & (b > 0)).astype(float); val = (~np.isnan(a) & ~np.isnan(b)).astype(float)
    with np.errstate(invalid="ignore", divide="ignore"): return (both @ Cm) / (val @ Cm)
uo = ushare(idx0); un = np.stack([ushare(p) for p in perms[:2000]]); up = ((un >= uo).sum(0) + 1) / 2001
loo = np.ones_like(zA, bool)
for i, b in enumerate(BR):
    for r in np.where(lab == b)[0]:
        keep = np.setdiff1d(idx0, [r]); a = bval(A0[keep], AK[keep], np.arange(len(keep)), Bx=Bm[keep]); c = bval(B0[keep], BK[keep], np.arange(len(keep)), Bx=Bm[keep])
        loo[i] &= (a[i] > 0) & (c[i] > 0)
sidx = [np.where(Cm[:, j] == 1)[0] for j in range(len(SUBS))]; boot = np.zeros_like(zA)
for _ in range(500):
    ix = np.concatenate([rng.choice(s, len(s)) for s in sidx]); Cb = np.zeros((len(ix), len(SUBS))); o = 0
    for j, s in enumerate(sidx): Cb[o:o + len(s), j] = 1; o += len(s)
    boot += (bval(A0[:, ix], AK[:, ix], idx0, Cb) > 0) & (bval(B0[:, ix], BK[:, ix], idx0, Cb) > 0)
boot /= 500
P = centre(sr(0.5) - osr); oR, nR, sR = ztab(P); zR = oR / sR; pR = (np.abs(nR) >= np.abs(oR)).mean(0) * NP / (NP + 1) + 1 / (NP + 1)
def resid(M):
    Dm = M.sub(M.mean(1), axis=0); Dm = Dm.sub(Dm.mean(0), axis=1); Vv = V.sub(V.mean(1), axis=0); Vv = Vv.sub(Vv.mean(0), axis=1)
    k = (Dm.notna() & Vv.notna()).values; b = np.polyfit(Vv.values[k], Dm.values[k], 1)[0]; return Dm - b * Vv
zAv, zBv, pV, *_ = joint(resid(within(0.5)), resid(sr(0.5)))
st = blocks.set_index(["branch", "subregion"]); vz = pd.read_csv(F6 / "Variation_2026-12-18" / "Block_variation_z.csv").set_index(["branch", "subregion"]).var_z
nds = pd.Series(lab).value_counts(); rows = []
for i, b in enumerate(BR):
    for j, s in enumerate(SUBS):
        r = dict(branch=b, subregion=s, n_datasets=int(nds[b]), n_units=int(Cm[:, j].sum()), modularity_z=st.z.get((b, s)), modularity_status=st.status.get((b, s)),
                 z_within=zA[i, j], z_SR=zB[i, j])
        for k in res: r["p_" + k] = res[k][2][i, j]
        r.update(p_unit_share=up[i, j], loo_both_positive=bool(loo[i, j]), boot_both_positive=boot[i, j],
                 z_SR_over_OSR=zR[i, j], p_SR_over_OSR=pR[i, j], z_variation=vz.get((b, s)), p_joint_Vadj=pV[i, j])
        rows.append(r)
T = pd.DataFrame(rows); T["q_A"] = bh(T.p_A); T["q_Vadj"] = bh(T.p_joint_Vadj); T["q_SR_over_OSR"] = bh(T.p_SR_over_OSR)
pc = ["p_" + k for k in res] + ["p_unit_share"]; T["n_methods_p05"] = (T[pc] < 0.05).sum(1)
T["robust"] = (T.p_A < 0.05) & T.loo_both_positive & (T.boot_both_positive >= 0.9) & (T.n_methods_p05 >= 5)
T = T.sort_values(["n_methods_p05", "p_A"], ascending=[False, True]); T.to_csv(out / "Rewiring_subregion_links.csv", index=False)
print("robust:", int(T.robust.sum()), "| expected joint p<0.05 by chance %.1f" % (0.05 * T.p_A.notna().sum()))
o = T.dropna(subset=["z_within", "z_SR"]); from scipy import stats
print("rho(z_within, z_SR) over blocks %.2f p %.1e" % stats.spearmanr(o.z_within, o.z_SR))
cols = ["branch", "subregion", "n_datasets", "n_units", "z_within", "z_SR", "p_A", "q_A", "n_methods_p05", "loo_both_positive", "boot_both_positive", "z_SR_over_OSR", "p_SR_over_OSR", "z_variation", "p_joint_Vadj", "q_Vadj", "modularity_z", "modularity_status"]
pd.set_option("display.width", 300); print(T[T.n_methods_p05 >= 3][cols].round(3).to_string(index=False))
print("\nSR/OSR q<0.05:"); print(T[T.q_SR_over_OSR < 0.05][["branch", "subregion", "z_SR_over_OSR", "q_SR_over_OSR", "z_within", "z_SR"]].round(3).to_string(index=False))
