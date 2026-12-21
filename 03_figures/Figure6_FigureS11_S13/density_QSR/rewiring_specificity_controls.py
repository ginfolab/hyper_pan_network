
"""Specificity controls for the rewiring blocks. Run after rewiring_subregion_robustness.py.
1. CG density (edges to units of other groups / possible pairs), grouped units: if CG rises as much as IG, the block is a
   general rise in connectivity (hub-like), not a tightening of the group.
2. log2(IG density / CG density), grouped units only.
3. Variation intensity V of the same block (Block_variation_z.csv; V = log2 unit gene SD / dataset gene SD).
4. Variation-adjusted joint test: within-unit and IG log densities are each regressed, across all cells, on V
   (after double-centring both), and the joint test is redone on the residuals.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.argv = [sys.argv[0]] + sys.argv[1:]
exec(open(Path(__file__).resolve().parent / "rewiring_subregion_robustness.py").read().split("methods = {")[0])
F6v = F6 / "Variation_2026-12-18"
lng = pd.read_csv(F6v / "Module_variation_matrix_long.csv")
V = lng.pivot_table(index="Dataset", columns="Unit", values="log2_rel_variation", aggfunc="first").reindex(index=X.index, columns=grouped)
CG = 2 * (d.d_S_CG + d.d_U_CG)
cg_dens = cell(np.log2((CG + 0.5) / d.possible_CG.where(d.possible_CG > 0)), ok & ~iso & (d.possible_CG > 0))
imd, igd = im_dens(0.5), ig_dens(0.5)
def single(M):
    D0, K = centre(M); o = bval(D0, K, np.arange(len(lab))); n = np.stack([bval(D0, K, p) for p in perms]); return o / n.std(0)
z_cg = single(cg_dens); z_ratio = single(igd - cg_dens)
# variation-adjusted
def resid(M):
    D, _ = centre(M); Dv, _ = centre(V)
    Dm = M.sub(M.mean(1), axis=0); Dm = Dm.sub(Dm.mean(0), axis=1)
    Vv = V.sub(V.mean(1), axis=0); Vv = Vv.sub(Vv.mean(0), axis=1)
    k = Dm.notna() & Vv.notna(); b = np.polyfit(Vv.values[k.values], Dm.values[k.values], 1)
    return Dm - b[0] * Vv, b[0]
rIM, bIM = resid(imd); rIG, bIG = resid(igd)
zA2, zB2, pV, _, _ = joint(rIM, rIG)
print("slope on V: within %.2f, IG %.2f" % (bIM, bIG))
T = pd.read_csv(out / "Rewiring_subregion_robustness.csv")
key = {(b, s): (i, j) for i, b in enumerate(BR) for j, s in enumerate(SUBS)}
vz = pd.read_csv(F6v / "Block_variation_z.csv").set_index(["branch", "subregion"]).var_z
for c, M in [("z_CG_density", z_cg), ("z_IG_over_CG", z_ratio), ("z_within_Vadj", zA2), ("z_IG_Vadj", zB2), ("p_joint_Vadj", pV)]:
    T[c] = [M[key[(b, s)]] for b, s in zip(T.branch, T.subregion)]
T["z_variation"] = [vz.get((b, s)) for b, s in zip(T.branch, T.subregion)]
T["q_joint_Vadj"] = bh(T.p_joint_Vadj.values)
T.to_csv(out / "Rewiring_subregion_robustness.csv", index=False)
cols = ["branch", "subregion", "z_within_A", "z_IG_A", "p_A", "z_CG_density", "z_IG_over_CG", "z_variation", "z_within_Vadj", "z_IG_Vadj", "p_joint_Vadj", "q_joint_Vadj", "robust"]
pd.set_option("display.width", 250)
print(T[(T.n_methods_p05 >= 3) | (T.p_joint_Vadj < 0.05)][cols].round(3).to_string(index=False))
print("Vadj joint p<0.05:", int((T.p_joint_Vadj < 0.05).sum()), "| min q %.3f" % T.q_joint_Vadj.min())
