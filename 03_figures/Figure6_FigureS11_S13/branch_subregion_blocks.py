"""Branch x subregion blocks of the Figure 6 modularity heatmap: statistics.

Makes Branch_subregion_blocks.csv (interaction z, permutation q and the stability checks of the 110 cells).
The figure and the verification of the blocks are in block_four_step_check.py, which reads this table.
Usage: python branch_subregion_blocks.py <New_Escherichia_coli folder> <Dendrogram_branches_k16.csv>
Inputs in the New_Escherichia_coli folder: Figure6_scheme2_2026-12-17/Figure6_Heatmap_Matrix_Ordered_scheme2.csv,
Unit_Region_Mapping_scheme2.txt and FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

base, branches_csv = map(Path, sys.argv[1:3])
out = Path(__file__).resolve().parent
F6 = base / "Figure6_scheme2_2026-12-17"
X = pd.read_csv(F6 / "Figure6_Heatmap_Matrix_Ordered_scheme2.csv").set_index("Dataset").fillna(0.0)
ur = pd.read_csv(F6 / "Unit_Region_Mapping_scheme2.txt", sep="\t").set_index("Unit").reindex(X.columns)
tab = pd.read_csv(branches_csv).set_index("Dataset").reindex(X.index)
raw = pd.read_csv(base / "FigureS9B_scheme2" / "Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv")
SUBS = sorted(ur.SubRegion.unique(), key=lambda s: [int(v) for v in s.split("_")[1].split(".")])
BR = list(dict.fromkeys(tab.Branch_label))
rng = np.random.default_rng(1)


def build(k):
    """Heatmap matrix from raw Q_c with size exponent k (as in Figure6.R)."""
    q = raw[raw.Community.isin(X.columns)].pivot_table(index="Dataset", columns="Community", values="Modularity", aggfunc="first")
    q = q.reindex(index=X.index, columns=X.columns)
    lg = np.log10((q / (ur["Module_size"].values ** k)).where(q > 0) + 1e-6).fillna(-6)
    return (lg - lg.values.min()) / (lg.values.max() - lg.values.min())


def residual(M):
    v = M.values
    return v - v.mean(1, keepdims=True) - v.mean(0, keepdims=True) + v.mean()


def colmat(cols):
    C = np.stack([(ur.loc[cols, "SubRegion"].values == s).astype(float) for s in SUBS], 1)
    return C / C.sum(0)


M_new, M_old = build(1.5250), build(1.4439)
lab = tab.Branch_label.values
Bm = np.stack([(lab == b).astype(float) for b in BR], 1); Bm /= Bm.sum(0)
Cn = colmat(X.columns)
D_new, D_old, A_new = residual(M_new) @ Cn, residual(M_old) @ Cn, M_new.values @ Cn
NP = 5000
perms = np.stack([rng.permutation(len(X)) for _ in range(NP)])


def block_stats(D):
    obs = Bm.T @ D
    null = np.stack([Bm.T @ D[p] for p in perms])
    sd = null.std(0)
    p = (np.abs(null) >= np.abs(obs)).mean(0) * NP / (NP + 1) + 1 / (NP + 1)
    return obs, obs / sd, p, sd


def bh(p):
    p = np.asarray(p); o = np.argsort(p); r = np.empty_like(p)
    r[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return np.minimum(r, 1)


I_new, z_new, p_new, sd_new = block_stats(D_new)
_, z_old, p_old, _ = block_stats(D_old)
q_new = bh(p_new.ravel()).reshape(p_new.shape)
Araw = Bm.T @ A_new
nullA = np.stack([Bm.T @ A_new[p] for p in perms]); zA = (Araw - nullA.mean(0)) / nullA.std(0)
nb, ns = len(BR), len(SUBS)
cons = np.zeros((nb, ns)); flip = np.zeros((nb, ns), bool)
for i, b in enumerate(BR):
    rows = np.where(lab == b)[0]
    cons[i] = (np.sign(D_new[rows]) == np.sign(I_new[i])).mean(0)
    for r in rows:
        keep = rows[rows != r]
        if len(keep):
            flip[i] |= np.sign(D_new[keep].mean(0)) != np.sign(I_new[i])
sub_idx = [np.where(ur.SubRegion.values == s)[0] for s in SUBS]
boot = np.zeros((nb, ns))
for _ in range(500):
    idx = np.concatenate([rng.choice(ix, len(ix)) for ix in sub_idx])
    Ib = Bm.T @ (residual(M_new.iloc[:, idx]) @ colmat(X.columns[idx]))
    boot += (np.sign(Ib) == np.sign(I_new)) & (np.abs(Ib) > 1.96 * sd_new)
boot /= 500
T = pd.DataFrame([dict(branch=b, n_datasets=int((lab == b).sum()), subregion=s, n_units=len(sub_idx[j]), raw_mean=Araw[i, j],
                       raw_z=zA[i, j], interaction=I_new[i, j], z=z_new[i, j], p=p_new[i, j], q=q_new[i, j],
                       consistent_datasets=cons[i, j], loo_sign_flip=flip[i, j], unit_boot=boot[i, j], z_oldk=z_old[i, j], p_oldk=p_old[i, j])
                  for i, b in enumerate(BR) for j, s in enumerate(SUBS)])
T["direction"] = np.where(T.interaction > 0, "high", "low")
T["stable"] = (T.q < 0.05) & (T.unit_boot >= 0.9) & (T.p_oldk < 0.05) & (np.sign(T.z_oldk) == np.sign(T.z)) & ~T.loo_sign_flip & (T.consistent_datasets >= 0.6)
T["real"] = np.sign(T.raw_z) == np.sign(T.z)
T.to_csv(out / "Branch_subregion_blocks.csv", index=False)
print('written', out / 'Branch_subregion_blocks.csv', '- the figure is drawn by block_four_step_check.py')
