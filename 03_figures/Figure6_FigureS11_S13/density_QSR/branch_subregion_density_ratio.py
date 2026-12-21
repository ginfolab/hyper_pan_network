
"""Branch x subregion blocks for three measures.

a  Modularity: the Figure 6 value (z copied from Branch_subregion_blocks.csv, and recomputed here as a self-check)
b  Within-unit edge density: weighted within-unit edges / possible gene pairs, in each dataset's network
   (top 5 % |PCC|, FDR < 0.05, |r| weights; same edges as Q_c and Figure S9B)
c  Between-unit ratio: log2((IG + 0.5) / (CG + 0.5)); IG = edges to other units of the same group,
   CG = edges to units of other groups. For units that form a group alone (82 of 152) IG does not exist,
   and IM (within-unit edges) is used in its place.
Same statistic for b and c as in the block figure: values double-centred (dataset means, then unit means,
NaN skipped), mean over the block's cells, z against 5,000 permutations of branch labels (seed 1),
two-sided permutation p, BH over the blocks with data. Boxes = modularity block status; bold = q < 0.05.
Cells with < 3 unit genes present in the dataset are NaN in b and c.

Usage: python branch_subregion_density_ratio.py <New_Escherichia_coli folder> [output folder]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

base = Path(sys.argv[1]); out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parent
F6 = base / "Figure6_scheme2_2026-12-17"
X = pd.read_csv(F6 / "Figure6_Heatmap_Matrix_Ordered_scheme2.csv", index_col=0)
ur = pd.read_csv(F6 / "Unit_Region_Mapping_scheme2.txt", sep="\t").set_index("Unit").reindex(X.columns)
brs = pd.read_csv(F6 / "Dendrogram_branches_k16.csv").set_index("Dataset").Branch_label.reindex(X.index)
blocks = pd.read_csv(F6 / "Branch_subregion_blocks.csv")
d = pd.read_csv(base / "FigureS9B_scheme2" / "Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv")
d = d[d.Community.isin(X.columns) & d.Dataset.isin(X.index)].copy()
ok = d.Valid_Nodes >= 3
IM = d.d_S_IM + d.d_U_IM; IG = d.d_S_IG + d.d_U_IG; CG = d.d_S_CG + d.d_U_CG
iso = d.Group.astype(str).str.startswith("Iso")
d["density"] = np.where(ok & (d.Possible_IM_Edges > 0), IM / d.Possible_IM_Edges.where(d.Possible_IM_Edges > 0), np.nan)
# densities, not edge sums: CG has far more possible partners than IG (median ~1,100 times as many pairs).
# possible pairs = present unit genes x present genes of the partner set, counted from each dataset's network nodes
pp = pd.read_csv(out / "possible_pairs_IG_CG.csv")
d = d.merge(pp[["Dataset", "Community", "n_present", "possible_IG", "possible_CG"]], on=["Dataset", "Community"], how="left")
assert (d.n_present == d.Valid_Nodes).all()
# d_*_IG and d_*_CG were halved in the recount (each between-unit edge shared by two units); undo it for per-unit sums
IGr, CGr = 2 * IG.values, 2 * CG.values
num_w = np.where(iso, IM, IGr); num_n = np.where(iso, d.Possible_IM_Edges, d.possible_IG)
with np.errstate(divide="ignore", invalid="ignore"):
    dens_in = (num_w + 0.5) / num_n; dens_cg = (CGr + 0.5) / d.possible_CG
    d["ratio"] = np.where(ok & (num_n > 0) & (d.possible_CG > 0), np.log2(dens_in / dens_cg), np.nan)
d["ratio_numerator"] = np.where(iso, "IM", "IG")
wide = lambda col: d.pivot(index="Dataset", columns="Community", values=col).reindex(index=X.index, columns=X.columns)
D, R = wide("density"), wide("ratio")
print("units: grouped %d (IG/CG), alone %d (IM/CG); cells with >= 3 genes %d of %d"
      % ((~iso).groupby(d.Community).first().sum(), iso.groupby(d.Community).first().sum(), ok.sum(), len(d)))

SUBS = sorted(ur.SubRegion.unique(), key=lambda s: [int(v) for v in s.split("_")[1].split(".")])
BR = list(dict.fromkeys(blocks.branch)); lab = brs.values
Bmat = np.stack([(lab == x).astype(float) for x in BR], 1)
Cmat = np.stack([(ur.SubRegion.values == s).astype(float) for s in SUBS], 1)
NP = 5000

def bh(pp):
    pp = np.asarray(pp); o = np.argsort(pp); r = np.empty_like(pp)
    r[o] = np.minimum.accumulate((pp[o] * len(pp) / np.arange(1, len(pp) + 1))[::-1])[::-1]; return np.minimum(r, 1)

def block_z(M):
    Dv = M.sub(M.mean(axis=1), axis=0); Dv = Dv.sub(Dv.mean(axis=0), axis=1).values
    Mk = ~np.isnan(Dv); D0 = np.where(Mk, Dv, 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        bmean = lambda rows: (Bmat.T @ D0[rows] @ Cmat) / (Bmat.T @ Mk[rows].astype(float) @ Cmat)
        obs = bmean(np.arange(len(lab))); rng = np.random.default_rng(1)
        null = np.stack([bmean(rng.permutation(len(lab))) for _ in range(NP)])
        z = obs / null.std(0)
    p = (np.abs(null) >= np.abs(obs)).mean(0) * NP / (NP + 1) + 1 / (NP + 1)
    p[np.isnan(obs)] = np.nan
    q = np.full(p.shape, np.nan); okb = ~np.isnan(p.ravel()); q.ravel()[okb] = bh(p.ravel()[okb])
    return obs, z, p, q

Zm = blocks.pivot(index="branch", columns="subregion", values="z").reindex(index=BR, columns=SUBS).values
Qm = blocks.pivot(index="branch", columns="subregion", values="q").reindex(index=BR, columns=SUBS).values
St = blocks.pivot(index="branch", columns="subregion", values="status").reindex(index=BR, columns=SUBS).values
zchk = block_z(X.fillna(0.0))[1]
print("self-check, modularity z reproduced: max |dz| = %.4f" % np.nanmax(np.abs(zchk - Zm)))
oD, zD, pD, qD = block_z(D); oR, zR, pR, qR = block_z(R)

rows = []
for i, x in enumerate(BR):
    for j, s in enumerate(SUBS):
        rows.append(dict(branch=x, subregion=s, mod_z=Zm[i, j], mod_q=Qm[i, j], mod_status=St[i, j],
                         density_interaction=oD[i, j], density_z=zD[i, j], density_p=pD[i, j], density_q=qD[i, j],
                         ratio_interaction=oR[i, j], ratio_z=zR[i, j], ratio_p=pR[i, j], ratio_q=qR[i, j]))
T = pd.DataFrame(rows); T.to_csv(out / "Block_density_ratio_z.csv", index=False)
mk = T.mod_status.isin(["confirmed", "stable", "relative only"])
for nm in ["density", "ratio"]:
    okk = T[nm + "_z"].notna(); rho, pr = stats.spearmanr(T.mod_z[okk], T[nm + "_z"][okk])
    same = np.sign(T.mod_z) == np.sign(T[nm + "_z"])
    print("%s: n %d | rho with modularity z %.2f (p %.1e) | same sign %d/%d, marked %d/%d | q<0.05 %d, also modularity q<0.05 %d"
          % (nm, okk.sum(), rho, pr, same[okk].sum(), okk.sum(), same[mk & okk].sum(), (mk & okk).sum(),
             (T[nm + "_q"] < 0.05).sum(), ((T[nm + "_q"] < 0.05) & (T.mod_q < 0.05)).sum()))
d[["Dataset", "Community", "SubRegion", "Group", "Valid_Nodes", "density", "ratio", "ratio_numerator"]].to_csv(out / "Density_ratio_cells_long.csv", index=False)

# ---------------- figure ----------------
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                     "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42})
row_lab = {"C3-i": "C3-i mixed, low yield", "C3-ii (non-standard libraries)": "C3-ii rich or +aa medium", "C2-i (diverse/clinical strains, older)": "C2-i strain sets",
           "C2-ii (starvation/stationary-rich)": "C2-ii mixed designs", "C2-iii (miniBac-seq lab)": "C2-iii M63 minimal",
           "C2-iv (growth-condition compendia; CRP/flagella high)": "C2-iv carbon/growth series", "C1-singleton": "C1 unassigned",
           "C1-nucleoid/supercoiling": "C1 LB mutant series", "C1-ALE (evolved strains; Fur/ModE high)": "C1 M9 ALE / knockouts",
           "C1-single-perturbation compendia (ppGpp/ribosome high)": "C1 perturbation series", "C1-antimicrobial/anaerobic": "C1 M9 mixed designs"}
col_lab = {"Region_1.1": "flagella", "Region_1.2": "ribosome, respiration", "Region_1.3": "nucleotide/aa synth.", "Region_1.4": "TCA, chaperones",
           "Region_2.1": "housekeeping", "Region_2.2": "RpoS stress", "Region_2.3": "aa/biotin synth.", "Region_3.1": "anaerobic resp.",
           "Region_3.2": "CRP catabolism", "Region_3.3": "accessory"}
nmap = blocks.drop_duplicates("branch").set_index("branch").n_datasets
bstyle = {"confirmed": dict(lw=1.6, ls="-", ec="black"), "stable": dict(lw=0.7, ls="-", ec="#444444"),
          "relative only": dict(lw=0.7, ls=(0, (2, 1.5)), ec="#444444")}
fig, axs = plt.subplots(1, 3, figsize=(10.5, 4.6), gridspec_kw=dict(wspace=0.09, left=0.2, right=0.935, top=0.92, bottom=0.33))
cm = plt.get_cmap("RdBu_r").copy(); cm.set_bad("#DDDDDD")
panels = [(Zm, Qm, "Modularity (block figure)"), (zD, qD, "Within-unit edge density"), (zR, qR, "IG / CG density (IM / CG if no group)")]
for k, (ax, (Zz, QQ, ttl)) in enumerate(zip(axs, panels)):
    im = ax.imshow(np.ma.masked_invalid(Zz), cmap=cm, vmin=-6, vmax=6, aspect="auto")
    for i in range(len(BR)):
        for j in range(len(SUBS)):
            t = "n.a." if np.isnan(Zz[i, j]) else f"{Zz[i, j]:.1f}"
            ax.text(j, i, t, ha="center", va="center", fontsize=7, fontweight="bold" if QQ[i, j] < 0.05 else "normal",
                    color="white" if abs(np.nan_to_num(Zz[i, j])) > 3.2 else "black")
            if St[i, j] in bstyle: ax.add_patch(Rectangle((j - .46, i - .46), .92, .92, fill=False, **bstyle[St[i, j]]))
    ax.set_xticks(range(len(SUBS))); ax.set_xticklabels([f"{s.split('_')[1]} {col_lab[s]}" for s in SUBS], rotation=55, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(len(BR))); ax.set_yticklabels([f"{row_lab[x]} ({nmap[x]})" for x in BR] if k == 0 else [])
    ax.tick_params(length=0); [sp.set_visible(False) for sp in ax.spines.values()]
    ax.set_title(ttl, loc="left")
    ax.text(-0.08 if k else -0.55, 1.02, "abc"[k], transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")
cax = fig.add_axes([0.945, 0.5, 0.009, 0.38]); cb = fig.colorbar(im, cax=cax, ticks=[-6, -3, 0, 3, 6]); cb.set_label("Interaction z")
fig.legend(handles=[Line2D([0], [0], color="black", lw=1.6, label="confirmed outside branch"), Line2D([0], [0], color="#444444", lw=0.7, label="stable only"),
                    Line2D([0], [0], color="#444444", lw=0.7, ls=(0, (2, 1.5)), label="relative only")], loc="lower left", bbox_to_anchor=(0.01, -0.06), ncol=3,
           title="Boxes: modularity block status (all panels); bold = q < 0.05 in that panel", title_fontsize=7, alignment="left")
# Shows: Branch x subregion blocks: three heatmaps (11 dataset branches x 10 subregions) of interaction z for modularity, within-unit edge density and the IG/CG ratio.
# Methods:
# 1. Density = within-unit |r| edge weight / possible gene pairs in each dataset network (top 5 % |PCC|, FDR < 0.05); NaN if < 3 unit genes.
# 2. Ratio = log2(IG density / CG density), density = (edge sum + 0.5) / possible gene pairs among network nodes; a unit alone in its group uses IM density.
# 3. Each measure double-centred (dataset means, then unit means), averaged over the block's cells.
# 4. z and two-sided p from 5,000 permutations of branch labels (seed 1); BH over blocks with data; bold = q < 0.05.
# 5. Panel a: modularity z from Branch_subregion_blocks.csv; boxes = modularity block status in all panels.
fig.savefig(out / "Block_modularity_density_ratio.png"); plt.close(fig)
print("written", out / "Block_modularity_density_ratio.png")
