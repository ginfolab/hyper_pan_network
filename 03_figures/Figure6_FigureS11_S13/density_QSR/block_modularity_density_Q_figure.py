
"""Figure: branch x subregion blocks for modularity, within-unit edge density and same-subregion link density,
with the candidate rewiring blocks marked. Needs subregion_edges_per_unit.csv and
Rewiring_subregion_links.csv (rewiring_subregion_links.py) in the output folder.
Usage: python block_modularity_density_Q_figure.py <New_Escherichia_coli folder> [output folder]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
base = Path(sys.argv[1]); F6 = base / "Figure6_scheme2_2026-12-17"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parent
X = pd.read_csv(F6 / "Figure6_Heatmap_Matrix_Ordered_scheme2.csv", index_col=0)
ur = pd.read_csv(F6 / "Unit_Region_Mapping_scheme2.txt", sep="\t").set_index("Unit").reindex(X.columns)
brs = pd.read_csv(F6 / "Dendrogram_branches_k16.csv").set_index("Dataset").Branch_label.reindex(X.index)
blocks = pd.read_csv(F6 / "Branch_subregion_blocks.csv")
e = pd.read_csv(out / "subregion_edges_per_unit.csv"); J = pd.read_csv(out / "Rewiring_subregion_links.csv")
ok = e.n_present >= 3
def cell(v, m):
    e["_t"] = np.where(m, v, np.nan); return e.pivot(index="Dataset", columns="Community", values="_t").reindex(index=X.index, columns=X.columns)
W = cell(np.log2((e.IM_w + 0.5) / e.possible_IM.where(e.possible_IM > 0)), ok)
# Q_IG: degree-corrected link to group-mates, same logic as Q_c: IG edge weight / m - K_unit * K_mates / (2 m^2)
qq = pd.read_csv(out / "between_unit_modularity_QIG_QSR.csv")
QCOL = sys.argv[3] if len(sys.argv) > 3 else "Q_IG"
qq["v"] = np.where(qq.n_present >= 3, qq[QCOL], np.nan)
S = qq.pivot(index="Dataset", columns="Community", values="v").reindex(index=X.index, columns=X.columns)
SUBS = sorted(ur.SubRegion.unique(), key=lambda s: [int(v) for v in s.split("_")[1].split(".")]); BR = list(dict.fromkeys(blocks.branch)); lab = brs.values
Bm = np.stack([(lab == x).astype(float) for x in BR], 1); Cm = np.stack([(ur.SubRegion.values == s).astype(float) for s in SUBS], 1)
NP = 5000; rng = np.random.default_rng(1); perms = [rng.permutation(len(lab)) for _ in range(NP)]
def bh(p):
    p = np.asarray(p, float); q = np.full(p.shape, np.nan); k = ~np.isnan(p); v = p[k]; o = np.argsort(v); r = np.empty_like(v)
    r[o] = np.minimum.accumulate((v[o] * len(v) / np.arange(1, len(v) + 1))[::-1])[::-1]; q[k] = np.minimum(r, 1); return q
def zq(M):
    D = M.sub(M.mean(1), axis=0); D = D.sub(D.mean(0), axis=1).values; K = ~np.isnan(D); D0 = np.where(K, D, 0.0); K = K.astype(float)
    f = lambda r: (Bm.T @ D0[r] @ Cm) / (Bm.T @ K[r] @ Cm)
    with np.errstate(invalid="ignore", divide="ignore"):
        o = f(np.arange(len(lab))); n = np.stack([f(p) for p in perms]); z = o / n.std(0)
    p = (np.abs(n) >= np.abs(o)).mean(0) * NP / (NP + 1) + 1 / (NP + 1); p[np.isnan(o)] = np.nan
    return z, bh(p.ravel()).reshape(p.shape)
zW, qW = zq(W); zS, qS = zq(S)
def stability(M, z, q):
    """q < 0.05, same sign in >= 90 % of 500 unit bootstraps within subregion (and |value| > 1.96 SD of the permutation null),
    no sign change when any one dataset of the branch is left out, >= 60 % of the branch's datasets with the same sign."""
    D = M.sub(M.mean(1), axis=0); D = D.sub(D.mean(0), axis=1).values; K = ~np.isnan(D); D0 = np.where(K, D, 0.0); K = K.astype(float)
    f = lambda r, C=Cm, Bx=Bm: (Bx.T @ D0[r] @ C) / (Bx.T @ K[r] @ C)
    with np.errstate(invalid="ignore", divide="ignore"):
        o = f(np.arange(len(lab))); sd = np.stack([f(pp) for pp in perms[:2000]]).std(0)
        per_ds = (D0 @ Cm) / (K @ Cm)                     # dataset x subregion mean
        cons = np.stack([np.nanmean(np.sign(per_ds[lab == b]) == np.sign(o[i]), 0) for i, b in enumerate(BR)])
        flip = np.zeros(o.shape, bool)
        for i, b in enumerate(BR):
            for r in np.where(lab == b)[0]:
                keep = np.setdiff1d(np.arange(len(lab)), [r]); a = f(keep, Bx=Bm[keep]) if False else (Bm[keep].T @ D0[keep] @ Cm) / (Bm[keep].T @ K[keep] @ Cm)
                flip[i] |= np.sign(a[i]) != np.sign(o[i])
        sidx = [np.where(Cm[:, j] == 1)[0] for j in range(Cm.shape[1])]; boot = np.zeros(o.shape); rg = np.random.default_rng(2)
        for _ in range(500):
            ix = np.concatenate([rg.choice(t, len(t)) for t in sidx]); Cb = np.zeros((len(ix), Cm.shape[1])); off = 0
            for j, t in enumerate(sidx): Cb[off:off + len(t), j] = 1; off += len(t)
            ob = (Bm.T @ D0[:, ix] @ Cb) / (Bm.T @ K[:, ix] @ Cb); boot += (np.sign(ob) == np.sign(o)) & (np.abs(ob) > 1.96 * sd)
        boot /= 500
    return (q < 0.05) & (boot >= 0.9) & ~flip & (cons >= 0.6)
stW = stability(W, zW, qW); stS = stability(S, zS, qS)
print("stable blocks: within density %d (q<0.05: %d) | IG %d (q<0.05: %d)" % (stW.sum(), np.nansum(qW < 0.05), stS.sum(), np.nansum(qS < 0.05)))
Zm = blocks.pivot(index="branch", columns="subregion", values="z").reindex(index=BR, columns=SUBS).values
Qm = blocks.pivot(index="branch", columns="subregion", values="q").reindex(index=BR, columns=SUBS).values
Stm = blocks.pivot(index="branch", columns="subregion", values="status").reindex(index=BR, columns=SUBS).values
# candidate rewiring blocks (Rewiring_subregion_links.csv)
cand = [("C2-iii (miniBac-seq lab)", "Region_1.3"), ("C1-ALE (evolved strains; Fur/ModE high)", "Region_2.2"),
        ("C2-iv (growth-condition compendia; CRP/flagella high)", "Region_1.1"), ("C1-single-perturbation compendia (ppGpp/ribosome high)", "Region_2.2")]
excl = [("C3-i", "Region_2.1"), ("C3-i", "Region_3.3")]
Jk = J.set_index(["branch", "subregion"])
row_lab = {"C3-i": "C3-i mixed, low yield", "C3-ii (non-standard libraries)": "C3-ii rich or +aa medium", "C2-i (diverse/clinical strains, older)": "C2-i strain sets",
           "C2-ii (starvation/stationary-rich)": "C2-ii mixed designs", "C2-iii (miniBac-seq lab)": "C2-iii M63 minimal",
           "C2-iv (growth-condition compendia; CRP/flagella high)": "C2-iv carbon/growth series", "C1-singleton": "C1 unassigned",
           "C1-nucleoid/supercoiling": "C1 LB mutant series", "C1-ALE (evolved strains; Fur/ModE high)": "C1 M9 ALE / knockouts",
           "C1-single-perturbation compendia (ppGpp/ribosome high)": "C1 perturbation series", "C1-antimicrobial/anaerobic": "C1 M9 mixed designs"}
col_lab = {"Region_1.1": "flagella", "Region_1.2": "ribosome, respiration", "Region_1.3": "nucleotide/aa synth.", "Region_1.4": "TCA, chaperones",
           "Region_2.1": "housekeeping", "Region_2.2": "RpoS stress", "Region_2.3": "aa/biotin synth.", "Region_3.1": "anaerobic resp.",
           "Region_3.2": "CRP catabolism", "Region_3.3": "accessory"}
nmap = blocks.drop_duplicates("branch").set_index("branch").n_datasets
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                     "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42})
HL = "#E66100"
fig, axs = plt.subplots(1, 3, figsize=(10.5, 5.3), gridspec_kw=dict(wspace=0.09, left=0.2, right=0.935, top=0.93, bottom=0.36))
cm = plt.get_cmap("RdBu_r").copy(); cm.set_bad("#DDDDDD")
panels = [(Zm, Qm, "Modularity (block figure)"), (zW, qW, "Within-unit edge density"), (zS, qS, ("Q_IG: links to group-mates beyond expectation" if QCOL == "Q_IG" else "Q_SR: links within subregion beyond expectation"))]
bsty = {"confirmed": dict(lw=1.6, ls="-", ec="black"), "stable": dict(lw=0.8, ls="-", ec="#333333"), "relative only": dict(lw=0.8, ls=(0, (2, 1.5)), ec="#333333")}
own = [None, stW, stS]
for k, (ax, (Zz, QQ, ttl)) in enumerate(zip(axs, panels)):
    im = ax.imshow(np.ma.masked_invalid(Zz), cmap=cm, vmin=-6, vmax=6, aspect="auto")
    for i in range(len(BR)):
        for j in range(len(SUBS)):
            t = "n.a." if np.isnan(Zz[i, j]) else f"{Zz[i, j]:.1f}"
            ax.text(j, i, t, ha="center", va="center", fontsize=7, fontweight="bold" if QQ[i, j] < 0.05 else "normal",
                    color="white" if abs(np.nan_to_num(Zz[i, j])) > 3.2 else "black")
    for i in range(len(BR)):
        for j in range(len(SUBS)):
            if Stm[i, j] in bsty: ax.add_patch(Rectangle((j - .46, i - .46), .92, .92, fill=False, zorder=4, **bsty[Stm[i, j]]))
    for n_, (b, s_) in enumerate([], 1):
        i, j = BR.index(b), SUBS.index(s_)
        ax.text(j + .5, i - .5, str(n_), ha="right", va="top", fontsize=7, fontweight="bold", color="white", zorder=6,
                bbox=dict(boxstyle="square,pad=0.12", fc=HL, ec="none"))
    ax.set_xticks(range(len(SUBS))); ax.set_xticklabels([f"{s.split('_')[1]} {col_lab[s]}" for s in SUBS], rotation=55, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(len(BR))); ax.set_yticklabels([f"{row_lab[x]} ({nmap[x]})" for x in BR] if k == 0 else [])
    ax.tick_params(length=0); [sp.set_visible(False) for sp in ax.spines.values()]; ax.set_title(ttl, loc="left")
    ax.text(-0.08 if k else -0.55, 1.02, "abc"[k], transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")
cax = fig.add_axes([0.945, 0.52, 0.009, 0.38]); cb = fig.colorbar(im, cax=cax, ticks=[-6, -3, 0, 3, 6]); cb.set_label("Interaction z")
def line(n_, b, s, name):
    r = Jk.loc[(b, s)]
    fp = lambda v: "< 0.001" if v < 0.001 else f"{v:.3f}"
    return f"{n_}  {name}: joint p {fp(r.p_A)} (q {r.q_A:.2f}); same-subregion / other-subregion z {r.z_SR_over_OSR:+.1f}; variation-adjusted p {fp(r.p_joint_Vadj)}"
names = ["C2-iii M63 minimal × 1.3 nucleotide/aa synth.", "C1 M9 ALE × 2.2 RpoS stress", "C2-iv carbon/growth × 1.1 flagella", "C1 perturbation × 2.2 RpoS stress"]
txt = "\n".join(line(n_, b, s, nm) for n_, ((b, s), nm) in enumerate(zip(cand, names), 1))
fig.legend(handles=[Line2D([0], [0], color="black", lw=1.6, label="confirmed outside branch"),
                    Line2D([0], [0], color="#333333", lw=0.8, label="stable only"),
                    Line2D([0], [0], color="#333333", lw=0.8, ls=(0, (2, 1.5)), label="relative only")],
           loc="lower left", bbox_to_anchor=(0.005, 0.085), ncol=3, fontsize=7,
           title="Boxes: modularity block status (all panels); bold = q < 0.05 in that panel", title_fontsize=7, alignment="left")
fig.text(0.01, 0.06, ("Panel b: all 152 units. Panel c: Q_IG = IG weight/m - K_unit K_mates/(2m^2), same expectation as Q_c; 70 units that share a group (n.a.: none or < 3 genes)." if QCOL == "Q_IG" else "Panel b: all 152 units. Panel c: Q_SR = same-subregion weight/m - K_unit K_subregion-others/(2m^2), same expectation as Q_c; all 152 units."), fontsize=7)
# Shows: Branch x subregion blocks: three heatmaps (11 subclades x 10 subregions) of interaction z for modularity, within-unit edge density and degree-corrected between-unit modularity (Q_IG or Q_SR).
# Methods:
# 1. Edges: each dataset's top 5 % |PCC| network (FDR < 0.05), |r| weights; per unit, edge sums within the unit and to the other units of its group (IG, 70 units).
# 2. Densities = (edge sum + 0.5) / possible gene pairs among genes present in the network, log2; NaN if < 3 unit genes.
# 3. Each measure double-centred (dataset means, then unit means), averaged over the block's cells.
# 4. z and two-sided p from 5,000 permutations of branch labels (seed 1); BH over blocks; bold = q < 0.05.
# 5. Boxes: modularity block status in all panels (confirmed / stable only / relative only); bold = q < 0.05 in that panel.

import pandas as _pd
_pd.DataFrame([dict(branch=b, subregion=s_, z=zS[i, j], q=qS[i, j], stable=bool(stS[i, j])) for i, b in enumerate(BR) for j, s_ in enumerate(SUBS)]).to_csv(out / f"Block_{QCOL}_z.csv", index=False)
fig.savefig(out / f"Block_modularity_density_{QCOL}.png"); plt.close(fig)
print("written", out / f"Block_modularity_density_{QCOL}.png")
