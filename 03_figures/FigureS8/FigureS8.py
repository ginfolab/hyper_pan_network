"""Figure S8 (revision, 2026-12-22): within-unit weighted density of the 152 scheme-2 units
in the 106 datasets, in the order and with the clades and subregions of Figure 6.

Usage:
  python FigureS8.py UNITS_CSV FIG6_MATRIX_CSV CLADE_MAP REGION_MAP OUT_DIR

  UNITS_CSV        FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv
  FIG6_MATRIX_CSV  Figure6_scheme2_2026-12-17/Figure6_Heatmap_Matrix_Ordered_scheme2.csv (row and column order)
  CLADE_MAP        Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt
  REGION_MAP       Figure6_scheme2_2026-12-17/Unit_Region_Mapping_scheme2.txt
  OUT_DIR          folder for FigureS8_scheme2.png and FigureS8_density_by_unit_dataset.csv

Density, as in the submitted Figure S8 code: (d_S_IM + d_U_IM) / possible pairs of the unit genes
present in the dataset's top-5% network; 0 where the unit is not cohesive (fewer than 3 genes in the
network, or Q_c < 0 or missing). Scaled as in the submitted figure: log(1 + 15x), then min-max over
the whole matrix.
"""
import sys, os, itertools
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

units_csv, fig6_csv, clade_map, region_map, out_dir = sys.argv[1:6]
os.makedirs(out_dir, exist_ok=True)
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 7, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})

R = pd.read_csv(units_csv)
H = pd.read_csv(fig6_csv)
dcm = pd.read_csv(clade_map, sep=None, engine="python")
urm = pd.read_csv(region_map, sep=None, engine="python").set_index("Unit")
clade_of = dict(zip(dcm.Dataset, dcm.Clade))

R["Clade"] = R["Dataset"].map(clade_of)
R["Region"] = R["Community"].map(urm["Region"]); R["SubRegion"] = R["Community"].map(urm["SubRegion"])
R["not_cohesive"] = (R.Valid_Nodes < 3) | R.Modularity.isna() | (R.Modularity < 0)
R["dens"] = np.where(R.not_cohesive | (R.Possible_IM_Edges == 0), 0.0,
                     (R.d_S_IM + R.d_U_IM) / R.Possible_IM_Edges.replace(0, np.nan))

rows = H["Dataset"].tolist(); cols = H.columns[1:].tolist()
W = R.pivot(index="Dataset", columns="Community", values="dens").loc[rows, cols]
NC = R.pivot(index="Dataset", columns="Community", values="not_cohesive").loc[rows, cols].astype(bool)
mlog = np.log1p(W.values * 15); S = (mlog - mlog.min()) / (mlog.max() - mlog.min())
S[NC.values] = np.nan

# check: not-cohesive cells are the grey cells of Figure 6
assert (H.set_index("Dataset").loc[rows, cols].isna().values == NC.values).all()

rc = [clade_of[d] for d in rows]; cs = [urm.loc[c, "SubRegion"] for c in cols]
CL = {"Clade_1": "#3D726D", "Clade_2": "#734C7A", "Clade_3": "#D9A441"}
RG = {"Region_1": "#7876B1", "Region_2": "#E18727", "Region_3": "#0072B5"}
cmap = LinearSegmentedColormap.from_list("rdylgn_r", plt.cm.RdYlGn_r(np.linspace(0, 1, 256))); cmap.set_bad("#2B2B2B")
gx, gy = 1.2, 1.5
xs, x0 = [], 0
for sub, g in itertools.groupby(cs):
    n = len(list(g)); xs.append((x0, n, sub)); x0 += n + gx
ys, y0 = [], 0
for cl, g in itertools.groupby(rc):
    n = len(list(g)); ys.append((y0, n, cl)); y0 += n + gy

fig = plt.figure(figsize=(7.2, 8.6))
gs = gridspec.GridSpec(3, 2, height_ratios=[0.07, 1, 0.40], width_ratios=[1, 0.025], hspace=0.13, wspace=0.03,
                       left=0.115, right=0.90, top=0.94, bottom=0.075)
ax = fig.add_subplot(gs[1, 0]); axt = fig.add_subplot(gs[0, 0], sharex=ax); cax = fig.add_subplot(gs[1, 1])
c0 = 0
for xa, nc, sub in xs:
    r0 = 0
    for ya, nr, cl in ys:
        im = ax.pcolormesh(np.linspace(xa, xa + nc, nc + 1), np.linspace(ya, ya + nr, nr + 1),
                           np.ma.masked_invalid(S[r0:r0 + nr, c0:c0 + nc]), cmap=cmap, vmin=0, vmax=1,
                           shading="flat", rasterized=True)
        r0 += nr
    c0 += nc
ax.set_xlim(-0.5, x0 - gx + 0.5); ax.set_ylim(y0 - gy + 0.5, -0.5)
ax.set_xticks([]); ax.set_yticks([ya + nr / 2 for ya, nr, cl in ys])
ax.set_yticklabels([f"{cl.replace('_', ' ')}\n(n = {nr})" for ya, nr, cl in ys])
for sp in ax.spines.values(): sp.set_visible(False)
ax.tick_params(axis="y", length=0, pad=9)
for ya, nr, cl in ys: ax.add_patch(Rectangle((-3.0, ya), 2.2, nr, color=CL[cl], clip_on=False))
axt.set_ylim(0, 1); axt.axis("off")
for xa, nc, sub in xs:
    axt.add_patch(Rectangle((xa, 0), nc, 0.55, color=RG[sub.split(".")[0]]))
    shift = -2.0 if sub == "Region_1.1" else (2.0 if sub == "Region_1.2" else 0)
    axt.text(xa + nc / 2 + shift, 0.62, sub.replace("Region_", "R"), ha="center", va="bottom", fontsize=7)
cb = fig.colorbar(im, cax=cax); cb.set_label("Within-unit density (log-scaled, 0\u20131)"); cb.ax.tick_params(labelsize=7)
fig.patches.append(Rectangle((0.60, 0.965), 0.014, 0.011, transform=fig.transFigure, color="#2B2B2B"))
fig.text(0.62, 0.9705, "not cohesive (fewer than 3 genes or Q$_c$ < 0)", va="center", fontsize=7)

order = ["Clade_1", "Clade_2", "Clade_3"]
nc_share = R.groupby("Clade")["not_cohesive"].mean()
gsb = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[2, :], width_ratios=[1, 3.2], wspace=0.38)
a1 = fig.add_subplot(gsb[0]); a2 = fig.add_subplot(gsb[1])
a1.bar(range(3), [nc_share[c] * 100 for c in order], color=[CL[c] for c in order], edgecolor="black", linewidth=0.4)
a1.set_xticks(range(3)); a1.set_xticklabels(["Clade 1", "Clade 2", "Clade 3"], rotation=30, ha="right")
a1.set_ylabel("Not cohesive (% of cells)"); a1.set_ylim(0, 72)
for i, c in enumerate(order): a1.text(i, nc_share[c] * 100 + 1.5, f"{nc_share[c] * 100:.0f}", ha="center", fontsize=7)
Rl = pd.DataFrame({"Dataset": np.repeat(rows, len(cols)), "Unit": np.tile(cols, len(rows)), "score": S.ravel()})
Rl["Clade"] = Rl["Dataset"].map(clade_of)
bins = np.linspace(0, 1, 21)
for c in order:
    d = Rl[Rl.Clade == c]; h, _ = np.histogram(d["score"].dropna(), bins=bins)
    a2.step(bins, np.r_[h, h[-1]] / len(d) * 100, where="post", color=CL[c], lw=1.3, label=c.replace("_", " "))
a2.set_xlabel("Within-unit density (log-scaled, 0\u20131), cohesive cells"); a2.set_ylabel("Cells (% of clade)")
a2.legend(frameon=False, loc="upper left"); a2.set_xlim(0, 1); a2.margins(y=0.05)
a1.text(-0.55, 1.02, "B", transform=a1.transAxes, fontsize=9, fontweight="bold")
a2.text(-0.12, 1.02, "C", transform=a2.transAxes, fontsize=9, fontweight="bold")
fig.text(0.01, 0.955, "A", fontsize=9, fontweight="bold", va="bottom")
fig.savefig(os.path.join(out_dir, "FigureS8_scheme2.png"), dpi=400, bbox_inches="tight")

# numbers quoted in the text
coh = R[~R.not_cohesive]
um = coh.groupby(["Community", "Clade"])["dens"].mean().unstack()
print("not cohesive by clade:", nc_share.round(3).to_dict())
for a, b in [("Clade_1", "Clade_2"), ("Clade_1", "Clade_3")]:
    d = um[[a, b]].dropna(); r = d[b] / d[a]
    print(a, "vs", b, "units", len(d), "lower in", int((d[b] < d[a]).sum()), "median ratio", round(r.median(), 3))
    for reg in ["Region_1", "Region_2", "Region_3"]:
        dd = d[d.index.map(urm["Region"]) == reg]; rr = dd[b] / dd[a]
        print("   ", reg, len(dd), "lower in", int((dd[b] < dd[a]).sum()), "median ratio", round(rr.median(), 3))
pu = (1 - R.groupby("Community")["not_cohesive"].mean()).to_frame("cohesive_share")
pu["Region"] = pu.index.map(urm["Region"])
print("median share of datasets in which a unit is cohesive:", pu.groupby("Region")["cohesive_share"].median().round(3).to_dict())
coh = coh.assign(ratio=(coh.d_S_IG + coh.d_U_IG + coh.d_S_CG + coh.d_U_CG) / (coh.d_S_IM + coh.d_U_IM))
print("median outside/inside edge weight:", coh.groupby("Region")["ratio"].median().round(2).to_dict())

sc = pd.DataFrame(S, index=rows, columns=cols).reset_index().melt(id_vars="index", var_name="Unit", value_name="Density_scaled").rename(columns={"index": "Dataset"})
(R[["Dataset", "Community", "Clade", "Region", "SubRegion", "Valid_Nodes", "Possible_IM_Edges", "Modularity", "d_S_IM", "d_U_IM", "not_cohesive", "dens"]]
 .rename(columns={"Community": "Unit", "dens": "Density_weighted", "not_cohesive": "Not_cohesive"})
 .merge(sc, on=["Dataset", "Unit"])
 .to_csv(os.path.join(out_dir, "FigureS8_density_by_unit_dataset.csv"), index=False))
