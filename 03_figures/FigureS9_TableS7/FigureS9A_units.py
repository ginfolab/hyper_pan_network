"""Figure S9A: composition of the 152 network units (>= 5 genes) by size-normalised modularity, per clade and region of Figure 6.
Usage: python FigureS9A_units.py <unit x dataset table> <units_666_genes.csv> <Unit_Region_Mapping_scheme2.txt> <Dataset_Clade_Mapping_scheme2.txt> <out folder>
unit x dataset table: columns Dataset, Community (unit), Valid_Nodes (unit genes in the network), Modularity (Qc of the unit in the top-5% network).
Not cohesive: fewer than 3 unit genes in the network, or Qc <= 0. Quartiles are taken over all cohesive unit-dataset pairs of Qc / size^1.525."""
import sys, os
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
tab, units, reg, cla, out = sys.argv[1:6]
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "pdf.fonttype": 42, "font.size": 8})
T = pd.read_csv(tab); size = pd.read_csv(units).set_index("unit").genes.str.split(";").str.len()
region = pd.read_csv(reg, sep="\t").set_index("Unit").Region; clade = pd.read_csv(cla, sep="\t").set_index("Dataset").Clade
T = T[T.Community.isin(region.index)].copy(); T["Region"] = T.Community.map(region); T["Clade"] = T.Dataset.map(clade); T["size"] = T.Community.map(size)
assert len(T) == len(region) * len(clade) == 152 * 106 and T[["Region", "Clade", "size"]].notna().all().all()
T["Q"] = T.Modularity / T["size"] ** 1.525; coh = (T.Valid_Nodes >= 3) & (T.Modularity > 0)
lim = T.Q[coh].quantile([.25, .5, .75]).values
lv = ["Not cohesive", "Low (0–25%)", "Medium-low (25–50%)", "Medium-high (50–75%)", "High (75–100%)"]
T["g"] = np.where(~coh, lv[0], np.array(lv[1:])[np.clip(np.searchsorted(lim, T.Q.fillna(-1).values), 0, 3)])
S = T.groupby(["Clade", "Region", "g"]).size().unstack(fill_value=0)[lv]; P = 100 * S.div(S.sum(axis=1), axis=0)
genes = T.drop_duplicates("Community").groupby("Region")["size"].agg(["sum", "count"]); nd = clade.value_counts()
d = P.round(2).add_suffix(" %").join(S.add_suffix(" n")).reset_index(); d["units"] = d.Region.map(genes["count"]); d["genes"] = d.Region.map(genes["sum"]); d["datasets"] = d.Clade.map(nd)
d.to_csv(os.path.join(out, "FigureS9A_units_data.csv"), index=False)
col = dict(zip(lv, ["#BDC3C7", "#AED6F1", "#5DADE2", "#2874A6", "#154360"])); txt = dict(zip(lv, ["black", "black", "black", "white", "white"])); INK = "#2C3E50"
fig, ax = plt.subplots(3, 3, figsize=(7.2, 6.2), sharex=True, sharey=True); fig.subplots_adjust(left=.13, right=.985, top=.955, bottom=.195, wspace=.05, hspace=.09)
for i, c in enumerate(["Clade_1", "Clade_2", "Clade_3"]):
    for j, r in enumerate(["Region_1", "Region_2", "Region_3"]):
        a = ax[i, j]; b = 0; w = .2 + .6 * genes["sum"][r] / genes["sum"].max()
        for k in lv[::-1]:
            v = P.loc[(c, r), k]; a.bar(0, v, w, bottom=b, color=col[k], edgecolor=INK, linewidth=.7)
            if v >= 6: a.text(0, b + v / 2, f"{v:.1f}", ha="center", va="center", color=txt[k], fontsize=8 if v >= 8.4 else 7, fontweight="bold")
            b += v
        a.set_xlim(-.5, .5); a.set_ylim(0, 100); a.set_xticks([]); a.set_yticks([0, 25, 50, 75, 100]); a.tick_params(labelsize=7, length=2.5, color=INK)
        for s in a.spines.values(): s.set_color(INK); s.set_linewidth(.8)
        if i == 2: a.set_xlabel(f"{r.replace('_', ' ')}\n({genes['count'][r]} units, {genes['sum'][r]} genes)", fontsize=9, fontweight="bold", color=INK, labelpad=4, linespacing=1.15)
        if j == 0: a.set_ylabel(f"{c.replace('_', ' ')} (n = {nd[c]})", fontsize=9, fontweight="bold", color=INK, labelpad=3)
fig.text(.018, .505, "Proportion of units (%)", rotation=90, va="center", ha="center", fontsize=10, fontweight="bold", color=INK)
fig.text(.018, .985, "A", fontsize=12, fontweight="bold", color="black", va="top", ha="center")
fig.legend([plt.Rectangle((0, 0), 1, 1, fc=col[k], ec=INK, lw=.7) for k in lv], lv, loc="lower center", bbox_to_anchor=(.56, .012), ncol=3, frameon=False, fontsize=8, title="Size-normalised modularity (quartiles)", title_fontproperties={"weight": "bold", "size": 8}, handlelength=1.4, handleheight=1.2, columnspacing=2, labelspacing=.35)
fig.savefig(os.path.join(out, "FigureS9A_units.png"), dpi=300); fig.savefig(os.path.join(out, "FigureS9A_units.pdf")); plt.close(fig)
print(P.round(1).to_string()); print("not cohesive, all regions (%):", (100 * (~coh).groupby(T.Clade).mean()).round(1).to_dict())
