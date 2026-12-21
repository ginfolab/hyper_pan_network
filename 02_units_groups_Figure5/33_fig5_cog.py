# =====================================================================================
# 33_fig5_cog.py  -  Figure 5, step F3: COG annotation, final node table, COG comparison figures
# Method = the author's original module annotation (reproduced 617/617 colours in the original analysis,
# applied to the 666 units and the 65 multi-unit groups:
#   Strategy A: one-sided hypergeometric test against all 27,727 genes of Ec_gene2go (terms with > 10,000 genes
#     excluded = clusterProfiler maxGSSize 10000), BH, q-value with pi0 at lambda 0.05; COG categories with
#     q < 0.05 and Count >= 5 (Unknown/Other(s) removed); smallest q wins; if that is General/Hypothetical the
#     unit goes to B.
#   Strategy B (only if A gave nothing): most frequent valid COG among the unit's annotation rows (cog_anno of
#     Module_Gene_Region_Annotation), divided by the number of distinct genes, >= B_THRESHOLD.
#     Ties: category more frequent among units of the same group, then random (numpy default_rng(1)).
#   B_THRESHOLD = 0.60; 0.80 = original submission (used for panel a and COG_80).
# Colours: category_color_clean.txt (cog rows); short names: MBGD_anno.txt (first 15 characters + "...").
# Node-table colour columns:
#   SubRegion_color = SubRegion legend colours of the authors' Figure (PARAMETER SUBREGION_LEGEND below, read off the
#     authors' legend; 3.3 and 3.4 were missing in the old node file);  "white" -> "#FFFFFF" in Function_color,
#     SubRegion_color, Region_color.
# Inputs : Ec_gene2go, Ec_go2term (Annotation/), category_color_clean.txt (Gephi/Cyto/), MBGD_anno.txt;
#          <OUT>/work/module_gene_region_anno.csv (30_), <OUT>/work/fig5_nodes_layout.txt (32_),
#          <OUT>/units_hyper.csv, <OUT>/groups_hyper_c8_u9_g4.csv, <OUT>/Fig5_new_edges.txt;
#          Module(Cyto)_relation_node(最新修改label和颜色).txt (only for the check on the original 617 modules)
# Outputs: <OUT>/Fig5_new_nodes.txt (302 x 33), <OUT>/Fig5_group_COG_annotation.csv (65 groups),
#          <OUT>/Fig5_COG_original80.png, <OUT>/Fig5_COG_threshold60.png
#          printed check: original 617 modules, B 80% vs the colours of the authors' node file, and 80% -> 60% counts
# Run    : python 33_fig5_cog.py     (pandas, numpy, scipy, matplotlib 3.11.2; ~2-3 min)
# =====================================================================================
import os, glob, sys, collections
import numpy as np, pandas as pd
from scipy.stats import hypergeom
import matplotlib; matplotlib.use("Agg")
import matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle
from matplotlib.lines import Line2D

D = "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli"
G2GO, GO2T = f"{D}/Annotation/Ec_gene2go", f"{D}/Annotation/Ec_go2term"
COLTAB, MBGD = f"{D}/Gephi/Cyto/category_color_clean.txt", f"{D}/MBGD_anno.txt"
NODE_FILE = f"{D}/Gephi/Cyto/Module(Cyto)_relation_node(最新修改label和颜色).txt"   # original Figure 5 colours (check only)
OUT = os.environ.get("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
for f in [G2GO, GO2T, COLTAB, MBGD, NODE_FILE, f"{OUT}/work/module_gene_region_anno.csv", f"{OUT}/work/fig5_nodes_layout.txt",
          f"{OUT}/units_hyper.csv", f"{OUT}/groups_hyper_c8_u9_g4.csv", f"{OUT}/Fig5_new_edges.txt"]:
    assert os.path.exists(f), f"missing input: {f}"
B_THRESHOLD, B_ORIGINAL, A_Q, A_COUNT, MAX_GS = 0.60, 0.80, 0.05, 5, 10000
# PARAMETER (manual, from the authors' SubRegion legend of the original Figure 5)
SUBREGION_LEGEND = {"Region_1.1": "#FEE6CE", "Region_1.2": "#FDAE6B", "Region_1.3": "#FD8D3C", "Region_1.4": "#D94801",
                    "Region_2.1": "#C7E9C0", "Region_2.2": "#238B45", "Region_3.1": "#41B6C4", "Region_3.2": "#1D91C0",
                    "Region_3.3": "#225EA8", "Region_3.4": "#0C2C84"}

# ---- enrichment (strategy A) -----------------------------------------------------------
g2go = pd.read_csv(G2GO, sep="\t", header=None, names=["term", "gene"]).apply(lambda s: s.str.strip())
go2t = pd.read_csv(GO2T, sep="\t", header=None, names=["term", "name"]).apply(lambda s: s.str.strip())
U = set(g2go.gene); NUc = len(U)
t2g = g2go.groupby("term").gene.apply(set).to_dict(); tsize = {t: len(s) for t, s in t2g.items()}
gene2terms = g2go.groupby("gene").term.apply(set).to_dict(); tname = dict(zip(go2t.term, go2t.name))
big = {t for t, s in tsize.items() if s > MAX_GS}
def enricher(genes):
    genes = [g for g in set(genes) if g in U]; n = len(genes)
    if n == 0: return pd.DataFrame(columns=["term", "Count", "pvalue", "qvalue", "Description"])
    cnt = collections.Counter(t for g in genes for t in gene2terms.get(g, ()) if t not in big)
    terms = list(cnt); k = np.array([cnt[t] for t in terms]); M = np.array([tsize[t] for t in terms])
    p = hypergeom.sf(k - 1, NUc, M, n); m_ = len(p); o = np.argsort(p); bh = np.empty(m_)
    bh[o] = np.minimum.accumulate((p[o] * m_ / np.arange(1, m_ + 1))[::-1])[::-1]; bh = np.minimum(bh, 1)
    pi0 = min(1, np.mean(p >= 0.05) / (1 - 0.05)); q = np.minimum(1, pi0 * bh)
    return pd.DataFrame({"term": terms, "Count": k, "pvalue": p, "qvalue": q, "Description": [tname.get(t, t) for t in terms]})
ct = pd.read_csv(COLTAB, sep="\t"); ma = pd.read_csv(MBGD, sep="\t", quoting=3)
ct2 = ct[ct.dbname.str.contains("cog", case=False)].assign(color="#" + ct.color).drop_duplicates("dbname").set_index("dbname").color
MB_ = ma[ma.category.str.contains("cog", case=False)].copy()
MB_["anno_short"] = [d[:15] + "..." if len(d) > 15 else d for d in MB_.Descri.astype(str)]
MB_["color_name"] = MB_.category.map(ct2); MB_ = MB_[MB_.color_name.notna() & (MB_.color_name != "")]
MB_ = MB_[~MB_.Descri.astype(str).str.contains("Unknown|Others|unknown|Other|General|Hypothetical")].drop_duplicates("category").set_index("category")
VALID = set(MB_.index); cname = MB_.Descri.str.replace("_", " ").to_dict()

def annotate(unit_rows, groups, seed=1, B_thr=B_ORIGINAL, A_count=A_COUNT, A_q=A_Q):
    A_ = {}
    for u, d in unit_rows.items():
        r_ = enricher(d.Ec_clustid.unique())
        r_ = r_[(r_.Count >= A_count) & (r_.qvalue < A_q) & (~r_.Description.str.contains("Unknown|Others|unknown|Other"))]
        r_ = r_[r_.Description.str.contains("cog", case=False)]
        if len(r_) == 0: continue
        best = r_.sort_values(["qvalue", "pvalue"]).iloc[0].term
        if best in VALID: A_[u] = (best, "A")
    cand = []
    for u, d in unit_rows.items():
        dd = d[d.cog_anno.isin(VALID)]; tot = d.Ec_clustid.nunique()
        if not len(dd): continue
        c = dd.cog_anno.value_counts(); mx = c.max()
        for a, f in c.items():
            if f == mx and f / tot >= B_thr: cand.append((u, groups[u], a, f))
    out = dict(A_); C_ = pd.DataFrame(cand, columns=["u", "g", "a", "f"])
    if len(C_):
        gs = C_.drop_duplicates(["g", "u", "a"]).groupby(["g", "a"]).size().rename("gscore").reset_index(); C_ = C_.merge(gs, on=["g", "a"])
        C_["rnd"] = np.random.default_rng(seed).random(len(C_)); C_ = C_.sort_values(["u", "f", "gscore", "rnd"], ascending=[True, False, False, True]).drop_duplicates("u")
        for r_ in C_.itertuples():
            if r_.u not in out: out[r_.u] = (r_.a, "B")
    return pd.DataFrame([(u, *v) for u, v in out.items()], columns=["unit", "cog", "strategy"]).assign(Function_color=lambda x: x.cog.map(MB_.color_name))

# ---- units and groups ------------------------------------------------------------------
GMA = pd.read_csv(f"{OUT}/work/module_gene_region_anno.csv")
rows_mod = {M_: d for M_, d in GMA.groupby("Module")}
UTh = pd.read_csv(f"{OUT}/units_hyper.csv"); GRP = pd.read_csv(f"{OUT}/groups_hyper_c8_u9_g4.csv"); gof = dict(zip(GRP.unit, GRP.group))
rows_u = {}; grp_u = {}
for r_ in UTh.itertuples():
    genes = set(r_.genes.split(";"))
    rows_u[r_.unit] = GMA[(GMA.Module == r_.parent) & (GMA.Ec_clustid.isin(genes))] if r_.unit != r_.parent else rows_mod[r_.parent]
    grp_u[r_.unit] = gof.get(r_.unit, "Single_" + r_.unit)
NT = pd.read_csv(f"{OUT}/work/fig5_nodes_layout.txt", sep="\t")
figunits = NT.Node_name.tolist()
V80 = annotate(rows_u, grp_u).set_index("unit"); V60 = annotate(rows_u, grp_u, B_thr=B_THRESHOLD).set_index("unit")
gb = NT[NT.Group_box.notna() & (NT.Group_box != "")]
grp_rows = {g: pd.concat([rows_u[u] for u in d.Node_name]).drop_duplicates() for g, d in gb.groupby("Group_box")}
G80 = annotate(grp_rows, {g: g for g in grp_rows}).set_index("unit"); G60 = annotate(grp_rows, {g: g for g in grp_rows}, B_thr=B_THRESHOLD).set_index("unit")
new = [u for u in figunits if u in V60.index and u not in V80.index]

# ---- check on the original 617 modules (numbers quoted in Methods_COG_annotation.md) ------------------
N0 = pd.read_csv(NODE_FILE, sep="\t"); old_groups = GMA.drop_duplicates("Module").set_index("Module").Group.to_dict()
O80 = annotate(rows_mod, old_groups).set_index("unit"); O60 = annotate(rows_mod, old_groups, B_thr=B_THRESHOLD).set_index("unit")
agree = int((N0.Node_name.map(O80.Function_color).fillna("white").str.lower() == N0.Function_color.str.lower()).sum())
kept = int(sum(O60.cog.get(u) == O80.cog[u] for u in O80.index))
print(f"617 original modules: B 80% annotates {len(O80)}, colour = original node file for {agree}/617; B 60% annotates {len(O60)}; "
      f"{kept}/{len(O80)} of the 80% annotations unchanged at 60%")

# ---- final node table --------------------------------------------------------------------
NT["COG_term"] = np.nan; NT["COG_strategy"] = np.nan          # values set below
NT["SubRegion_color"] = NT.SubRegion.map(SUBREGION_LEGEND).fillna("white")
for c in ["SubRegion_color", "Region_color"]: NT[c] = NT[c].replace({"white": "#FFFFFF"})
cog60 = NT.Node_name.map(V60.cog)
NT["COG_term"] = cog60; NT["COG_strategy"] = NT.Node_name.map(V60.strategy)
NT["Function_color"] = cog60.map(MB_.color_name).fillna("#FFFFFF")
NT["anno_short"] = np.where(cog60.notna(), cog60.map(MB_.anno_short), NT.Node_Id.astype(str))
gc = NT.Group_box.map(G60.cog)
NT["Group_COG"] = gc; NT["Group_anno_short"] = gc.map(MB_.anno_short); NT["Group_Function_color"] = gc.map(MB_.color_name)
NT["COG_newly_annotated_60"] = NT.Node_name.isin(new)
NT.to_csv(f"{OUT}/Fig5_new_nodes.txt", sep="\t", index=False)
GA = pd.DataFrame({"Group": list(grp_rows), "units": [gb.Group_box.eq(g).sum() for g in grp_rows], "genes": [grp_rows[g].Ec_clustid.nunique() for g in grp_rows],
                   "COG_80": [G80.cog.get(g) for g in grp_rows], "COG_60": [G60.cog.get(g) for g in grp_rows]})
GA["COG_name_60"] = GA.COG_60.map(cname); GA["Function_color_60"] = GA.COG_60.map(MB_.color_name); GA["strategy_60"] = [G60.strategy.get(g) for g in grp_rows]
GA.to_csv(f"{OUT}/Fig5_group_COG_annotation.csv", index=False)

# ---- COG comparison figures ----
try:
    import matplotlib.font_manager as fm
    fdir = os.path.join(os.environ.get("CONDA_PREFIX") or sys.prefix, "fonts")
    if os.path.isdir(fdir):
        known = {f.fname for f in fm.fontManager.ttflist}
        for f in glob.glob(os.path.join(fdir, "*.ttf")):
            if f not in known: fm.fontManager.addfont(f)
except Exception:
    pass
mpl.rcParams.update({"font.family": "sans-serif", "font.size": 11, "axes.labelsize": 11, "axes.titlesize": 11, "legend.fontsize": 10,
    "xtick.labelsize": 9, "ytick.labelsize": 9, "axes.linewidth": 0.6, "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.size": 3, "ytick.major.size": 3, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.spines.top": False,
    "axes.spines.right": False, "axes.spines.left": True, "axes.spines.bottom": True, "axes.grid": False, "legend.frameon": False,
    "figure.dpi": 200, "savefig.dpi": 300, "savefig.bbox": "tight", "axes.titleweight": "normal", "axes.titlelocation": "left",
    "axes.labelweight": "normal", "lines.linewidth": 1.2, "patch.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42})
def nsize(s): return float(np.interp(s, [0, 39.3, 200], [22.6, 90.2, 100]))
E = pd.read_csv(f"{OUT}/Fig5_new_edges.txt", sep="\t")
wmap = {n: float(f"{nsize(s):.1f}") for n, s in zip(NT.Node, NT.Size)}       # node diameter as written in the XGMML
ECOL = {"Within_group": "#8C2D04", "Between_group": "#005824"}
def draw_cog(fn, V, Gv, title, highlight=frozenset()):
    xy = {r_.Node: (r_.x, -r_.y) for r_ in NT.itertuples()}
    fig, ax = plt.subplots(figsize=(16, 10))
    for g, d in NT[NT.Group.str.startswith("Group_")].groupby("Group"):
        pts = np.array([xy[n] for n in d.Node]); s = d.Node.map(wmap).values / 2
        x0_, y0_ = (pts[:, 0] - s).min() - 8, (pts[:, 1] - s).min() - 8; x1_, y1_ = (pts[:, 0] + s).max() + 8, (pts[:, 1] + s).max() + 8
        col = Gv.Function_color.get(g) if g in Gv.index else None
        ax.add_patch(FancyBboxPatch((x0_, y0_), x1_ - x0_, y1_ - y0_, boxstyle="round,pad=0,rounding_size=12",
                     fc=(mpl.colors.to_rgba(col, 0.35) if col else "#ececec"), ec=(col if col else "#c0c0c0"), lw=(1.2 if col else 0.5), zorder=0))
    for r_ in E.itertuples():
        (xa, ya), (xb, yb) = xy[r_.Node1], xy[r_.Node2]
        ax.plot([xa, xb], [ya, yb], color=ECOL[r_.Edge_type], lw=np.interp(r_.Edge_weight, [18, 308], [0.3, 3.5]), ls="-" if r_.Edge_type == "Within_group" else (0, (3, 2)), alpha=0.75, zorder=1)
    for r_ in NT.itertuples():
        hl = r_.Node_name in highlight
        ax.add_patch(Circle(xy[r_.Node], wmap[r_.Node] / 2, fc=V.Function_color.get(r_.Node_name, "#FFFFFF"), ec=("black" if hl else "#555"), lw=(1.6 if hl else 0.4), zorder=2))
        ax.text(*xy[r_.Node], str(r_.Node_Id), fontsize=3.2, ha="center", va="center", zorder=3)
    ax.set_aspect("equal"); ax.autoscale_view(); ax.axis("off"); ax.set_title(title, loc="left", fontsize=11)
    used = sorted(set(V.loc[[u for u in figunits if u in V.index]].cog) | set(Gv.cog))
    h = [Line2D([], [], marker="o", ls="", mfc=MB_.color_name[c], mec="#555", ms=8, label=cname[c]) for c in used]
    h += [Line2D([], [], marker="o", ls="", mfc="white", mec="#555", ms=8, label="No COG annotation")]
    if highlight: h += [Line2D([], [], marker="o", ls="", mfc="white", mec="black", mew=1.6, ms=8, label=f"Newly coloured at ≥60% (n = {len(highlight)})")]
    h += [mpl.patches.Patch(fc="#ececec", ec="#c0c0c0", label="Group box: fill = group COG colour; grey = group not annotated")]
    fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 0.0))
    fig.subplots_adjust(left=0.01, right=0.99, top=0.95, bottom=0.12)
    fig.savefig(fn, dpi=300); plt.close(fig)
n80 = sum(u in V80.index for u in figunits); n60 = sum(u in V60.index for u in figunits); g80 = len(G80); g60 = len(G60)
draw_cog(f"{OUT}/Fig5_COG_original80.png", V80, G80, f"a  Original rule (strategy B ≥80%): {n80} of 302 nodes and {g80} of 65 groups coloured")
draw_cog(f"{OUT}/Fig5_COG_threshold60.png", V60, G60, f"b  Strategy B ≥60%: {n60} of 302 nodes and {g60} of 65 groups coloured", highlight=frozenset(new))
print(f"units annotated: 80% {len(V80)}/666, 60% {len(V60)}/666 | Figure 5 nodes coloured: 80% {n80}/302, 60% {n60}/302 (new {len(new)})"
      f" | groups annotated: 80% {g80}/65, 60% {g60}/65 | strategy (60%, nodes): {NT.COG_strategy.value_counts().to_dict()}")
