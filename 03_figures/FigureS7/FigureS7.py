# Figure S7: top regulators -> Figure 6 subregions -> functions (Sankey), from Additional file 2, Table S2
# Usage: python FigureS7.py "Additional file 2.xlsx" OUTDIR   (needs pandas, openpyxl, matplotlib)
# Rules as in the submitted figure: top 3 regulons per subregion by adjusted p; functions = all significant KEGG categories,
# or, where a subregion has none, KEGG modules, then TIGR, then COG. Each regulon-function pair of a subregion gets
# weight = -log10(p.adj regulon) - log10(p.adj function), rescaled to 1-5 over all pairs.
import sys, re, os
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, colorsys
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.colors import to_rgb
PRIORITY = ["KEGG", "Kmodule", "TIGR", "COG"]
NAMES = {"Folding": "Folding, sorting and degradation", "Biotin": "Biotin biosynthesis"}   # full names of two shortened terms
def load(f):
    x = pd.ExcelFile(f); s = [n for n in x.sheet_names if "S2" in n][0]
    d = pd.read_excel(x, s, header=None)
    h = [i for i in range(4) if "Node_ID" in d.iloc[i].astype(str).tolist()][0]
    d.columns = d.iloc[h]; d = d.iloc[h+1:].reset_index(drop=True); d["p.adjust"] = d["p.adjust"].astype(float)
    return d
def pairs(d, n=3):
    r = d[(d.Type == "Region") & d.Node_ID.astype(str).str.match(r"Region_\d\.\d")].copy()
    r["s"] = -np.log10(r["p.adjust"])
    g = r[r.Term_type == "Regulon"].copy(); g["Regulon"] = g.Description.str.replace("^Regulon:", "", regex=True)
    g = g.sort_values("s", ascending=False, kind="stable").drop_duplicates(["Node_ID", "Regulon"]).groupby("Node_ID").head(n)
    f = []
    for k, q in r[r.Term_type.isin(PRIORITY)].groupby("Node_ID"):
        t = next(t for t in PRIORITY if (q.Term_type == t).any()); q = q[q.Term_type == t].copy()
        q["Function"] = q.Description.str.extract(r"(?<=:)([^;]+)")[0].str.replace(r",.*", "", regex=True).str.strip(); q["Source"] = t
        f.append(q.sort_values("s", ascending=False, kind="stable").drop_duplicates("Function"))
    f = pd.concat(f)
    m = g[["Node_ID", "Regulon", "s", "p.adjust", "Count"]].merge(f[["Node_ID", "Function", "Source", "s", "p.adjust", "Count"]], on="Node_ID", suffixes=("_reg", "_fun"))
    raw = m.s_reg + m.s_fun; m["raw"] = raw; m["w"] = 1 + 4*(raw - raw.min())/(raw.max() - raw.min())
    return m
def order(m, col, sub):
    t = m.groupby([col, "Node_ID"]).raw.sum().reset_index().sort_values("raw", ascending=False).drop_duplicates(col)
    t["k"] = t.Node_ID.map(sub.index); return t.sort_values(["k", "raw"], ascending=[True, False])[col].tolist()
def shades(base, n):
    b = np.array(to_rgb(base)); lo = b + (1-b)*.5; hi = b*.7
    p = np.array([lo, b, hi]); x = np.linspace(0, 2, n) if n > 1 else [1]
    return [tuple(np.array([np.interp(v, [0, 1, 2], p[:, c]) for c in range(3)])) for v in x]
def draw(m, out):
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 8, "pdf.fonttype": 42})
    sub = sorted(m.Node_ID.unique()); regs, funs = order(m, "Regulon", sub), order(m, "Function", sub)
    col = {}
    for r, b in {"1": "#7876B1", "2": "#E18727", "3": "#0072B5"}.items():
        s = [x for x in sub if x.startswith("Region_"+r)]; col.update(dict(zip(s, shades(b, len(s)))))
    fig, ax = plt.subplots(figsize=(7.2, 6.4)); H = m.w.sum(); W = .055; X = {"r": .18, "s": .43, "f": .66}
    def strata(names, c):
        y = 0; o = {}
        for n in names: h = m[m[c] == n].w.sum(); o[n] = [y, y+h]; y += h
        return o
    R, S, F = strata(regs, "Regulon"), strata(sub, "Node_ID"), strata(funs, "Function")
    def ribbon(x0, x1, a0, a1, b0, b1, c):
        xm = (x0+x1)/2
        v = [(x0, a0), (xm, a0), (xm, b0), (x1, b0), (x1, b1), (xm, b1), (xm, a1), (x0, a1), (x0, a0)]
        ax.add_patch(PathPatch(Path(v, [1, 4, 4, 4, 2, 4, 4, 4, 79]), fc=c, ec="white", lw=.3, alpha=.8))
    for left, right, A, B, cl, cr in (("r", "s", R, S, "Regulon", "Node_ID"), ("s", "f", S, F, "Node_ID", "Function")):
        pa = {k: v[0] for k, v in A.items()}; pb = {k: v[0] for k, v in B.items()}; la, lb = list(A), list(B)
        g = m.groupby([cl, cr]).w.sum().to_dict(); pos = {}
        for a in la:
            for b in lb:
                if (a, b) in g: pos[(a, b)] = [pa[a], pa[a]+g[a, b]]; pa[a] += g[a, b]
        for b in lb:
            for a in la:
                if (a, b) in g:
                    ribbon(X[left]+W/2, X[right]-W/2, *pos[(a, b)], pb[b], pb[b]+g[a, b], col[a if cl == "Node_ID" else b]); pb[b] += g[a, b]
    for k, O in (("r", R), ("s", S), ("f", F)):
        for n, (a, b) in O.items(): ax.add_patch(Rectangle((X[k]-W/2, a), W, b-a, fc="#F3F3F3", ec="#666666", lw=.7))
    def spread(c, gap):                       # label positions at least one line apart
        y = np.array(c, float)
        for _ in range(4000):
            d = gap - np.diff(y); d[d < 0] = 0
            if d.max() < 1e-6: break
            y[:-1] -= d/2; y[1:] += d/2
            y = np.clip(y, gap*.3, H - gap*.3)
        return y
    gap = H*.0255
    for O, k, sgn, ha in ((R, "r", -1, "right"), (F, "f", 1, "left")):
        c = [(a+b)/2 for a, b in O.values()]
        for n, a, y in zip(O, c, spread(c, gap)):
            ax.plot([X[k]+sgn*W/2, X[k]+sgn*(W/2+.045)], [a, y], color="#888888", lw=.6)
            lab = n
            if k == "f":
                src = m[m.Function == n].Source.iloc[0]; lab = NAMES.get(n, n[0] + n[1:].lower() if src == "KEGG" else n) + {"KEGG": "", "Kmodule": "*", "TIGR": "\u2020", "COG": "\u2021"}[src]
            ax.text(X[k]+sgn*(W/2+.052), y, lab, ha=ha, va="center", fontsize=8)
    for n, (a, b) in S.items(): ax.text(X["s"], (a+b)/2, n.replace("Region_", ""), ha="center", va="center", fontsize=8, fontweight="bold")
    for k, t in (("r", "Top regulators"), ("s", "Subregions"), ("f", "KEGG functions")): ax.text(X[k], -H*.03, t, ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax.set_xlim(.03, .985); ax.set_ylim(H*1.03, -H*.075); ax.axis("off"); fig.subplots_adjust(0, 0, 1, 1)
    fig.savefig(os.path.join(out, "FigureS7.png"), dpi=400); fig.savefig(os.path.join(out, "FigureS7.pdf")); return fig
if __name__ == "__main__":
    m = pairs(load(sys.argv[1])); m.to_csv(os.path.join(sys.argv[2], "FigureS7_data.csv"), index=False); draw(m, sys.argv[2])
