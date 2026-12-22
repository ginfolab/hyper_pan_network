# Figure 1 redrawn in the style of the submitted figure (2026-12-22).
# Panel A: example of four datasets, six genes. Every U value is COUNTED from the toy networks/clusters below.
# Panel B: workflow; the network and hyperedge drawings of steps 2-5 are cropped from the submitted artwork.
# Usage: python Figure1_redraw.py Figure1B_original_artwork.png OUT_PREFIX      (needs matplotlib, shapely, pillow)
import sys, logging, itertools
from collections import Counter
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Polygon, Rectangle, Ellipse
from shapely.geometry import LineString, Polygon as SP
from PIL import Image
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
plt.rcParams.update({"font.family": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 7, "pdf.fonttype": 42})

P1 = dict(edges=[(1,4),(1,5),(4,5),(2,3),(3,6)], clusters=[(1,4,5),(2,3,6)], xy={1:(.30,.33),4:(.12,.11),5:(.50,.11),2:(.60,.36),3:(.88,.36),6:(.72,.13)})
P2 = dict(edges=[(1,4),(2,5),(5,6)],             clusters=[(1,4),(2,5,6)],   xy={1:(.28,.35),4:(.12,.12),2:(.62,.35),5:(.48,.12),6:(.86,.12)})
DATA = [P1, P2, P1, P2]
def pairs(groups): return Counter(tuple(sorted(p)) for g in groups for p in itertools.combinations(g, 2))
U_edge = Counter(e for d in DATA for e in d["edges"]); U_pair = pairs(c for d in DATA for c in d["clusters"])
hyp = [(1,4),(2,6),(1,4,5),(2,3,6),(2,5,6)]
U_hyp = {h: sum(any(set(h) <= set(c) for c in d["clusters"]) for d in DATA) for h in hyp}
print("edge-based U", dict(U_edge)); print("pair co-cluster U", dict(U_pair)); print("hyperedge U", U_hyp)
BLUE, PALE = "#8C9CC8", "#EEF3FB"
CC = [[("#C9D0EA","#4A5A96"),("#CDEFE6","#2E8B7A")],[("#3FA447","#1F6B27"),("#F6D3AE","#B06A2C")],[("#E3F3C4","#6E9A2E"),("#D5E8E2","#5B8478")],[("#FBF3C0","#B59A3A"),("#4B2E63","#2E1A40")]]

W, H = 7.2, 6.0
fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(0,H); ax.axis("off")
def T(x, y, s, **k): k.setdefault("ha","center"); k.setdefault("va","center"); return ax.text(x, y, s, zorder=k.pop("zorder",9), **k)
def box(x, y, w, h, fc="white", ec="#C5CFE6", lw=.8, r=.04, **k): ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle=f"round,pad=0,rounding_size={r}",fc=fc,ec=ec,lw=lw,**k))
def node(x, y, n, fc=PALE, ec=BLUE, r=.072):
    ax.add_patch(Circle((x,y), r, fc=fc, ec=ec, lw=1, zorder=6))
    dark = sum(int(fc[i:i+2],16) for i in (1,3,5)) < 330; T(x, y-.004, str(n), color="white" if dark else "#222", fontsize=7)
def arrow(x0, x1, y): ax.add_patch(FancyArrowPatch((x0,y),(x1,y),arrowstyle="-|>",mutation_scale=7,lw=1,color="#222",shrinkA=0,shrinkB=0))
def merge(x, y):
    ax.add_patch(Polygon([(x,y+.11),(x+.30,y),(x,y-.11),(x+.08,y)], fc="#222", ec="none")); T(x+.14, y+.20, "Merge")
BW, BH = 1.0, .47; YS = [5.02, 4.44, 3.86, 3.28]
def nets(x, col=False, stag=(0,0,0,0)):
    for k, (d, y) in enumerate(zip(DATA, YS)):
        X = x + stag[k]; box(X, y, BW, BH)
        for a, b in d["edges"]: ax.plot([X+d["xy"][a][0], X+d["xy"][b][0]], [y+d["xy"][a][1], y+d["xy"][b][1]], ls=(0,(3,2)), lw=.8, color="#777", zorder=3)
        for n, (u, v) in d["xy"].items():
            fc, ec = next(CC[k][i] for i, c in enumerate(d["clusters"]) if n in c) if col else (PALE, BLUE)
            node(X+u, y+v, n, fc, ec)
def weighted(x, y, xy, U, lab, hi=()):       # lab: {pair: position of its U label}; thick line = U 4
    for (a, b), u in U.items():
        (p, q), (r, s) = xy[a], xy[b]; hot = (a,b) in hi
        ax.plot([x+p,x+r],[y+q,y+s], lw=2.6 if u==4 else 1, color="#C0392B" if hot else "#555", zorder=3)
        if (a,b) in lab: T(x+lab[(a,b)][0], y+lab[(a,b)][1], f"U={u}", color="#C0392B" if hot else "#9A6420", zorder=5, bbox=dict(fc="white",ec="none",pad=.6))
    for n, (p, q) in xy.items(): node(x+p, y+q, n)

T(.10, 5.86, "A", fontsize=9, fontweight="bold"); B = dict(fontweight="bold")
T(.76, 5.68, "Individual\nco-expression networks", **B); nets(.20, stag=(0,.10,0,.10)); merge(1.42, 4.38)
T(2.38, 5.02, "Original pan-network\n(merged by edge)", **B); box(1.80, 3.90, 1.16, .90)
XY = {1:(.42,.62),4:(.22,.24),5:(.58,.24),2:(.66,.74),3:(1.03,.62),6:(.98,.24)}
weighted(1.80, 3.90, XY, U_edge, {(1,4):(.17,.48),(1,5):(.47,.42),(4,5):(.40,.11),(2,3):(.93,.79),(3,6):(1.02,.43),(2,5):(.75,.50),(5,6):(.78,.11)})
ax.plot([3.02]*2, [3.28,5.80], ls=(0,(9,9)), lw=1, color="#BBB")
T(3.66, 5.68, "Individual\nco-expression networks", **B); nets(3.16)
T(5.00, 5.68, "Clusters in each dataset\n(affinity propagation)", **B); nets(4.50, True)
for y in YS: arrow(4.20, 4.46, y+BH/2)
merge(5.57, 4.38)
# hyperedge panel
hx, hy = 5.95, 4.55; T(6.54, 5.68, "Hyperedge-based\npan-network", **B); box(hx, hy, 1.18, .94)
HX = {4:(.17,.66),1:(.17,.24),5:(.50,.42),2:(.80,.72),6:(.86,.40),3:(1.04,.62)}
def blob(ns, r, fc, ec, a, z):
    p = [(hx+HX[n][0], hy+HX[n][1]) for n in ns]; g = (LineString(p) if len(p)==2 else SP(p)).buffer(r)
    if len(p) > 2: g = g.buffer(.12).buffer(-.12)
    ax.add_patch(Polygon(list(g.exterior.coords), fc=fc, ec="none", alpha=a, zorder=z)); ax.add_patch(Polygon(list(g.exterior.coords), fc="none", ec=ec, lw=.8, zorder=z))
blob((1,4,5), .125, "#BDBDBD", "#8A8A8A", .7, 1); blob((2,5,6), .125, "#FBEFB5", "#C9A93A", .7, 1); blob((2,3,6), .115, "#C7D8F5", "#7D9AD0", .6, 2)
blob((1,4), .10, "#8E5A86", "#6B3A64", .75, 3); blob((2,6), .095, "#8E5A86", "#6B3A64", .75, 3)
for n, (u, v) in HX.items(): node(hx+u, hy+v, n, "#FFFFFF", "#555555")
T(hx+.44, hy+.70, f"U={U_hyp[(1,4)]}", color="#6B3A64"); T(hx+.42, hy+.14, f"U={U_hyp[(1,4,5)]}", color="#666")
T(hx+.56, hy+.87, f"U={U_hyp[(2,6)]}", color="#6B3A64"); T(hx+.72, hy+.20, f"U={U_hyp[(2,5,6)]}", color="#8A6E10"); T(hx+1.02, hy+.86, f"U={U_hyp[(2,3,6)]}", color="#4A6CB0")
# gene-pair panel
px, py = 5.95, 3.28; arrow_y = 4.52
ax.add_patch(FancyArrowPatch((6.54,4.53),(6.54,4.42),arrowstyle="-|>",mutation_scale=6,lw=1,color="#222",shrinkA=0,shrinkB=0))
T(6.54, 4.28, "Gene-pair network\n(datasets sharing a cluster)", **B); box(px, py, 1.18, .82)
PX = {1:(.42,.62),4:(.22,.27),5:(.58,.27),2:(.68,.70),3:(1.05,.62),6:(.98,.27)}
weighted(px, py, PX, U_pair, {(1,4):(.17,.49),(2,6):(.84,.49)}, hi=[(2,6)])
T(px+.59, py+.08, "thin lines: U=2", color="#555")

# ---------------- B ----------------
T(.10, 3.06, "B", fontsize=9, fontweight="bold")
art = Image.open(sys.argv[1]).convert("RGB"); k = art.width/1600
def crop(b, x, y, w):
    im = art.crop([int(v*k) for v in b]); h = w*im.height/im.width; ax.imshow(im, extent=(x,x+w,y,y+h), zorder=2, interpolation="lanczos", aspect="auto"); return h
for i in (3,2,1,0): ax.add_patch(Rectangle((.42-.05*i, 1.32+.05*i), .82, .92, fc="#E9F1FB", ec="#8FA9D3", lw=.8, zorder=4-i))
T(.83, 1.78, "Gene\nexpression file\n(TPM)", **B); T(.80, 2.50, "Sample"); T(.17, 1.90, "Gene", rotation=90)
for y1, rad in ((2.45,-.25),(1.80,-.1),(1.10,.2)):
    ax.add_patch(FancyArrowPatch((1.27,1.80),(1.60,y1),connectionstyle=f"arc3,rad={rad}",arrowstyle="-|>",mutation_scale=9,lw=1.8,color="#8593BC",shrinkA=0,shrinkB=0))
crop((432,46,552,150), 1.64, 2.18, .66); crop((432,180,552,282), 1.64, 1.33, .66)
T(1.97, 2.86, "Individual network 1"); T(1.97, 2.01, "Individual network 2")
crop((615,32,730,132), 2.52, 2.18, .66); crop((615,160,730,260), 2.52, 1.33, .66)
for x in (1.97, 2.85): T(x, 1.14, "\u2022 \u2022 \u2022", fontsize=9)
ax.plot([3.24,3.29,3.29,3.34,3.29,3.29,3.24],[2.80,2.76,1.94,1.90,1.86,1.10,1.06], color="#333", lw=.9)
crop((832,144,1020,292), 3.44, 1.42, 1.02); T(3.72, 2.62, "Hyperedge")
ax.add_patch(FancyArrowPatch((4.00,2.60),(4.08,2.24),connectionstyle="arc3,rad=-.3",arrowstyle="-|>",mutation_scale=7,lw=.9,ls=(0,(3,2)),color="#222"))
crop((1080,158,1238,258), 4.58, 1.58, .74)
def mod(x, y, w, h, fc, name, pts, cols, oval=False):
    if oval: ax.add_patch(Ellipse((x+w/2,y+h/2),w,h,fc=fc,ec="#777",lw=.8))
    else: box(x,y,w,h,fc=fc,ec="#777")
    P = [(x+u,y+v) for u,v in pts]; g = LineString(P).buffer(.075).buffer(.05).buffer(-.05)
    ax.add_patch(Polygon(list(g.exterior.coords), fc=cols, ec="#888", lw=.6, zorder=3))
    for p in P: ax.add_patch(Circle(p,.028,fc="#222",zorder=5))
    T(x+w/2, y+.09, name)
mod(5.52,2.02,.72,.62,"#FAFAFA","Module 1",[(.12,.27),(.16,.49),(.38,.49),(.42,.29),(.60,.26)],"#CFE6DC"); mod(5.52,1.28,.72,.62,"#E6EEF9","Module 2",[(.12,.48),(.24,.29),(.40,.46),(.60,.28)],"#C4D3E0")
mod(6.44,2.02,.60,.62,"#FEFAE3","Module 3",[(.12,.49),(.30,.30),(.48,.49)],"#EBDDCB"); mod(6.31,1.28,.45,.62,"#FDEDEA","Module 4",[(.11,.47),(.31,.50),(.29,.28)],"#F7DDB8")
mod(6.79,1.34,.37,.56,"#F1EBF4","",[(.21,.43),(.11,.27),(.25,.15)],"#EBD3D6",oval=True); T(6.95,1.24,"Module 5")
box(5.45,1.18,.82,1.62,fc="none",ec="#444",lw=.8,r=.02,ls="--"); box(6.29,1.12,.89,1.68,fc="none",ec="#444",lw=.8,r=.02,ls="--")
T(5.50,2.72,"Group A",ha="left"); T(6.34,2.72,"Group B",ha="left")
for x, s in [(.76,"1. Data\npre-processing"),(1.93,"2. Co-expression network\nof each dataset"),(2.90,"3. Clusters of\neach network"),(3.95,"4. Hyperedge-based\npan-network"),(4.95,"5. Core network\n(U cutoff)"),(6.32,"6. Detection of modules and groups\nin the core network")]:
    T(x, .86, s, va="top")
ax.set_ylim(.50, H); fig.set_size_inches(W, H-.50)
for e in ("png","pdf"): fig.savefig(f"{sys.argv[2]}.{e}", dpi=400)
