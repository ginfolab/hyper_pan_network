# =====================================================================================
# 35_fig5_preview.py  -  Figure 5, step F5: preview PNG of the Cytoscape network
# Nodes at their true Cytoscape size, filled with Module_color_hex (the 11 split modules' colours, inherited by their
# submodules; light grey for Module_1/11/307; others white); grey rounded boxes = 65 multi-unit groups;
# brown solid = within-group edges, green dashed = between-group edges, line width 0.3-3.5 for Edge_weight 18-308.
# Labels: Node_Id. The original preview was drawn before the submodule IDs were changed from "k-j" to "k_j"
#, so this script draws "k-j" (PREVIEW_ID_SEP) to reproduce it; set it to "_" to match the node table.
# Matplotlib default rcParams (no figure style).
# Inputs : <OUT>/Fig5_new_nodes.txt, <OUT>/Fig5_new_edges.txt
# Output : <OUT>/Fig5_new_preview.png (16 x 9 in, 300 dpi, bbox tight)
# Run    : python 35_fig5_preview.py     (pandas, numpy, matplotlib 3.11.2; ~5 s)
# =====================================================================================
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle
OUT = os.environ.get("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
NODES = os.environ.get("FIG5_PREVIEW_NODES", f"{OUT}/Fig5_new_nodes.txt")     # override only for verification
PNG = os.environ.get("FIG5_PREVIEW_PNG", f"{OUT}/Fig5_new_preview.png")
PREVIEW_ID_SEP = "-"
for f in [NODES, f"{OUT}/Fig5_new_edges.txt"]: assert os.path.exists(f), f"missing input: {f}"
NT = pd.read_csv(NODES, sep="\t", dtype={"Node_Id": str}); ET_ = pd.read_csv(f"{OUT}/Fig5_new_edges.txt", sep="\t")
NT["Node_Id"] = NT.Node_Id.str.replace(r"^(\d+)_(\d+)$", r"\1" + PREVIEW_ID_SEP + r"\2", regex=True)
def nsize(s): return float(np.interp(s, [0, 39.3, 200], [22.6, 90.2, 100]))
ECOL = {"Within_group": "#8C2D04", "Between_group": "#005824"}
xy = {r_.Node: (r_.x, -r_.y) for r_ in NT.itertuples()}
fig, ax = plt.subplots(figsize=(16, 9))
for g, d in NT[NT.Group.str.startswith("Group_")].groupby("Group"):
    pts = np.array([xy[n] for n in d.Node]); s = d.Size.map(nsize).values / 2
    x0_, y0_ = (pts[:, 0] - s).min() - 8, (pts[:, 1] - s).min() - 8; x1_, y1_ = (pts[:, 0] + s).max() + 8, (pts[:, 1] + s).max() + 8
    ax.add_patch(FancyBboxPatch((x0_, y0_), x1_ - x0_, y1_ - y0_, boxstyle="round,pad=0,rounding_size=12", fc="#ececec", ec="#c0c0c0", lw=0.5, zorder=0))
for r_ in ET_.itertuples():
    (xa, ya), (xb, yb) = xy[r_.Node1], xy[r_.Node2]
    ax.plot([xa, xb], [ya, yb], color=ECOL[r_.Edge_type], lw=np.interp(r_.Edge_weight, [18, 308], [0.3, 3.5]), ls="-" if r_.Edge_type == "Within_group" else (0, (3, 2)), alpha=0.75, zorder=1)
for r_ in NT.itertuples():
    ax.add_patch(Circle(xy[r_.Node], nsize(r_.Size) / 2, fc=r_.Module_color_hex, ec="#555", lw=0.4, zorder=2))
    ax.text(*xy[r_.Node], r_.Node_Id, fontsize=3.2, ha="center", va="center", zorder=3)
ax.set_aspect("equal"); ax.autoscale_view(); ax.axis("off"); fig.savefig(PNG, dpi=300, bbox_inches="tight"); plt.close(fig)
print("preview written:", PNG)
