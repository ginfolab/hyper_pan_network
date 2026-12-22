# =====================================================================================
# Figure5_from_cys.py  -  Figure 5 (A-C) drawn from the user's own Cytoscape session
#
# Layout, node sizes, node labels, edge widths, edge colours/line types and group boxes are read
# unchanged from the session's network view (the user's latest Figure 5A, "Figure5_groups.cys",
# 2026-12-22, view "Figure5_new"). Only the node fill differs between panels:
#   A  Module_color_hex  - submodules of the 11 largest modules coloured by parent module; Modules 1, 11,
#                          44, 179 and 307 in light grey; other units white (as in the session's style)
#   B  Function_color    - COG category of each unit (strategy A enrichment, else >= 60% of the unit's genes;
#                          column COG_term of the session), white = no category
#   C  Figure 6 subregion - read from Unit_Region_Mapping_scheme2.txt (the 152 units of Figure 6);
#                          units not in Figure 6 are white (checked: all 179 have 2-4 genes).
#      The session's own Region / SubRegion columns are the OLD regions and are NOT used.
# Usage : python Figure5_from_cys.py <session.cys> <Unit_Region_Mapping_scheme2.txt> <OUT_DIR>
# Output: <OUT_DIR>/Figure5_new.png (300 dpi) and .pdf (vector), Figure5_node_colours.csv (per unit: group,
#         COG term, Figure 6 subregion and the three fill colours, for import into Cytoscape)
# Needs : Python >= 3.8, pandas, numpy, matplotlib (tested with matplotlib 3.11.2)
# =====================================================================================
import sys, os, io, re, csv, zipfile
import xml.etree.ElementTree as ET
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, Patch
from matplotlib.lines import Line2D
from matplotlib.collections import LineCollection

NS = {"x": "http://www.cs.rpi.edu/XGMML", "cy": "http://www.cytoscape.org"}
CY = "{http://www.cytoscape.org}"

# Figure 6 subregion colours (oranges = Region 1, greens = Region 2, blues = Region 3; light -> dark by subregion)
SUBREGION_COL = {"Region_1.1": "#FDBE85", "Region_1.2": "#FD8D3C", "Region_1.3": "#E6550D", "Region_1.4": "#A63603",
                 "Region_2.1": "#A1D99B", "Region_2.2": "#41AB5D", "Region_2.3": "#005A32",
                 "Region_3.1": "#9ECAE1", "Region_3.2": "#4292C6", "Region_3.3": "#084594"}
# Short legend names of the COG functional categories (MBGD category ids; full names in Additional file 2, Table S4)
COG_SHORT = {"cog_1.1": "Amino acid transport & metab. (E)", "cog_1.2": "Nucleotide transport & metab. (F)",
             "cog_1.3": "Lipid transport & metab. (I)", "cog_1.4": "Coenzyme transport & metab. (H)",
             "cog_1.5": "Carbohydrate transport & metab. (G)", "cog_1.6": "Energy production & conversion (C)",
             "cog_1.7": "Inorganic ion transport & metab. (P)", "cog_2.1": "Replication & repair (L)",
             "cog_2.3": "Transcription (K)", "cog_2.5": "Translation & ribosome (J)",
             "cog_3.1": "Secretion & vesicular transport (U)", "cog_3.2": "Protein turnover & chaperones (O)",
             "cog_3.3": "Signal transduction (T)", "cog_3.4": "Cell wall/membrane biogenesis (M)",
             "cog_3.5": "Cell cycle & division (D)", "cog_3.6": "Cell motility (N)", "cog_3.7": "Defense mechanisms (V)"}
EDGE_INTRA, EDGE_INTER = "#8C2D04", "#005824"     # the session's edge colours (brown within group, green between)
BOX_FILL, BOX_ALPHA = "#969696", 50 / 255          # the session's compound-node fill (style default) and transparency
NODE_EDGE = "#555555"


def read_cytable(raw):
    rows = list(csv.reader(io.StringIO(raw.decode("utf-8"))))
    hdr = rows[1]
    return pd.DataFrame([r for r in rows[4:] if len(r) == len(hdr)], columns=hdr)


def read_session(cys):
    z = zipfile.ZipFile(cys)
    names = z.namelist()
    views = [n for n in names if "/views/" in n and n.endswith(".xgmml")]
    assert len(views) == 1, f"expected one network view, found {views}"
    shared = [n for n in names if "SHARED_ATTRS-org.cytoscape.model.CyNode" in n]
    assert len(shared) == 1, shared
    T = read_cytable(z.read(shared[0])).drop(columns=["x", "y", "y_flip"], errors="ignore")  # old layout columns
    root = ET.fromstring(z.read(views[0]))
    nodes, edges = [], []
    for nd in root.findall("x:node", NS):
        g = nd.find("x:graphics", NS)
        rec = {"suid": nd.get(CY + "nodeId"), "x": float(g.get("x")), "y": float(g.get("y"))}
        lk = g.find("x:att[@name='lockedVisualProperties']", NS)
        if lk is not None:
            for a in lk.findall("x:att", NS):
                rec[a.get("name")] = a.get("value")
        nodes.append(rec)
    for ed in root.findall("x:edge", NS):
        rec = {"label": ed.get("label")}
        lk = ed.find("x:graphics/x:att[@name='lockedVisualProperties']", NS)
        for a in lk.findall("x:att", NS):
            rec[a.get("name")] = a.get("value")
        edges.append(rec)
    V = pd.DataFrame(nodes).merge(T, left_on="suid", right_on="SUID", how="left", validate="1:1")
    assert V["shared name"].notna().all(), "view nodes without a table row"
    for c in ["NODE_WIDTH", "NODE_HEIGHT", "NODE_LABEL_FONT_SIZE"]:
        V[c] = pd.to_numeric(V[c], errors="coerce")
    V["is_box"] = ~V["shared name"].str.startswith("S1_")
    E = pd.DataFrame(edges)
    m = E.label.str.extract(r"^(\S+) \((Within_group|Between_group)\) (\S+)$")
    assert m.notna().all().all(), "unparsed edge label"
    E["a"], E["kind"], E["b"] = m[0], m[1], m[2]
    E["EDGE_WIDTH"] = E.EDGE_WIDTH.astype(float)
    return V, E


def unit_to_fig6(name):            # S1_M32_S3 -> Module_32_S3 ; S1_M19 -> Module_19
    return re.sub(r"^S1_M", "Module_", name)


def place_group_labels(B, U, E, pos, fs_units, canvas, char_w=0.68, reserved=()):
    """Greedy placement of the group labels (G#) at the side of each group box that covers the fewest nodes,
    other labels, other boxes and links. All in layout units (y down). Returns {group: (x, y, ha, va)}."""
    nodes = U[["x", "y"]].values; rad = U.NODE_WIDTH.values / 2
    seg = np.array([[pos[a], pos[b]] for a, b in zip(E.a, E.b)])
    t = np.linspace(0, 1, 25)[None, :, None]
    epts = (seg[:, 0][:, None, :] * (1 - t) + seg[:, 1][:, None, :] * t).reshape(-1, 2)   # points along the links
    boxes = {r.group: (r.x - r.NODE_WIDTH / 2, r.y - r.NODE_HEIGHT / 2, r.x + r.NODE_WIDTH / 2, r.y + r.NODE_HEIGHT / 2)
             for r in B.itertuples()}
    placed, out = list(reserved), {}
    order = B[B.is_group].assign(area=B.NODE_WIDTH * B.NODE_HEIGHT).sort_values("area", ascending=False)
    h = fs_units * 1.45; pad = 0.0             # label tab (text + its rounded background) touches its box
    for r in order.itertuples():
        txt = "G" + r.group.split("_")[1]
        w = (len(txt) * char_w + 0.3) * fs_units
        bx0, by0, bx1, by1 = boxes[r.group]
        cx = (bx0 + bx1) / 2
        cands = [(cx - w / 2, by0 - h - pad, 0.0)]   # (x0, y0) of the label rectangle, preference penalty
        for f in np.linspace(0, 1, 7):            # along the top and bottom edges, outside and inside the box
            xx = bx0 + f * max(bx1 - bx0 - w, 0)
            cands += [(xx, by0 - h - pad, 0.1), (xx, by0 + 2, 0.3), (xx, by1 + pad, 0.5), (xx, by1 - h - 2, 0.6)]
        cands += [(bx0 - w - pad, (by0 + by1) / 2 - h / 2, 1.0), (bx1 + pad, (by0 + by1) / 2 - h / 2, 1.0)]
        best = None
        for x0, y0, pref in cands:
            x1, y1 = x0 + w, y0 + h
            # nodes: overlap of the rectangle with each node's bounding square
            ox = np.clip(np.minimum(x1, nodes[:, 0] + rad) - np.maximum(x0, nodes[:, 0] - rad), 0, None)
            oy = np.clip(np.minimum(y1, nodes[:, 1] + rad) - np.maximum(y0, nodes[:, 1] - rad), 0, None)
            c_node = (ox * oy).sum() / (w * h)
            c_lab = sum(max(0, min(x1, a1) - max(x0, a0)) * max(0, min(y1, b1) - max(y0, b0))
                        for a0, b0, a1, b1 in placed) / (w * h)
            c_box = sum(max(0, min(x1, q[2]) - max(x0, q[0])) * max(0, min(y1, q[3]) - max(y0, q[1]))
                        for g, q in boxes.items() if g != r.group) / (w * h)
            m = 12.0                                # a label this close to another box reads as that box's
            c_near = sum(max(0, min(x1 + m, q[2]) - max(x0 - m, q[0])) * max(0, min(y1 + m, q[3]) - max(y0 - m, q[1]))
                         for g, q in boxes.items() if g != r.group) / ((w + 2 * m) * (h + 2 * m))
            c_edge = ((epts[:, 0] > x0) & (epts[:, 0] < x1) & (epts[:, 1] > y0) & (epts[:, 1] < y1)).sum()
            c_out = (x0 < canvas[0]) + (y0 < canvas[1]) + (x1 > canvas[2]) + (y1 > canvas[3])
            score = 90 * c_node + 60 * c_lab + 8 * c_box + 5 * c_near + 0.12 * c_edge + 50 * c_out + pref
            if best is None or score < best[0]:
                best = (score, x0, y0, x1, y1)
        _, x0, y0, x1, y1 = best
        placed.append((x0, y0, x1, y1))
        out[r.group] = (txt, (x0 + x1) / 2, (y0 + y1) / 2)
    return out


def build(cys, region_map, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    V, E = read_session(cys)
    U = V[~V.is_box].copy(); B = V[V.is_box].copy()
    U["fill_A"] = U.Module_color_hex.replace("", "#FFFFFF").str.upper()
    U["fill_B"] = U.Function_color.replace("", "#FFFFFF").str.upper()
    R = pd.read_csv(region_map, sep="\t")
    sub = dict(zip(R.Unit, R.SubRegion))
    U["Fig6_SubRegion"] = U["shared name"].map(lambda s: sub.get(unit_to_fig6(s), ""))
    U["fill_C"] = U.Fig6_SubRegion.map(lambda s: SUBREGION_COL.get(s, "#FFFFFF"))
    U["Size"] = U.Size.astype(int)
    B["group"] = B["shared name"].str.replace(r"^:", "", regex=True)
    B["is_group"] = B.group.str.startswith("Group_")
    pos = dict(zip(U["shared name"], zip(U.x, U.y)))

    # --- checks printed for the record -------------------------------------------------------
    cog_cols = U[U.COG_term != ""].groupby("COG_term").fill_B.unique()
    assert all(len(v) == 1 for v in cog_cols), "a COG term with two colours"
    assert set(cog_cols.index) <= set(COG_SHORT), set(cog_cols.index) - set(COG_SHORT)
    grey = sorted(U[U.fill_A == "#D3D3D3"].Parent_module.unique())
    print(f"view: {len(U)} units, {B.is_group.sum()} group boxes, {(~B.is_group).sum()} single-unit boxes, {len(E)} links "
          f"({(E.kind == 'Within_group').sum()} intra-group, {(E.kind == 'Between_group').sum()} inter-group)")
    print(f"A: coloured units {(U.fill_A != '#FFFFFF').sum()} (light grey: {grey});  B: units with a COG category "
          f"{(U.COG_term != '').sum()} in {len(cog_cols)} categories;  C: units in Figure 6 {(U.Fig6_SubRegion != '').sum()} "
          f"of {len(R)} (units with >= 5 genes not in Figure 6: {((U.Size >= 5) & (U.Fig6_SubRegion == '')).sum()}; "
          f"units < 5 genes in Figure 6: {((U.Size < 5) & (U.Fig6_SubRegion != '')).sum()})")
    print("C: units per subregion", U[U.Fig6_SubRegion != ""].Fig6_SubRegion.value_counts().sort_index().to_dict())

    # --- canvas extent ------------------------------------------------------------------------
    x0 = min((U.x - U.NODE_WIDTH / 2).min(), (B.x - B.NODE_WIDTH / 2).min()) - 30
    x1 = max((U.x + U.NODE_WIDTH / 2).max(), (B.x + B.NODE_WIDTH / 2).max()) + 30
    y0 = min((U.y - U.NODE_HEIGHT / 2).min(), (B.y - B.NODE_HEIGHT / 2).min()) - 30   # room for group labels
    y1 = max((U.y + U.NODE_HEIGHT / 2).max(), (B.y + B.NODE_HEIGHT / 2).max()) + 30
    W, H = x1 - x0, y1 - y0

    import logging
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    plt.rcParams.update({"font.family": ["Arial", "Liberation Sans", "DejaVu Sans"], "pdf.fonttype": 42,
                         "ps.fonttype": 42, "savefig.dpi": 300})
    FW = 7.2
    wA = FW; hA = wA * H / W
    gap, wB = 0.12, (FW - 0.12) / 2; hB = wB * H / W
    hLeg = 1.42
    upi = W / wA                                                      # layout units per inch in panel A
    key_box = (x0, y0, x0 + 1.45 * upi, y0 + 0.48 * upi)              # area kept for the link key (upper left)
    glab = place_group_labels(B, U, E, pos, fs_units=7 / (wA * 72 / W), canvas=(x0, y0, x1, y1),
                              reserved=[key_box])
    FH = 0.18 + hA + 0.22 + hB + hLeg
    fig = plt.figure(figsize=(FW, FH))

    def ax_at(left, top, w, h):          # inches from the top-left corner
        return fig.add_axes([left / FW, 1 - (top + h) / FH, w / FW, h / FH])

    axA = ax_at(0, 0.18, wA, hA)
    axB = ax_at(0, 0.18 + hA + 0.22, wB, hB)
    axC = ax_at(wB + gap, 0.18 + hA + 0.22, wB, hB)

    def draw(ax, fill, w_in, labels):
        pt_per_unit = w_in * 72 / W
        ax.set_xlim(x0, x1); ax.set_ylim(y1, y0); ax.set_aspect("equal"); ax.axis("off")
        for b in B.itertuples():                        # group boxes (compound nodes), as in the session
            ax.add_patch(FancyBboxPatch((b.x - b.NODE_WIDTH / 2, b.y - b.NODE_HEIGHT / 2), b.NODE_WIDTH, b.NODE_HEIGHT,
                                        boxstyle="round,pad=0,rounding_size=9", fc=BOX_FILL, alpha=BOX_ALPHA, ec="none",
                                        zorder=0))
        scale = max(pt_per_unit, 0.2)
        for kind, col, ls in [("Within_group", EDGE_INTRA, "-"), ("Between_group", EDGE_INTER, (0, (2.5, 1.5)))]:
            e = E[E.kind == kind]
            seg = [[pos[a], pos[b]] for a, b in zip(e.a, e.b)]
            lw = np.maximum(e.EDGE_WIDTH.values * scale, 0.3)
            ax.add_collection(LineCollection(seg, colors=col, linewidths=lw, linestyles=ls, zorder=1,
                                             capstyle="butt"))
        for n in U.itertuples():
            ax.add_patch(Circle((n.x, n.y), n.NODE_WIDTH / 2, fc=getattr(n, fill), ec=NODE_EDGE,
                                lw=0.3 if w_in > 4 else 0.2, zorder=2))
        if labels:
            for n in U.itertuples():
                d_pt = n.NODE_WIDTH * pt_per_unit
                fs = float(np.clip(0.95 * d_pt / (0.58 * max(len(n.NODE_LABEL), 2)), 3.3, 7.0))
                ax.text(n.x, n.y, n.NODE_LABEL, ha="center", va="center_baseline", fontsize=fs, zorder=3)
            for g, (txt, lx, ly) in glab.items():
                ax.text(lx, ly, txt, ha="center", va="center", fontsize=7, zorder=3, color="#333333",
                        bbox=dict(boxstyle="round,pad=0.15,rounding_size=0.3", fc=BOX_FILL, alpha=BOX_ALPHA, ec="none"))

    draw(axA, "fill_A", wA, True)
    draw(axB, "fill_B", wB, False)
    draw(axC, "fill_C", wB, False)
    for ax, L in [(axA, "A"), (axB, "B"), (axC, "C")]:
        fig.text(ax.get_position().x0, ax.get_position().y1 + 0.03 / FH, L, fontsize=9, fontweight="bold",
                 ha="left", va="bottom")

    # --- legends ------------------------------------------------------------------------------
    top_leg = 0.18 + hA + 0.22 + hB + 0.08
    axLB = ax_at(0, top_leg, wB, hLeg - 0.08); axLB.axis("off")
    cats = sorted(cog_cols.index, key=lambda c: [int(v) for v in c[4:].split(".")])
    hB_ = [Patch(fc=cog_cols[c][0], ec=NODE_EDGE, lw=0.3, label=COG_SHORT[c]) for c in cats]
    hB_.append(Patch(fc="#FFFFFF", ec=NODE_EDGE, lw=0.3, label="No category"))
    axLB.legend(handles=hB_, loc="upper left", ncol=2, fontsize=7, frameon=False, handlelength=1.0, handleheight=0.9,
                handletextpad=0.4, columnspacing=0.6, labelspacing=0.25, borderaxespad=0,
                title="COG category", title_fontsize=7, alignment="left")
    axLC = ax_at(wB + gap, top_leg, wB, hLeg - 0.08); axLC.axis("off")
    hC = []
    for r in ["1", "2", "3"]:
        subs = [s for s in SUBREGION_COL if s.startswith(f"Region_{r}.")]
        hC += [Patch(fc=SUBREGION_COL[s], ec=NODE_EDGE, lw=0.3, label=s.replace("Region_", "R")) for s in subs]
        hC += [Patch(fc="none", ec="none", label="")] * (4 - len(subs))
    lgC = axLC.legend(handles=hC, loc="upper left", ncol=3, fontsize=7, frameon=False, handlelength=1.0,
                      handleheight=0.9, handletextpad=0.4, columnspacing=1.0, labelspacing=0.25, borderaxespad=0,
                      title="Figure 6 subregion", title_fontsize=7, alignment="left")
    axLC.add_artist(lgC)
    axLC.legend(handles=[Patch(fc="#FFFFFF", ec=NODE_EDGE, lw=0.3, label="Fewer than 5 genes (not in Figure 6)")],
                loc="upper left", bbox_to_anchor=(0, 0.50), fontsize=7, frameon=False, handlelength=1.0,
                handleheight=0.9, handletextpad=0.4, borderaxespad=0)
    # key for the links and boxes (all panels), in the empty lower-right corner of panel A
    hA_ = [Line2D([], [], color=EDGE_INTRA, lw=1.0, label="Intra-group link"),
           Line2D([], [], color=EDGE_INTER, lw=1.0, ls=(0, (2.5, 1.5)), label="Inter-group link"),
           Patch(fc=BOX_FILL, alpha=BOX_ALPHA, ec="none", label="Group (G#) / single unit")]
    axA.legend(handles=hA_, loc="upper left", ncol=1, fontsize=7, frameon=False, handlelength=1.6,
               handleheight=0.9, handletextpad=0.4, labelspacing=0.25, borderaxespad=0.1)

    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(out_dir, f"Figure5_new.{ext}"))
    cols = ["shared name", "NODE_LABEL", "Group", "Size", "Module_color_hex", "COG_term", "Function_color",
            "Fig6_SubRegion", "fill_C"]
    U[cols].rename(columns={"shared name": "Node", "NODE_LABEL": "Label", "Module_color_hex": "Fill_A",
                            "Function_color": "Fill_B", "fill_C": "Fill_C"}).sort_values("Node") \
        .to_csv(os.path.join(out_dir, "Figure5_node_colours.csv"), index=False)
    return fig, (axA, axB, axC), U, B, E


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit("usage: python Figure5_from_cys.py <session.cys> <Unit_Region_Mapping_scheme2.txt> <OUT_DIR>")
    build(*sys.argv[1:4])
