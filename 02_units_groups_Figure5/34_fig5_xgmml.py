# =====================================================================================
# 34_fig5_xgmml.py  -  Figure 5, step F4: Cytoscape XGMML (File > Import > Network from File)
# Writes Figure5_new.xgmml with the following structure:
#   node: name, shared name, then the node-table columns (x, y, y_flip and the COG columns excluded; empty values
#         skipped; int -> integer, float -> real, bool -> boolean, else string), then the non-empty COG columns
#         anno_short, Function_color, COG_term, COG_strategy, Group_COG, Group_anno_short, Group_Function_color,
#         then COG_newly_annotated_60 (boolean), then <graphics>: ELLIPSE at (x, y), w = h = node size
#         (ModuLand mapping 0/39.3/200 genes -> 22.6/90.2/100), fill = Module_color_hex, label = Node_Id,
#         label font 12-30 (Size 2-138).
#   edge: name "<Node1> (<Edge_type>) <Node2>", interaction = Edge_type, all edge-table columns; width 1-12 for
#         Edge_weight 18-308; brown solid within group, green dashed between groups.
# Inputs : <OUT>/Fig5_new_nodes.txt (33_), <OUT>/Fig5_new_edges.txt (31_)
# Output : <OUT>/Figure5_new.xgmml
# Run    : python 34_fig5_xgmml.py     (pandas, numpy; < 1 s)
# =====================================================================================
import os, html
from xml.sax.saxutils import quoteattr
import numpy as np, pandas as pd
OUT = os.environ.get("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
for f in [f"{OUT}/Fig5_new_nodes.txt", f"{OUT}/Fig5_new_edges.txt"]: assert os.path.exists(f), f"missing input: {f}"
NT = pd.read_csv(f"{OUT}/Fig5_new_nodes.txt", sep="\t", dtype={"Node_Id": str}); ET_ = pd.read_csv(f"{OUT}/Fig5_new_edges.txt", sep="\t")
def nsize(s): return float(np.interp(s, [0, 39.3, 200], [22.6, 90.2, 100]))
def ewidth(w): return float(np.interp(w, [18, 308], [1, 12]))
def att(name, v):
    if pd.isna(v): return ""
    if isinstance(v, (bool, np.bool_)): return f'    <att name={quoteattr(name)} value="{int(v)}" type="boolean" cy:type="Boolean"/>\n'
    if isinstance(v, (int, np.integer)): return f'    <att name={quoteattr(name)} value="{int(v)}" type="integer" cy:type="Integer"/>\n'
    if isinstance(v, (float, np.floating)): return f'    <att name={quoteattr(name)} value="{float(v)}" type="real" cy:type="Double"/>\n'
    return f'    <att name={quoteattr(name)} value={quoteattr(str(v))} type="string" cy:type="String"/>\n'
TCOLS = ["anno_short", "Function_color", "COG_term", "COG_strategy", "Group_COG", "Group_anno_short", "Group_Function_color"]
skip = {"x", "y", "y_flip", "COG_newly_annotated_60", *TCOLS}
out = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n',
       '<graph id="1" label="Figure5_new" directed="0" cy:documentVersion="3.0" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:cy="http://www.cytoscape.org" xmlns="http://www.cs.rpi.edu/XGMML">\n',
       '  <att name="name" value="Figure5_new" type="string" cy:type="String"/>\n']
nid = {}
for i, r in enumerate(NT.itertuples(index=False), start=1):
    d = r._asdict(); nid[d["Node"]] = i
    out.append(f'  <node id="{i}" label={quoteattr(d["Node"])}>\n')
    out.append(att("name", d["Node"])); out.append(att("shared name", d["Node"]))
    for k, v in d.items():
        if k not in skip: out.append(att(k, v))
    for c in TCOLS:
        if not pd.isna(d[c]) and str(d[c]) != "":
            out.append(f'    <att name="{c}" value="{html.escape(str(d[c]), quote=True)}" type="string" cy:type="String"/>\n')
    out.append(f'    <att name="COG_newly_annotated_60" value="{int(bool(d["COG_newly_annotated_60"]))}" type="boolean" cy:type="Boolean"/>\n')
    s = nsize(d["Size"])
    out.append(f'    <graphics type="ELLIPSE" x="{d["x"]}" y="{d["y"]}" w="{s:.1f}" h="{s:.1f}" fill="{d["Module_color_hex"]}" outline="#555555" width="1.0">\n')
    out.append(f'      <att name="NODE_LABEL" value={quoteattr(str(d["Node_Id"]))} type="string" cy:type="String"/>\n')
    out.append(f'      <att name="NODE_LABEL_FONT_SIZE" value="{int(np.interp(d["Size"], [2, 138], [12, 30]))}" type="string" cy:type="String"/>\n')
    out.append('    </graphics>\n  </node>\n')
for j, r in enumerate(ET_.itertuples(index=False), start=len(NT) + 1):
    d = r._asdict(); a, b = nid[d["Node1"]], nid[d["Node2"]]
    lab = f'{d["Node1"]} ({d["Edge_type"]}) {d["Node2"]}'
    out.append(f'  <edge id="{j}" label={quoteattr(lab)} source="{a}" target="{b}" cy:directed="0">\n')
    out.append(att("name", lab)); out.append(att("shared name", lab)); out.append(att("interaction", d["Edge_type"])); out.append(att("shared interaction", d["Edge_type"]))
    for k, v in d.items(): out.append(att(k, v))
    colr = "#8C2D04" if d["Edge_type"] == "Within_group" else "#005824"; lt = "SOLID" if d["Edge_type"] == "Within_group" else "EQUAL_DASH"
    out.append(f'    <graphics width="{ewidth(d["Edge_weight"]):.2f}" fill="{colr}">\n')
    out.append(f'      <att name="EDGE_LINE_TYPE" value="{lt}" type="string" cy:type="String"/>\n')
    out.append(f'      <att name="EDGE_STROKE_UNSELECTED_PAINT" value="{colr}" type="string" cy:type="String"/>\n')
    out.append('    </graphics>\n  </edge>\n')
out.append('</graph>\n')
open(f"{OUT}/Figure5_new.xgmml", "w", encoding="utf-8").write("".join(out))
import xml.etree.ElementTree as ET
t = ET.parse(f"{OUT}/Figure5_new.xgmml"); ns = {"x": "http://www.cs.rpi.edu/XGMML"}
print("XGMML well-formed; nodes", len(t.getroot().findall("x:node", ns)), "edges", len(t.getroot().findall("x:edge", ns)))
