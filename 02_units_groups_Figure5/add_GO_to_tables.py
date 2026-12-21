"""Add GO enrichment to Supp. Tables S2 and S3 of Additional file 2.

S2: GO rows (Term_type "GO") are inserted after each node's existing rows, ordered by q value;
    nodes with GO terms only are appended at the end of their Type block. Existing rows unchanged.
S3: new column GO_Info (all significant GO terms of the node, by q value, "; "-separated).
    Representation / Final_Summary of existing rows are unchanged. Nodes with no significant term in
    the seven original categories but with significant GO terms get a new row whose Representation is
    their top GO term.
Usage: python add_GO_to_tables.py IN.xlsx GO_rows_named.csv OUT.xlsx
Works on the unit table (units, submodules, groups) and on a table of the original 617 modules.
"""
import sys, copy
import pandas as pd, openpyxl

src, go_csv, out = sys.argv[1:4]
go = pd.read_csv(go_csv)
go["Description"] = go["ID"] + ":" + go["Name"] + " (" + go["Ont"] + ")"
go = go.sort_values(["Node_ID", "qvalue", "pvalue", "ID"], kind="mergesort")

wb = openpyxl.load_workbook(src)
s5 = pd.read_excel(src, "Supp. Table S5", header=1)

def node_attrs(node, typ):
    """Group / Region / SubRegion for a node with no existing S2 row (same conventions as S2)."""
    if typ in ("Group", "Region"):
        return None, None, None
    col = "Module" if typ == "Module" else "Submodule"
    r = s5[s5[col] == node]
    if typ == "Module":   # the table of the original 617 modules has no Submodule column
        split = "Submodule" in s5.columns and r["Submodule"].notna().any()
        grp = "Split into submodules" if split else r["Group"].mode().iloc[0]
    else:
        grp = r["Group"].mode().iloc[0]
    sr = r["SubRegion"].dropna(); rg = r["Region"].dropna()
    return grp, (rg.mode().iloc[0] if len(rg) else None), (sr.mode().iloc[0] if len(sr) else None)

def copy_style(ws, src_row, dst_row, ncol):
    for c in range(1, ncol + 1):
        s, d = ws.cell(src_row, c), ws.cell(dst_row, c)
        if s.has_style:
            d.font = copy.copy(s.font); d.alignment = copy.copy(s.alignment)
            d.number_format = s.number_format; d.border = copy.copy(s.border); d.fill = copy.copy(s.fill)

# ---------------- S2 ----------------
ws = wb["Supp. Table S2"]
hdr = [c.value for c in ws[2]]
rows = [[c.value for c in r] for r in ws.iter_rows(min_row=3, max_row=ws.max_row)]
rows = [r for r in rows if any(v is not None for v in r)]
n_old = len(rows)
ix = {h: i for i, h in enumerate(hdr)}

def go_row(g, grp, reg, sub):
    r = [None] * len(hdr)
    vals = dict(Node_ID=g.Node_ID, Type=g.Type, Description=g.Description, Term_type="GO", qvalue=g.qvalue,
                Count=int(g.Count), Group=grp, Region=reg, geneID=g.geneID, ID=g.ID, GeneRatio=g.GeneRatio,
                BgRatio=g.BgRatio, pvalue=g.pvalue, **{"p.adjust": g["p.adjust"]}, SubRegion=sub)
    for k, v in vals.items(): r[ix[k]] = v
    return r

new = []; seen = set(); i = 0
types_order = []
while i < len(rows):
    node, typ = rows[i][ix["Node_ID"]], rows[i][ix["Type"]]
    j = i
    while j < len(rows) and rows[j][ix["Node_ID"]] == node and rows[j][ix["Type"]] == typ: j += 1
    block = rows[i:j]; new.extend(block); seen.add((node, typ))
    g = go[(go.Node_ID == node) & (go.Type == typ)]
    grp, reg, sub = block[0][ix["Group"]], block[0][ix["Region"]], block[0][ix["SubRegion"]]
    new.extend(go_row(r, grp, reg, sub) for _, r in g.iterrows())
    # end of a Type block: append GO-only nodes of this type
    if j == len(rows) or rows[j][ix["Type"]] != typ:
        only = go[(go.Type == typ) & ~go.Node_ID.isin([n for n, t in seen if t == typ])]
        for nd in sorted(only.Node_ID.unique()):
            grp, reg, sub = node_attrs(nd, typ)
            new.extend(go_row(r, grp, reg, sub) for _, r in only[only.Node_ID == nd].iterrows())
            seen.add((nd, typ))
    i = j
assert len(new) == n_old + len(go), (len(new), n_old, len(go))
for r_i, r in enumerate(new, start=3):
    for c_i, v in enumerate(r, start=1):
        ws.cell(r_i, c_i).value = v
    if r_i > n_old + 2: copy_style(ws, 3, r_i, len(hdr))
ws["A1"].value = ("Functional enrichment and pathway annotations for E. coli core network communities "
                  "(modules, submodules, groups and regions), including GO enrichment (Term_type = GO)")

# ---------------- S3 ----------------
ws3 = wb["Supp. Table S3"]
hdr3 = [c.value for c in ws3[2]]
while hdr3 and hdr3[-1] is None: hdr3.pop()   # drop empty trailing header cells (some tables have one)
rows3 = [[c.value for c in r][:len(hdr3)] for r in ws3.iter_rows(min_row=3, max_row=ws3.max_row)]
rows3 = [r for r in rows3 if any(v is not None for v in r)]
ix3 = {h: i for i, h in enumerate(hdr3)}
info = go.groupby(["Node_ID", "Type"])["Description"].apply(lambda s: "; ".join(s)).to_dict()
new3 = []; seen3 = set(); added = []
for k, r in enumerate(rows3):
    key = (r[ix3["Node_ID"]], r[ix3["Type"]]); seen3.add(key)
    new3.append(r + [info.get(key)])
    last_of_type = k == len(rows3) - 1 or rows3[k + 1][ix3["Type"]] != r[ix3["Type"]]
    if last_of_type:
        typ = r[ix3["Type"]]
        for nd in sorted({n for (n, t) in info if t == typ and (n, t) not in seen3}):
            g = go[(go.Node_ID == nd) & (go.Type == typ)].iloc[0]
            grp, reg, _ = node_attrs(nd, typ)
            row = [None] * len(hdr3)
            row[ix3["Node_ID"]] = nd; row[ix3["Type"]] = typ; row[ix3["Group"]] = grp; row[ix3["Region"]] = reg
            row[ix3["Representation"]] = g.Description
            row[ix3["Final_Summary"]] = g.Name[0].upper() + g.Name[1:] + " (GO only)"
            row[ix3["Best_qvalue"]] = float(go[(go.Node_ID == nd) & (go.Type == typ)].qvalue.min())
            new3.append(row + [info[(nd, typ)]]); seen3.add((nd, typ)); added.append((typ, nd))
hdr3 = hdr3 + ["GO_Info"]
gcol = len(hdr3)
ws3.cell(2, gcol).value = "GO_Info"; copy_style(ws3, 2, 2, 0)
s = ws3.cell(2, gcol - 1)
d = ws3.cell(2, gcol); d.font = copy.copy(s.font); d.alignment = copy.copy(s.alignment); d.border = copy.copy(s.border); d.fill = copy.copy(s.fill)
for r_i, r in enumerate(new3, start=3):
    for c_i, v in enumerate(r, start=1):
        ws3.cell(r_i, c_i).value = v
    if r_i > len(rows3) + 2: copy_style(ws3, 3, r_i, gcol - 1)
ws3.column_dimensions[openpyxl.utils.get_column_letter(gcol)].width = 60
# widen the title merge to the new column
for m in list(ws3.merged_cells.ranges):
    if m.min_row == 1: ws3.unmerge_cells(str(m))
ws3.merge_cells(start_row=1, start_column=1, end_row=1, end_column=gcol)
ws3["A1"].value = ("Functional enrichment and pathway annotations for E. coli core network communities summary "
                   "(modules, submodules, groups and regions), with significant GO terms (GO_Info)")
wb.save(out)
print("S2 rows", n_old, "->", len(new), "| S3 rows", len(rows3), "->", len(new3), "| GO-only nodes added to S3:", added)
