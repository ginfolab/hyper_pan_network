"""Tables S2, S3 and S5 of Additional file 2 on the Figure 6 regions.
S5: SubRegion/Region of a gene = those of its unit in Figure 6 (empty if the unit is not in Figure 6).
S2/S3: Module and Submodule rows take the Figure 6 region of that unit (a split module has none; its submodules
carry it); Region rows are replaced by the enrichment of the new subregions (region_enrichment.R).
Usage: python update_tables_fig6_regions.py IN.xlsx units_666_genes.csv Unit_Region_Mapping_scheme2.txt
       new_enrichment.csv go-edit.obo OUT.xlsx [old_enrichment.csv]
The optional last file (enrichment on the regions in IN.xlsx) is a test: the rows built from it must equal IN's Region rows."""
import sys, copy, re
import pandas as pd, numpy as np, openpyxl
src, units, regmap, enr, obo, out = sys.argv[1:7]
U = pd.read_csv(units); R = pd.read_csv(regmap, sep="\t")
g2u = {g: u for u, gs in zip(U.unit, U.genes) for g in gs.split(";")}
SUB, REG = dict(zip(R.Unit, R.SubRegion)), dict(zip(R.Unit, R.Region))
order = {u: i for i, u in enumerate(R.Unit)}
wb = openpyxl.load_workbook(src)
def load(name):
    ws = wb[name]; hdr = [c.value for c in ws[2]]
    while hdr and hdr[-1] is None: hdr.pop()
    rows = [[c.value for c in r[:len(hdr)]] for r in ws.iter_rows(min_row=3)]
    return ws, hdr, [dict(zip(hdr, r)) for r in rows if any(v is not None for v in r)]
def store(ws, hdr, rows):
    last = ws.max_row
    for i in range(3, max(last, len(rows) + 2) + 1):
        for j, h in enumerate(hdr, 1):
            d = ws.cell(i, j); d.value = rows[i-3].get(h) if i - 3 < len(rows) else None
            if i > last and ws.cell(3, j).has_style: d._style = copy.copy(ws.cell(3, j)._style)
ws2, h2, s2 = load("Supp. Table S2"); ws3, h3, s3 = load("Supp. Table S3"); ws5, h5, s5 = load("Supp. Table S5")

# GO names: those already used in S2 first, then the ontology file
ns = {"biological_process": "BP", "molecular_function": "MF", "cellular_component": "CC"}; goname = {}; cur = None
for l in open(obo, encoding="utf-8"):
    l = l.rstrip("\n")
    if l.startswith("["): cur = None
    elif l.startswith("id: GO:"): cur = l[4:]
    elif cur and l.startswith("name: "): nm = l[6:]
    elif cur and l.startswith("namespace: "): goname[cur] = f"{cur}:{nm} ({ns.get(l[11:], '?')})"
used = {r["ID"]: r["Description"] for r in s2 if r["Term_type"] == "GO"}
def ttype(d):
    for k, v in [("tigr","TIGR"),("regulon","Regulon"),("cog","COG"),("kegg","KEGG"),("mbgd","MBGD"),("operon","Operon"),("kmodule","Kmodule")]:
        if k in d.lower(): return v
    return "GO"
from_obo = set()
def region_rows(f):
    e = pd.read_csv(f); rows = []
    for node in sorted(e.Node_ID.unique()):
        for kind in ("cat", "GO"):
            d = e[(e.Node_ID == node) & (e.kind == kind)].sort_values(["qvalue", "pvalue", "ID"] if kind == "GO" else ["qvalue"], kind="mergesort")
            for r in d.itertuples():
                if kind == "GO":
                    desc = used.get(r.ID) or goname[r.ID]
                    if r.ID not in used: from_obo.add(r.ID)
                else: desc = r.Description
                rows.append(dict(Node_ID=node, Type="Region", Description=desc, Term_type="GO" if kind == "GO" else ttype(desc), qvalue=r.qvalue,
                    Count=int(r.Count), geneID=r.geneID, ID=r.ID, GeneRatio=r.GeneRatio, BgRatio=r.BgRatio, pvalue=r.pvalue, **{"p.adjust": e.at[r.Index, "p.adjust"]}))
    return rows
def summary(rows):
    res = []
    for node in sorted({r["Node_ID"] for r in rows}):
        x = [r for r in rows if r["Node_ID"] == node]
        t = {k: [r["Description"] for r in x if r["Term_type"] == k] for k in ("TIGR","COG","KEGG","MBGD","Regulon","Operon","Kmodule","GO")}
        c = [r for r in x if r["Term_type"] != "GO"]
        rep = next((r["Description"] for r in c if r["Term_type"] in ("KEGG","TIGR","COG","MBGD")), None) or next(r["Description"] for r in c)
        core = next((re.sub(", prokaryotes and chloroplasts", "", t[k][0].split(":", 1)[1].split(";")[0]).strip() for k in ("KEGG","Kmodule","TIGR","COG") if t[k]), None)
        rg = t["Regulon"][0].split("Regulon:")[1].split(";")[0] if t["Regulon"] else None
        fs = (core or "Unknown Function") + f" (Regulated by {rg})" if rg else (core or "Uncharacterized/Unknown Function")
        res.append(dict(Node_ID=node, Type="Region", Representation=rep, Final_Summary=fs, Best_qvalue=min(r["qvalue"] for r in c),
                        **{k + "_Info": "; ".join(v) or None for k, v in t.items()}))
    return res
def same(a, b, keys):
    bad = []
    for x, y in zip(a, b):
        for k in keys:
            p, q = x.get(k), y.get(k)
            ok = np.isclose(p, q, rtol=1e-9, atol=0) if isinstance(p, (int, float)) and isinstance(q, (int, float)) else (re.sub(r"\s+;", ";", str(p)).strip() == re.sub(r"\s+;", ";", str(q)).strip())
            if not ok: bad.append((x["Node_ID"], k, p, q))
    return bad
if len(sys.argv) > 7:
    key = lambda r: (r["Node_ID"], r["ID"]); o = sorted((r for r in s2 if r["Type"] == "Region"), key=key); t = region_rows(sys.argv[7]); n = sorted(t, key=key)
    b = same(o, n, [h for h in h2 if h not in ("Group","Region","SubRegion","geneID")]); g = sum(set(x["geneID"].split("/")) != set(y["geneID"].split("/")) for x, y in zip(o, n))
    print("TEST S2 region rows", len(o), len(n), "| differing values", len(b), b[:3], "| gene lists differing", g)
    o3 = [r for r in s3 if r["Type"] == "Region"]; b = same(o3, summary(t), h3); print("TEST S3 region rows", len(o3), "| differing values", len(b), [(x[0], x[1]) for x in b][:12])
    from_obo.clear()
new2 = region_rows(enr); new3 = summary(new2)
def rank(r): return order.get(r["Node_ID"], 10**6)
keep = []
for ty in ("Module", "Submodule", "Group"):
    x = [r for r in s2 if r["Type"] == ty]
    if ty != "Group":
        for r in x: r["Region"], r["SubRegion"] = REG.get(r["Node_ID"]), SUB.get(r["Node_ID"])
        x.sort(key=rank)          # Figure 6 order; units not in Figure 6 follow in their previous order
    keep += x
n0 = len(s2); s2 = keep + new2
for r in s3:
    if r["Type"] in ("Module", "Submodule"): r["Region"] = REG.get(r["Node_ID"])
s3 = [r for r in s3 if r["Type"] != "Region"] + new3
for r in s5:
    u = g2u.get(r["Ec_clustid"]); r["SubRegion"], r["Region"] = SUB.get(u), REG.get(u)
store(ws2, h2, s2); store(ws3, h3, s3); store(ws5, h5, s5)
note = (" Regions and subregions are those of Figure 6 and are given for its 152 units (modules or submodules with at least five genes);"
        " a module split into submodules has no region of its own.")
for ws in (ws2, ws3): ws["A1"].value = ws["A1"].value.rstrip(". ") + "." + note
ws5["A1"].value = ws5["A1"].value.rstrip(". ") + "." + note + " The fields are empty for genes in units with fewer than five genes and for the 13 genes of split modules that belong to no submodule."
wb.save(out)
print("S2", n0, "->", len(s2), "| S3", len(s3), "| S5 genes with a region", sum(r["Region"] is not None for r in s5), "| GO names taken from the obo:", len(from_obo))
for r in new3: print(r["Node_ID"], "|", r["Representation"], "|", r["Final_Summary"])
