# =====================================================================================
# 31_fig5_edges.py  -  Figure 5, step F1: unit-pair edges from maximal hyperedges
# Rule: transactions = AP clusters restricted to the genes of the 666 units
# (>= 3 genes); maximal itemsets (pyfim fpgrowth, target "m", zmin 3) with support >= u.
# For every pair of units (A, B) hit by an itemset: Hyperedge_count = number of such itemsets;
# Edge_weight = max over itemsets of U * (c_A + c_B) (first itemset wins ties); the Best_* columns
# describe that itemset. Edge_type = Within_group if A and B are in the same multi-unit group.
#   u = 9  -> Fig5_new_edges.txt (740 edges; the Figure 5 edge table)
#   u = 11 -> work/fig5_edges_u11.csv (403 edges; only used as the starting layout in 32_, exactly as the
#             first Figure 5 draft was laid out with u = 11 before the edges were switched to u = 9)
# Layout_weight: 1.0 within group, 0.05 between groups (helper column for Cytoscape layouts).
# Inputs : AP_info_all_0.5.txt (raw), <OUT>/units_hyper.csv, <OUT>/groups_hyper_c8_u9_g4.csv (steps 13, 16)
# Run    : python 31_fig5_edges.py     (pandas, numpy, pyfim 6.28; ~5 s)
# =====================================================================================
import os, re, itertools
from collections import defaultdict
import numpy as np, pandas as pd, fim

AP_FILE = os.environ.get("AP_FILE", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "05_data", "AP_info_all_0.5.txt"))
OUT = os.environ.get("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
for f in [AP_FILE, f"{OUT}/units_hyper.csv", f"{OUT}/groups_hyper_c8_u9_g4.csv"]:
    assert os.path.exists(f), f"missing input: {f}"
os.makedirs(f"{OUT}/work", exist_ok=True)

def node_id(u):
    mm = re.match(r"Module_(\d+)(?:_S(\d+))?$", u)
    return f"S1_M{mm.group(1)}" + (f"_S{mm.group(2)}" if mm.group(2) else "")

ap = pd.read_csv(AP_FILE, sep="\t")[["batch_cluster", "ID"]]
UTh = pd.read_csv(f"{OUT}/units_hyper.csv"); GRP = pd.read_csv(f"{OUT}/groups_hyper_c8_u9_g4.csv")
g2u = {g: u for u, gs in zip(UTh.unit, UTh.genes) for g in gs.split(";")}
par = dict(zip(UTh.unit, UTh.parent)); gof = dict(zip(GRP.unit, GRP.group))
clus = [list(d.ID) for _, d in ap.groupby("batch_cluster")]
tr = [[g for g in cl if g in g2u] for cl in clus]; tr = [t for t in tr if len(t) >= 3]

def unit_edges(u_min):
    H = fim.fpgrowth(tr, target="m", supp=-u_min, zmin=3, report="a")
    agg = defaultdict(lambda: dict(n=0, w=0, U=0, cA=0, cB=0, d=0, genes=""))
    for items, U in H:
        cnt = defaultdict(int)
        for x in items: cnt[g2u[x]] += 1
        if len(cnt) < 2: continue
        for A, B in itertools.combinations(sorted(cnt), 2):
            r = agg[(A, B)]; r["n"] += 1; w = U * (cnt[A] + cnt[B])
            if w > r["w"]: r.update(w=w, U=U, cA=cnt[A], cB=cnt[B], d=len(items), genes=";".join(sorted(items)))
    ED = pd.DataFrame([dict(A=a, B=b, **v) for (a, b), v in agg.items()])
    ED["sibling"] = [par[a] == par[b] for a, b in zip(ED.A, ED.B)]
    ED["Edge_type"] = np.where([gof.get(a) is not None and gof.get(a) == gof.get(b) for a, b in zip(ED.A, ED.B)],
                               "Within_group", "Between_group")
    return len(H), ED

def to_table(ED):
    return pd.DataFrame(dict(Node1=ED.A.map(node_id), Node2=ED.B.map(node_id), Edge_weight=ED.w, Hyperedge_count=ED.n,
        Best_U=ED.U, Best_cA=ED.cA, Best_cB=ED.cB, Best_length=ED.d, Edge_type=ED.Edge_type, Sibling=ED.sibling,
        Node1_name=ED.A, Node2_name=ED.B, Best_hyperedge_genes=ED.genes))

n11, E11 = unit_edges(11); to_table(E11).to_csv(f"{OUT}/work/fig5_edges_u11.csv", index=False)
n9, E9 = unit_edges(9); ET = to_table(E9)
ET["Layout_weight"] = np.where(ET.Edge_type == "Within_group", 1.0, 0.05)
ET.to_csv(f"{OUT}/Fig5_new_edges.txt", sep="\t", index=False)
print(f"u=11: {n11} maximal itemsets, {len(E11)} unit pairs | u=9: {n9} maximal itemsets, {len(ET)} unit pairs",
      ET.Edge_type.value_counts().to_dict(), "weight range", ET.Edge_weight.min(), ET.Edge_weight.max())
