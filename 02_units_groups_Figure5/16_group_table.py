# =====================================================================================
# 16_group_table.py  -  step 7 of the Figure 5 / Figure 6 pipeline
# Write the multi-unit groups (>= 2 units) as G1..Gk, numbered by size (number of units, largest first).
# The order of groups of equal size depends on the pandas version, so the names of the paper are stored in
# 05_data/units_and_groups.csv and are used when the groups are the same as there.
# Inputs : <OUT>/units_hyper.csv (step 4), <OUT>/work/group_memb_hyper_c8_u9_g4.csv (step 6)
# Output : <OUT>/groups_hyper_c8_u9_g4.csv  (group, unit, parent_module, n_genes, genes)
#          (65 groups, 214 units)
# Run    : python 16_group_table.py     (pandas, numpy; seconds)
# =====================================================================================
import os
import numpy as np, pandas as pd

OUT = os.environ.get("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
T = pd.read_csv(f"{OUT}/units_hyper.csv")
d = pd.read_csv(f"{OUT}/work/group_memb_hyper_c8_u9_g4.csv").sort_values("mi")
memb = d.g.values; sz = pd.Series(memb).value_counts(); multi = sz[sz >= 2].index
gl = [np.where(memb == k)[0] for k in multi]
out = []
for k, v in enumerate(sorted(gl, key=len, reverse=True), 1):
    for i in v: out.append((f"G{k}", T.unit.iloc[i], T.parent.iloc[i], T.n.iloc[i], T.genes.iloc[i]))
G = pd.DataFrame(out, columns=["group", "unit", "parent_module", "n_genes", "genes"])
REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "05_data", "units_and_groups.csv")
if os.path.exists(REF):
    P = pd.read_csv(REF).dropna(subset=["group"]); name = {frozenset(d.unit): g for g, d in P.groupby("group")}
    mine = {g: frozenset(d.unit) for g, d in G.groupby("group")}; same = set(mine.values()) == set(name)
    if same:
        G["group"] = [name[mine[g]] for g in G.group]; G = G.sort_values("group", key=lambda s: s.str[1:].astype(int), kind="stable")
    print("groups identical to the paper:", same)
G.to_csv(f"{OUT}/groups_hyper_c8_u9_g4.csv", index=False)
print("groups:", G.group.nunique(), "| units in groups:", len(G), "| genes:", int(G.n_genes.sum()))
