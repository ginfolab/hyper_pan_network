# =====================================================================================
# 16_group_table.py  -  step 7 of the Figure 5 / Figure 6 pipeline
# Write the multi-unit groups (>= 2 units) as G1..Gk, numbered by size (number of units, largest first;
# ties keep pandas value_counts order, exactly as in the original code).
# Inputs : <OUT>/units_hyper.csv (step 4), <OUT>/work/group_memb_hyper_c8_u9_g4.csv (step 6)
# Output : <OUT>/groups_hyper_c8_u9_g4.csv  (group, unit, parent_module, n_genes, genes)
#          = group2_byNumber_hyper_c8_u9_g4.csv of the paper (65 groups, 214 units)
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
G.to_csv(f"{OUT}/groups_hyper_c8_u9_g4.csv", index=False)
print("groups:", G.group.nunique(), "| units in groups:", len(G), "| genes:", int(G.n_genes.sum()))
