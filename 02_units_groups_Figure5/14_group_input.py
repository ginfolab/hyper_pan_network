# =====================================================================================
# 14_group_input.py  -  step 5 of the Figure 5 / Figure 6 pipeline
# Hyperedges for the group layer (parameters c = 8, u = 9):
#   * participating units = units with <= 8 genes (cut c);
#   * transactions = AP clusters RESTRICTED to the genes of the participating units
#     (this restriction is essential: maximal itemsets are mined inside this gene universe);
#   * maximal itemsets with >= 3 genes and support >= 9 (pyfim fpgrowth, target "m");
#   * each itemset becomes one hyperedge; rows (ei, mi, c, d, U) = unit mi holds c of its d genes.
# Inputs : AP_info_all_0.5.txt; <OUT>/units_hyper.csv (step 4)
# Output : <OUT>/work/group_in/hyper_c8_u9.csv
# Run    : python 14_group_input.py     (pandas, pyfim 6.28; seconds)
# =====================================================================================
import os
import pandas as pd, fim

AP_FILE = os.environ.get("AP_FILE", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "05_data", "AP_info_all_0.5.txt"))
OUT = os.environ.get("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
CUT, U = 8, 9
os.makedirs(f"{OUT}/work/group_in", exist_ok=True)
ap = pd.read_csv(AP_FILE, sep="\t")[["batch_cluster", "ID"]]
mgm = pd.read_csv(f"{OUT}/work/module_gene_map.csv")
ap = ap[ap.ID.isin(set(mgm.gene))]                       # the 2,604 genes of the core network

def trans(universe):
    x = ap[ap.ID.isin(universe)]
    return [tuple(v) for _, v in x.groupby("batch_cluster").ID]

def build_H(unit_of, uu):
    T = [t for t in trans(set(unit_of)) if len(t) >= 3]
    its = fim.fpgrowth(T, target="m", supp=-uu, zmin=3, report="a"); rows = []
    for k, (s, sup) in enumerate(its):
        cnt = pd.Series([unit_of[g] for g in s]).value_counts()
        rows += [(k + 1, int(mi), int(c), len(s), int(sup)) for mi, c in cnt.items()]
    return pd.DataFrame(rows, columns=["ei", "mi", "c", "d", "U"])

T = pd.read_csv(f"{OUT}/units_hyper.csv")
part = T[T.n <= CUT]
uo = {g: mi for mi, gs in zip(part.mi, part.genes) for g in gs.split(";")}
H = build_H(uo, U); H.to_csv(f"{OUT}/work/group_in/hyper_c{CUT}_u{U}.csv", index=False)
print("participating units:", len(part), "| hyperedges:", H.ei.nunique(),
      "| touching >= 2 units:", int((H.groupby("ei").size() > 1).sum()))
