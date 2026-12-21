# =====================================================================================
# 11_submodule_inputs.py  -  step 2 of the Figure 5 / Figure 6 pipeline
# For each of the 11 modules with > 20 genes, build the inputs of the submodule split:
#   * within-module transactions = AP clusters restricted to the module's genes
#   * maximal itemsets (>= 3 genes, support >= 15) and gene pairs (co-clustered >= 15 and >= 11 times)
#   * "mixed" seed units (p = 10 %): hyperedges and pairs at u = 15 sorted by U x length (ties: longer first),
#     the top 10 % taken greedily as non-overlapping seed units; every other gene is its own unit
#   * pairwise edges aggregated to those seed units (input of the merging step, 12_submodule_merge.R)
# Inputs : AP_info_all_0.5.txt (author's AP clustering table); <OUT>/work/module_gene_map.csv (step 1)
# Outputs: <OUT>/work/sub_in/{genes,hyper,pair}_*.csv, <OUT>/work/sub_units/units_<M>_p10.csv,
#          <OUT>/work/sub_units/H_<M>_p10.csv
# Run    : python 11_submodule_inputs.py      (pandas, numpy, pyfim 6.28; ~1 min)
# =====================================================================================
import os, itertools
import numpy as np, pandas as pd
import fim   # pyfim 6.28 built from the PyPI sdist (PYTHONPATH)

AP_FILE = os.environ["AP_FILE"]   # [U-sensitivity copy]
OUT = os.environ.get("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
W = os.path.join(OUT, "work"); assert os.path.exists(AP_FILE)
P_SEED = 10; U_SPLIT = int(os.environ.get("U_SPLIT", 15)); U_ATTACH2 = int(os.environ.get("U_ATTACH2", 11))   # [U-sensitivity copy]
import shutil
for d in ["sub_in", "sub_units"]:                     # start clean: files of an older run must not leak into step 12
    shutil.rmtree(os.path.join(W, d), ignore_errors=True); os.makedirs(os.path.join(W, d))

ap = pd.read_csv(AP_FILE, sep="\t")[["batch_cluster", "ID"]]
mgm = pd.read_csv(os.path.join(W, "module_gene_map.csv"))[["gene", "Module"]].drop_duplicates()
ms = mgm.groupby("Module").gene.nunique()
mods = sorted(ms.index, key=lambda m: int(m.split("_")[1]))
mods11 = [m for m in mods if ms[m] > 20]
print("modules:", len(mods), "| modules > 20 genes:", mods11)

def trans(universe):
    x = ap[ap.ID.isin(universe)]
    return [list(v) for _, v in x.groupby("batch_cluster").ID]

for M_ in mods11:
    gl = sorted(mgm[mgm.Module == M_].gene.unique()); gix = {g: i + 1 for i, g in enumerate(gl)}
    pd.DataFrame({"mi": range(1, len(gl) + 1), "gene": gl}).to_csv(f"{W}/sub_in/genes_{M_}.csv", index=False)
    T = [t for t in trans(set(gl)) if len(t) >= 2]
    pc = {}
    for t in T:
        for a, b in itertools.combinations(sorted(t), 2): pc[(a, b)] = pc.get((a, b), 0) + 1
    its = fim.fpgrowth([t for t in T if len(t) >= 3], target="m", supp=-U_SPLIT, zmin=3, report="a")
    pd.DataFrame([(k + 1, gix[g], 1, len(s), sup) for k, (s, sup) in enumerate(its) for g in s],
                 columns=["ei", "mi", "c", "d", "U"]).to_csv(f"{W}/sub_in/hyper_{M_}_u{U_SPLIT}.csv", index=False)
    for u in (U_SPLIT, U_ATTACH2):
        pe = [(k, v) for k, v in pc.items() if v >= u]
        pd.DataFrame([(k + 1, gix[g], 1, 2, v) for k, ((a, b), v) in enumerate(pe) for g in (a, b)],
                     columns=["ei", "mi", "c", "d", "U"]).to_csv(f"{W}/sub_in/pair_{M_}_u{u}.csv", index=False)

def gmap_of(M_): return pd.read_csv(f"{W}/sub_in/genes_{M_}.csv").set_index("mi").gene.to_dict()
def get_edges(method, M_, uu):
    H = pd.read_csv(f"{W}/sub_in/{method}_{M_}_u{uu}.csv"); g = gmap_of(M_)
    return [(grp.mi.map(g).tolist(), int(grp.U.iloc[0])) for _, grp in H.groupby("ei")] if len(H) else []

for M_ in mods11:
    mi2g = gmap_of(M_); gl = list(mi2g.values())
    E = get_edges("hyper", M_, U_SPLIT) + get_edges("pair", M_, U_SPLIT)
    Es = sorted(E, key=lambda e: (-(e[1] * len(e[0])), -len(e[0])))
    k = int(np.ceil(len(Es) * P_SEED / 100)); used = {}; nu = 0
    for genes, U_ in Es[:k]:
        if any(g in used for g in genes): continue
        nu += 1
        for g in genes: used[g] = nu
    for g in gl:
        if g not in used: nu += 1; used[g] = nu
    unit_of_mi = {mi: used[g] for mi, g in mi2g.items()}
    pd.DataFrame({"mi": list(unit_of_mi), "unit": list(unit_of_mi.values())}).to_csv(f"{W}/sub_units/units_{M_}_p{P_SEED}.csv", index=False)
    # hyperedges + pairs at u = 15 (ei of pairs offset), aggregated to seed units
    Hh = pd.read_csv(f"{W}/sub_in/hyper_{M_}_u{U_SPLIT}.csv"); Hp = pd.read_csv(f"{W}/sub_in/pair_{M_}_u{U_SPLIT}.csv")
    off = Hh.ei.max() if len(Hh) else 0; Hc = pd.concat([Hh, Hp.assign(ei=Hp.ei + off)])
    Hu = (Hc.assign(unit=Hc.mi.map(unit_of_mi)).groupby(["ei", "unit"])
            .agg(c=("c", "sum"), d=("d", "first"), U=("U", "first")).reset_index()
            .rename(columns={"unit": "mi"})[["ei", "mi", "c", "d", "U"]])
    Hu.to_csv(f"{W}/sub_units/H_{M_}_p{P_SEED}.csv", index=False)
print("done")
