# =====================================================================================
# 13_unit_table.py  -  step 4 of the Figure 5 / Figure 6 pipeline
# Turn the merged seed units into submodules and build the final unit table (666 units):
#   * a merged group becomes a submodule if it has >= 3 genes and is smaller than the whole module;
#   * the remaining (periphery) genes of a split module are attached to a submodule with gene-pair
#     edges: first u = 15, then u = 11; a gene x goes to submodule b if the U-weighted share of its
#     edges that point into b (each edge's weight divided over its other genes) is > 0.5;
#     genes that are never attached are dropped (periphery);
#   * modules that are not split, and all modules <= 20 genes, stay as they are.
# Inputs : <OUT>/work/module_gene_map.csv (step 1), <OUT>/work/sub_in/* and sub_units/* (steps 2-3)
# Output : <OUT>/units_hyper.csv  (mi, unit, parent, n, genes)  = grp2_units_hyper.csv of the paper
# Run    : python 13_unit_table.py     (pandas, numpy; seconds)
# =====================================================================================
import os
import pandas as pd

OUT = os.environ.get("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
W = os.path.join(OUT, "work"); P, GAMMA = 10, 2
U_SPLIT = int(os.environ.get("U_SPLIT", 15)); U_ATTACH2 = int(os.environ.get("U_ATTACH2", 11))   # [U-sensitivity copy]
mgm = pd.read_csv(f"{W}/module_gene_map.csv")[["gene", "Module"]].drop_duplicates()
ms = mgm.groupby("Module").gene.nunique()
mods_all = sorted(ms.index, key=lambda m: int(m.split("_")[1]))
mods11 = [m for m in mods_all if ms[m] > 20]
gmap = {M_: pd.read_csv(f"{W}/sub_in/genes_{M_}.csv").set_index("mi").gene.to_dict() for M_ in mods11}

def get_edges(method, M_, uu):
    H = pd.read_csv(f"{W}/sub_in/{method}_{M_}_u{uu}.csv")
    return [(grp.mi.map(gmap[M_]).tolist(), int(grp.U.iloc[0])) for _, grp in H.groupby("ei")] if len(H) else []

def attach(method, M_, subs, per, uu, thr=0.5):
    core_of = {g: i for i, s in enumerate(subs) for g in s}; att = {}
    steps = [(1, uu)] + ([(2, U_ATTACH2)] if uu > U_ATTACH2 else [])
    for step, ux in steps:
        rem = [x for x in per if x not in att]
        if not rem: break
        inc = {x: [] for x in rem}
        for genes, U_ in get_edges(method, M_, ux):
            for x in genes:
                if x in inc: inc[x].append((genes, U_))
        for x in rem:
            w = {}; tot = 0
            for genes, U_ in inc[x]:
                wt = U_ ** 2 if method == "hyper" else U_; tot += wt; oth = [y for y in genes if y != x]
                for y in oth:
                    if y in core_of: w[core_of[y]] = w.get(core_of[y], 0) + wt / len(oth)
            if tot > 0 and w:
                b = max(w, key=w.get)
                if w[b] / tot > thr: att[x] = (b, step)
    return att

d = pd.concat([pd.read_csv(f"{W}/sub_units/memb_{M_}_p{P}_g{GAMMA}_U2.csv").assign(Module=M_) for M_ in mods11])
units = []
for M_, dd in d.groupby("Module"):
    um = pd.read_csv(f"{W}/sub_units/units_{M_}_p{P}.csv"); gp = um.assign(g=um.unit.map(dict(zip(dd.unit, dd.g))))
    subs = [{gmap[M_][i] for i in x.mi} for _, x in gp.groupby("g")]
    subs = [q for q in subs if len(q) >= 3 and len(q) < len(gmap[M_])]
    if not subs: units.append((M_, set(gmap[M_].values()), False)); continue
    per = set(gmap[M_].values()) - set().union(*subs); a1 = attach("pair", M_, subs, per, U_SPLIT)
    full = [set(q) for q in subs]
    for x_, (b, st) in a1.items(): full[b].add(x_)
    units += [(M_, q, True) for q in full]

mset_all = mgm.groupby("Module").gene.apply(set).to_dict()
rows = []; cnt = {}
for M_, s, isub in units:
    if isub: cnt[M_] = cnt.get(M_, 0) + 1; rows.append((f"{M_}_S{cnt[M_]}", M_, sorted(s)))
    else: rows.append((M_, M_, sorted(s)))
for M_ in mods_all:
    if M_ not in mods11: rows.append((M_, M_, sorted(mset_all[M_])))
T = pd.DataFrame([(i + 1, n, p, len(g), ";".join(g)) for i, (n, p, g) in enumerate(rows)], columns=["mi", "unit", "parent", "n", "genes"])
T.to_csv(f"{OUT}/units_hyper.csv", index=False)
print("units:", len(T), "| submodules:", int((T.unit != T.parent).sum()), "| genes kept:", int(T.n.sum()),
      "| periphery dropped:", mgm.gene.nunique() - int(T.n.sum()))
