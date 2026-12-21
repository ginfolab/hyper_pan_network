# Compare units, groups and clades rebuilt at U >= 12 / 15 / 18 with the published units (666),
# groups (65) and Figure 6 clades .
# Usage: python compare_U.py <published inputs dir> <published clade file> <out root> <result csv>
import sys, itertools, pandas as pd, numpy as np
from math import comb
def ari(a, b):   # adjusted Rand index (Hubert & Arabie), no sklearn needed
    t = pd.crosstab(pd.Series(list(a)), pd.Series(list(b))).values; n = t.sum()
    sij = sum(comb(int(x), 2) for x in t.ravel()); sa = sum(comb(int(x), 2) for x in t.sum(1)); sb = sum(comb(int(x), 2) for x in t.sum(0))
    e = sa * sb / comb(int(n), 2); mx = (sa + sb) / 2
    return (sij - e) / (mx - e)
I, CL, R, OUTF = sys.argv[1:5]
pu = pd.read_csv(f"{I}/units_666_genes.csv"); pg = pd.read_csv(f"{I}/groups_65_units.csv")
pclade = pd.read_csv(CL, sep="\t")
def sets(df, key, col="genes"): return {k: set(";".join(v[col]).split(";")) for k, v in df.groupby(key)}
def best_j(A, B):
    out = {}
    for k, a in A.items():
        out[k] = max((len(a & b) / len(a | b) for b in B.values() if a & b), default=0)
    return out
def pairs(S):
    p = set()
    for s in S.values(): p |= set(itertools.combinations(sorted(s), 2))
    return p
PU = {r.unit: set(r.genes.split(";")) for r in pu.itertuples()}; PG = sets(pg, "group"); Ppairs = pairs(PG)
pg_genes = set().union(*PG.values())
rows = []
for lab in ["U15_published", "U15_rebuilt", "U12_rebuilt", "U18_rebuilt"]:
    O = f"{R}/{lab}"
    nu = pd.read_csv(f"{O}/units_hyper.csv"); ng = pd.read_csv(f"{O}/groups_hyper_c8_u9_g4.csv")
    NU = {r.unit: set(r.genes.split(";")) for r in nu.itertuples()}; NG = sets(ng, "group")
    exact_u = len({frozenset(s) for s in PU.values()} & {frozenset(s) for s in NU.values()})
    ju = best_j(PU, NU); jg = best_j(PG, NG); jg_rev = best_j(NG, PG)
    Npairs = pairs(NG); ng_genes = set().union(*NG.values())
    sh = sorted(pg_genes & ng_genes)
    gp = {g: k for k, s in PG.items() for g in s}; gn = {g: k for k, s in NG.items() for g in s}
    g1 = PG["G1"]; g1best = max(NG.items(), key=lambda kv: len(g1 & kv[1]) / len(g1 | kv[1]))
    row = dict(run=lab, units=len(NU), units_5plus=int((nu.n >= 5).sum()), submodules=int((nu.unit != nu.parent).sum()) if "parent" in nu else np.nan,
         units_exact=exact_u, units_J50=np.mean([v >= 0.5 for v in ju.values()]),
         groups=len(NG), genes_in_groups=len(ng_genes), shared_grouped_genes=len(sh),
         groups_J50=np.mean([v >= 0.5 for v in jg.values()]), groups_J80=np.mean([v >= 0.8 for v in jg.values()]),
         groups_median_bestJ=np.median(list(jg.values())), new_groups_J50=np.mean([v >= 0.5 for v in jg_rev.values()]),
         pair_recall=len(Ppairs & Npairs) / len(Ppairs), pair_precision=len(Ppairs & Npairs) / len(Npairs),
         ARI_shared_genes=ari([gp[g] for g in sh], [gn[g] for g in sh]),
         G1_bestJ=len(g1 & g1best[1]) / len(g1 | g1best[1]), G1_genes=len(g1), G1_match_genes=len(g1best[1]))
    try:
        c = pd.read_csv(f"{O}/clade_Dataset_Clade.csv"); m = pclade.merge(c, on="Dataset", suffixes=("_pub", "_new"))
        row.update(clade_sizes="/".join(str(x) for x in c.Clade.value_counts().sort_index()),
                   clade_ARI=ari(m.Clade_pub, m.Clade_new),
                   clade_same_label=float((m.Clade_pub.str[-1] == m.Clade_new.str[-1]).mean()),
                   clade_C1C2_moves=int(((m.Clade_pub.str[-1].isin(["1","2"])) & (m.Clade_pub.str[-1] != m.Clade_new.str[-1])).sum()))
        tab = pd.crosstab(m.Clade_pub, m.Clade_new); tab.to_csv(f"{O}/clade_crosstab_vs_published.csv")
    except FileNotFoundError: pass
    rows.append(row)
res = pd.DataFrame(rows); res.to_csv(OUTF, index=False); pd.set_option("display.width", 250); print(res.T)
