"""Tests behind the clade and subregion descriptions of Figure 6 (Supp. Tables S1 and S8).

Usage: python clade_subregion_tests.py <New_Escherichia_coli folder> <regdb.csv> [output folder]
  regdb.csv = RegulonDB/The latest annotation of RegulonDB genes.RDS exported to CSV in R:
      x <- readRDS(".../The latest annotation of RegulonDB genes.RDS"); write.csv(x[, !sapply(x, is.list)], "regdb.csv", row.names = FALSE)

Writes:
  Subregion_regulon_enrichment.csv     one-sided Fisher test of each RegulonDB regulon in each subregion
                                       (universe = 1,259 genes of the 152 units with >= 5 genes; BH over all pairs)
  Subregion_summary.csv                genes, median gene universality (U), share of poorly characterised genes
                                       (all MBGD COG classes in 'poorly characterized', cog_4.*), share without a
                                       KEGG pathway (kegg_98/99 only), units, median core-gene ratio
  Clade_branch_feature_enrichment.csv  curated dataset features vs clades and vs dendrogram branches
                                       (one-sided Fisher, BH within each family)
  Dataset_meanQ_mapping.csv            per dataset: clade, mean Q_c, share of active units, mapping rate, design axis
"""
import sys, os
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, kruskal, mannwhitneyu, spearmanr
from statsmodels.stats.multitest import multipletests

B = sys.argv[1].rstrip("/") + "/"
REG = sys.argv[2]
OUT = sys.argv[3] if len(sys.argv) > 3 else "."
os.makedirs(OUT, exist_ok=True)
F6 = B + "Figure6_scheme2_2026-12-17/"

# ---------- subregions ----------
reg = pd.read_csv(REG)
reg = reg[reg.Type == "Regulon"].copy()
reg["genes"] = reg.Term_clustid.str.split(", ").apply(set)
U = pd.read_csv(B + "FigureS9B_scheme2/inputs/units_666_genes.csv")
ur = pd.read_csv(F6 + "Unit_Region_Mapping_scheme2.txt", sep="\t")
ug = U.set_index("unit").genes.str.split(";").apply(set)
ur["genes"] = ur.Unit.map(ug)
sub_genes = {s: set().union(*g.genes) for s, g in ur.groupby("SubRegion")}
universe = set().union(*sub_genes.values())

rows = []
for s, G in sub_genes.items():
    rest = universe - G
    for _, r in reg.iterrows():
        T = r.genes & universe
        if len(T) < 3:
            continue
        a = len(G & T)
        b = len(G) - a; c = len(rest & T); d = len(rest) - c   # pairs with a = 0 are kept (p = 1) so that BH counts every test
        rows.append((s, r.Function_term, a, len(T), len(G), fisher_exact([[a, b], [c, d]], alternative="greater")[1]))
E = pd.DataFrame(rows, columns=["SubRegion", "Regulon", "hits", "regulon_in_universe", "subregion_genes", "p"])
E["q"] = multipletests(E.p, method="fdr_bh")[1]
E[E.hits > 0].sort_values(["SubRegion", "p"]).to_csv(f"{OUT}/Subregion_regulon_enrichment.csv", index=False)
print("regulon x subregion tests:", len(E))

gn = pd.read_csv(B + "Gephi/Escherichia_coli_single_network_node_U15Gephi.csv").set_index("id")["Weight"]
GU = pd.DataFrame([(r.Unit, r.SubRegion, r.Region, g) for _, r in ur.iterrows() for g in r.genes],
                  columns=["Unit", "SubRegion", "Region", "gene"])
GU["U"] = GU.gene.map(gn)
g2g = pd.read_csv(B + "Annotation/Ec_gene2go", sep="\t", header=None, names=["term", "gene"])
cog = g2g[g2g.term.str.startswith("cog")].groupby("gene").term.apply(set)
kg = g2g[g2g.term.str.startswith("kegg")].groupby("gene").term.apply(set)
GU["poor_cog"] = GU.gene.map(lambda g: all(t.startswith("cog_4") for t in cog[g]) if g in cog.index else True)
GU["kegg_uncl"] = GU.gene.map(lambda g: (g not in kg.index) or all(t.startswith(("kegg_99", "kegg_98")) for t in kg[g]))
sub = GU.groupby("SubRegion").agg(genes=("gene", "nunique"), median_gene_U=("U", "median"),
                                  poorly_characterised_COG=("poor_cog", "mean"), no_KEGG_pathway=("kegg_uncl", "mean")).round(3)
sub["units"] = ur.groupby("SubRegion").size()
sub["median_core_ratio"] = ur.groupby("SubRegion").Core_ratio.median().round(2)
sub.to_csv(f"{OUT}/Subregion_summary.csv")

uu = GU.groupby(["Unit", "Region"]).U.mean().reset_index()
print("gene U by region (gene level):", GU.groupby("Region").U.median().to_dict())
print("unit-level Kruskal p =", kruskal(*[g.U for _, g in uu.groupby("Region")]).pvalue)
for a, b in [("Region_1", "Region_2"), ("Region_2", "Region_3")]:
    print(a, b, "unit-level Mann-Whitney p =", mannwhitneyu(uu[uu.Region == a].U, uu[uu.Region == b].U).pvalue)
x = GU.drop_duplicates("gene")
for c in ["poor_cog", "kegg_uncl"]:
    a = x[x.SubRegion == "Region_3.3"][c]; b = x[x.SubRegion != "Region_3.3"][c]
    print("R3.3", c, int(a.sum()), "/", len(a), "vs", int(b.sum()), "/", len(b), "Fisher p =",
          fisher_exact([[a.sum(), len(a) - a.sum()], [b.sum(), len(b) - b.sum()]], alternative="greater")[1])

# ---------- clades ----------
X = pd.read_csv(F6 + "Figure6_Heatmap_Matrix_Ordered_scheme2.csv", index_col=0).fillna(0)
cl = pd.read_csv(F6 + "Dataset_Clade_Mapping_scheme2.txt", sep="\t").set_index("Dataset").Clade
d = pd.DataFrame({"clade": cl.reindex(X.index), "meanQ": X.mean(axis=1), "active": (X > 0).mean(axis=1)})
print(d.groupby("clade")[["meanQ", "active"]].median().round(3))
print("Kruskal mean Q_c by clade p =", kruskal(*[g.meanQ for _, g in d.groupby("clade")]).pvalue)
cv = pd.read_csv(F6 + "Covariates_R3req1_2026-12-21/TableS_dataset_covariates.csv")
dm = d.join(cv.set_index("Dataset")[["mapping_rate_pct", "design"]])
dm.to_csv(f"{OUT}/Dataset_meanQ_mapping.csv")
print("Spearman mapping rate vs mean Q_c:", spearmanr(dm.mapping_rate_pct, dm.meanQ, nan_policy="omit"))

ft = pd.read_csv(F6 + "Dataset_features_curated.csv")
ft["aa_supplied"] = ft.medium.isin(["RICH", "AA", "REPL"]); ft["minimal"] = ft.medium.eq("MIN")
ft["known"] = ~ft.medium.eq("UNK"); ft["carb_or_phase"] = ft.carbon_contrast | ft.phase_series
ft["cl"] = ft.Dataset.map(cl)
feats = ["aa_supplied", "minimal", "nonstd_library", "palsson", "phase_series", "carbon_contrast", "carb_or_phase",
         "multi_strain", "nap_series"]

def fam(group_col, test_name):
    rows = []
    for c in feats:
        dd = ft[ft.known] if c in ("aa_supplied", "minimal") else ft
        for k in dd[group_col].dropna().unique():
            inb = dd[group_col] == k
            a = int((dd[c] & inb).sum()); n = int(inb.sum()); b = int((dd[c] & ~inb).sum()); m = int((~inb).sum())
            rows.append((test_name, k, c, a, n, b, m, fisher_exact([[a, n - a], [b, m - b]], alternative="greater")[1]))
    R = pd.DataFrame(rows, columns=["level", "group", "feature", "a", "n", "b", "m", "p"])
    R["q"] = multipletests(R.p, method="fdr_bh")[1]
    return R

ct = pd.crosstab(cv.design, cv.Clade)
rows = []
for des in ct.index:
    for c in ct.columns:
        a = ct.loc[des, c]; n = ct[c].sum(); b = ct.loc[des].sum() - a; m = ct.values.sum() - n
        rows.append(("clade (design axis)", c, des, a, n, b, m, fisher_exact([[a, n - a], [b, m - b]], alternative="greater")[1]))
Rd = pd.DataFrame(rows, columns=["level", "group", "feature", "a", "n", "b", "m", "p"])
Rd["q"] = multipletests(Rd.p, method="fdr_bh")[1]
out = pd.concat([fam("cl", "clade (curated feature)"), Rd, fam("branch", "branch (curated feature)")])
out.to_csv(f"{OUT}/Clade_branch_feature_enrichment.csv", index=False)
print(out[out.q < 0.05].sort_values("q").to_string(index=False))
