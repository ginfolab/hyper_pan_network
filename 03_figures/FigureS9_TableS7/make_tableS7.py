"""Add 'Supp. Table S7' (Figure S9B statistics, Figure 6 clades) to Additional file 2.
Usage: python make_tableS7.py <in.xlsx> <S9B_statistics_new_clades.csv> <S9B_permutation_summary_1000.csv> <out.xlsx>"""
import sys, pandas as pd, openpyxl
from openpyxl.styles import Font, Alignment
src, stats, perm, out = sys.argv[1:5]
st = pd.read_csv(stats); pm = pd.read_csv(perm)
EDGES = ["IM", "IG", "CG", "Acc"]
def r(x, d=2): return None if pd.isna(x) else round(float(x), d)
def p(x):
    if pd.isna(x): return None
    x = float(x)
    return float(f"{x:.2g}") if x < 0.001 else round(x, 3)
def row(analysis, scope, edge, model=None):
    q = st[(st.analysis == analysis) & (st.scope == scope) & (st.edge == edge)]
    if model is not None: q = q[q.model == model]
    assert len(q) == 1, (analysis, scope, edge, model, len(q)); return q.iloc[0]
wb = openpyxl.load_workbook(src)
if "Supp. Table S7" in wb.sheetnames: del wb["Supp. Table S7"]
ws = wb.create_sheet("Supp. Table S7")
B = Font(name="Calibri", bold=True); N = Font(name="Calibri")
def put(vals, bold=False):
    ws.append(vals)
    for c in ws[ws.max_row]: c.font = B if bold else N
put(["Clade 2 vs Clade 1 edge strength of the core-network units (Figure S9B): linear mixed models, paired Wilcoxon tests across units and label-permutation nulls. Clades as in Figure 6 (Clade 1, 36 datasets; Clade 2, 43); Regions 1 and 2 as in Figure 6 (93 units observed in both clades, 79 datasets)."])
put([])
put(["A. Summary (Regions 1 and 2)"], True)
put(["Edge type", "Units with Clade 2 > Clade 1", "Mixed model: fold (95% CI)", "Mixed model: BH p",
     "Growth axis removed: fold (95% CI)", "Growth axis removed: BH p", "Stable datasets only (51): fold (95% CI)", "Stable datasets only: BH p",
     "Hodges-Lehmann shift (95% CI)", "Rank-biserial r", "Permutation: observed median shift", "Permutation: null mean (95% range)",
     "Permutation p (median shift)", "Permutation p (rank-biserial r)"], True)
desc = {"IM": "IM (within unit)", "IG": "IG (within group, between units)", "CG": "CG (between groups)", "Acc": "Acc (with genes outside the units)"}
for e in EDGES:
    w = row("Wilcoxon, observed", "Regions 1-2", e); m = row("Mixed model, observed", "Regions 1-2", e, "adjusted")
    g = row("Mixed model, growth-partial", "Regions 1-2", e, "adjusted"); s = row("Mixed model, observed", "Regions 1-2, stable datasets", e, "adjusted")
    k = pm[(pm.edge == e) & (pm.region == "all")].iloc[0]
    f = lambda z: f"{z.fold:.2f} ({z.fold_lo:.2f}-{z.fold_hi:.2f})"
    put([desc[e], f"{int(w.above_yx)} / {int(w.n_units)}", f(m), p(m.p_BH), f(g), p(g.p_BH), f(s), p(s.p_BH),
         f"{w.HL_shift:.2f} ({w.CI_low:.2f} to {w.CI_high:.2f})", r(w.r_rank_biserial),
         r(k.median_diff), f"{k.null_median_mean:.2f} ({k.null_median_lo:.2f} to {k.null_median_hi:.2f})", p(k.p_perm_median), p(k.p_perm_r)])
put([])
notes = [
 "Edge strength: per dataset, the summed |PCC| weight of a unit's edges of each type in the dataset's top-5% network (FDR < 0.05), divided by the number of the unit's genes in that network (IM counted for both genes of an edge). Unit-dataset pairs with fewer than 3 genes in the network or Q_c < 0 are excluded.",
 "Mixed model: log(1 + strength) ~ Clade 2 + log(unit size) + log(sample count) + K-12 coverage (z) + mapping rate (z) + (1 | unit) + (1 | dataset), lme4/lmerTest (Satterthwaite). Fold = exp(coefficient). BH correction over the four edge types within each analysis. Datasets are the replicates.",
 "Growth axis removed: in each dataset, correlations recomputed as partial correlations conditioned on a growth proxy (per-sample mean of the z-scored log2(TPM + 1) profiles of the ribosomal-protein genes rpl*, rpm*, rps*), then the same FDR and top-5% filters. Stable datasets: clade stability >= 0.8 in both resampling schemes of Figure S12 (14 Clade 1 and 37 Clade 2 datasets).",
 "Wilcoxon: paired signed-rank test across units on the per-unit mean strength in each clade; Hodges-Lehmann shift = Clade 2 - Clade 1; descriptive, since units share datasets.",
 "Permutation null: 1,000 permutations (seed 2026); unit genes replaced by random core-network genes keeping unit size, group and region. two-sided p = 2 x (1 + number of permutations at least as extreme in the observed direction) / 1,001, capped at 1.",
]
for n in notes: put([n])
put([])
put(["Notes on rows, columns and numbers"], True)
for n in [
 "Edge types: IM, edges between two genes of the same unit; IG, edges between genes of different units of the same group; CG, edges between genes of units in different groups (a unit in no group counts as a group of its own); Acc (accessory), edges between a unit gene and a gene outside all units.",
 "Direction: every comparison is Clade 2 relative to Clade 1. Fold < 1 and a negative shift or r mean lower strength in Clade 2; fold > 1 and a positive shift or r mean higher strength in Clade 2.",
 "Units with Clade 2 > Clade 1: number of units whose mean strength over Clade 2 datasets exceeds that over Clade 1 datasets (for IM, 5 of 93 means lower in 88 of 93 units).",
 "Fold: back-transformed Clade 2 coefficient of the mixed model on log(1 + strength), with its 95% confidence interval. Observations: unit x dataset pairs entering the model. Datasets: datasets of Clade 1 and Clade 2 with at least one eligible unit.",
 "Hodges-Lehmann shift: median of the Walsh averages of the per-unit differences (Clade 2 - Clade 1), in strength units, with its 95% confidence interval. Rank-biserial r: effect size of the signed-rank test, from -1 (all units lower in Clade 2) to +1 (all higher).",
 "Analysis: 'observed' uses the original correlation networks; 'growth-partial' uses the partial-correlation networks with the growth proxy removed. Covariates: 'adjusted' = unit size, sample count, K-12 coverage and mapping rate; 'clade only' = no covariates (shown for comparison).",
 "Scope: 'Regions 1-2' = the 93 units of Regions 1 and 2 (main analysis, Figure S9B); 'Region 1', 'Region 2', 'Region 3' = units of each region of Figure 6 (Region 3 is reported here only); 'stable datasets' = only datasets whose clade assignment is stable (see above).",
 "Permutation p (median shift) tests whether the size of the change differs from that of random gene sets; permutation p (rank-biserial r) tests whether its consistency across units does. For IG the median per-unit strength is 0 in both clades, so only the r-based p is informative.",
 "BH p: Benjamini-Hochberg adjusted over the four edge types within each analysis and scope. p values below 0.001 are given to two significant figures; the smallest two-sided permutation p obtainable with 1,000 permutations is 2/1,001 = 0.002.",
 "Source: Figure S9B. Code: FigureS9_analysis.R (mixed models, Wilcoxon tests) and S9B_permutation_null.R (permutation null), with S9B_common.R.",
]: put([n])
put([])
put(["B. Mixed models, all scopes"], True)
put(["Analysis", "Scope", "Edge type", "Covariates", "Units", "Observations", "Datasets", "Fold", "Fold 95% CI low", "Fold 95% CI high", "p", "BH p"], True)
for _, z in st[st.analysis.str.startswith("Mixed")].iterrows():
    put([z.analysis, z.scope.replace("_", " "), z.edge, "unit size, sample count, K-12 coverage, mapping rate" if z.model == "adjusted" else "none (clade only)",
         int(z.n_units), int(z.n_obs), int(z.n_datasets), r(z.fold, 3), r(z.fold_lo, 3), r(z.fold_hi, 3), p(z.p), p(z.p_BH)])
put([])
put(["C. Paired Wilcoxon tests across units, all scopes"], True)
put(["Analysis", "Scope", "Edge type", "Units", "Units with Clade 2 > Clade 1", "Median Clade 1", "Median Clade 2", "Hodges-Lehmann shift", "Shift 95% CI low", "Shift 95% CI high", "Rank-biserial r", "p", "BH p"], True)
for _, z in st[st.analysis.str.startswith("Wilcoxon")].iterrows():
    put([z.analysis, z.scope.replace("_", " "), z.edge, int(z.n_units), int(z.above_yx), r(z.median_C1, 3), r(z.median_C2, 3), r(z.HL_shift, 3),
         r(z.CI_low, 3), r(z.CI_high, 3), r(z.r_rank_biserial, 3), p(z.p), p(z.p_BH)])
put([])
put(["D. Label-permutation null (1,000 permutations)"], True)
put(["Scope", "Edge type", "Units", "Observed median shift", "Observed rank-biserial r", "Null median shift: mean", "Null median shift: 2.5%", "Null median shift: 97.5%",
     "Null r: mean", "Null r: 2.5%", "Null r: 97.5%", "p (median shift)", "p (rank-biserial r)"], True)
for e in EDGES:
    for reg in ("all", "Region_2"):
        k = pm[(pm.edge == e) & (pm.region == reg)].iloc[0]
        put(["Regions 1-2" if reg == "all" else "Region 2", e, int(k.n_units), r(k.median_diff, 3), r(k.r_rb, 3), r(k.null_median_mean, 3), r(k.null_median_lo, 3),
             r(k.null_median_hi, 3), r(k.null_r_mean, 3), r(k.null_r_lo, 3), r(k.null_r_hi, 3), p(k.p_perm_median), p(k.p_perm_r)])
ws.column_dimensions["A"].width = 30
for col in "BCDEFGHIJKLMN": ws.column_dimensions[col].width = 18
for c in (ws["A1"],): c.alignment = Alignment(wrap_text=False)
wb.save(out)
print("sheets:", wb.sheetnames, "| S7 rows:", ws.max_row)
