"""Four-step check of the branch x subregion blocks of the Figure 6 heatmap.

Reads the block statistics (Branch_subregion_blocks.csv, made by branch_subregion_blocks.py), the curated dataset
features (Dataset_features_curated.csv) and the per-dataset TPM tables, then
  1. summarises each unit's genes in each dataset (detected share, TPM rank, coherence, variation),
  2. tests growth medium against subregion activity (all data, outside the discovery branches, covariate-adjusted),
     and the other dataset features (carbon contrast, oxygen, library type, growth phase, strains) against their subregions,
  3. tests 36 pre-written design -> module pairs (rank of the matching module among the 106 datasets),
  4. draws Branch_subregion_blocks.png (verified labels, box = verification status) and Design_module_pairs.png.

Usage:  python block_four_step_check.py <New_Escherichia_coli folder> [output folder]
Needs:  pandas, numpy, scipy, matplotlib and python-calamine (fast) or openpyxl (slow) for the 153 MB TPM workbook.
Inputs under the New_Escherichia_coli folder:
  Figure6_scheme2_2026-12-17/Figure6_Heatmap_Matrix_Ordered_scheme2.csv, Unit_Region_Mapping_scheme2.txt,
  Branch_subregion_blocks.csv, Dataset_features_curated.csv
  FigureS9B_scheme2/inputs/units_666_genes.csv, FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv,
  PCC/New_pangenome_Escherichia_coli_TPM5.xlsx, K12_clustid.txt
Outputs: Medium_subregion_tests.csv, Medium_unit_tests.csv, Feature_tests_other.csv, Branch_subregion_descriptives.csv,
  Design_module_pairs.csv, Branch_subregion_blocks.csv (status column added), the two figures, tpm_unit_summary.npz (cache).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

base = Path(sys.argv[1])
out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parent
out.mkdir(parents=True, exist_ok=True)
F6 = base / "Figure6_scheme2_2026-12-17"
X = pd.read_csv(F6 / "Figure6_Heatmap_Matrix_Ordered_scheme2.csv").set_index("Dataset").fillna(0.0)
ur = pd.read_csv(F6 / "Unit_Region_Mapping_scheme2.txt", sep="\t").set_index("Unit").reindex(X.columns)
T = pd.read_csv(F6 / "Branch_subregion_blocks.csv")
feat = pd.read_csv(F6 / "Dataset_features_curated.csv").set_index("Dataset").reindex(X.index)
U = pd.read_csv(base / "FigureS9B_scheme2" / "inputs" / "units_666_genes.csv").set_index("unit")
ug = {u: [int(g.split("_")[1]) for g in U.at[u, "genes"].split(";")] for u in X.columns}
k12 = pd.read_csv(base / "K12_clustid.txt", sep="\t").iloc[:, 0].str.replace("Ec_", "").astype(int).values
SUBS = sorted(ur.SubRegion.unique(), key=lambda s: [int(v) for v in s.split("_")[1].split(".")])
BR = list(dict.fromkeys(T.branch))
rng = np.random.default_rng(7)


# ---------------------------------------------------------------- 1. TPM summaries per dataset and unit
def read_tpm_sheets(path):
    """Yield (dataset, cluster ids, log2(TPM + 1) matrix genes x samples) for every sheet of the TPM workbook."""
    try:
        from python_calamine import CalamineWorkbook
        wb = CalamineWorkbook.from_path(str(path))
        for name in wb.sheet_names:
            rows = wb.get_sheet_by_name(name).to_python()
            ids = np.array([int(str(r[0]).rsplit("&", 1)[1]) for r in rows[1:]])
            M = np.array([[float(v) if v not in ("", None) else np.nan for v in r[1:]] for r in rows[1:]])
            yield name, ids, np.log2(M + 1.0)
    except ImportError:
        import openpyxl
        wb = openpyxl.load_workbook(path, read_only=True)
        for ws in wb.worksheets:
            rows = list(ws.iter_rows(values_only=True))
            ids = np.array([int(str(r[0]).rsplit("&", 1)[1]) for r in rows[1:]])
            M = np.array([[float(v) if v is not None else np.nan for v in r[1:]] for r in rows[1:]])
            yield ws.title, ids, np.log2(M + 1.0)


cache = out / "tpm_unit_summary.npz"
names = ["det", "pct", "coh", "sdv"]
if cache.exists():
    z = np.load(cache)
    D = {n: pd.DataFrame(z[n], index=X.index, columns=X.columns) for n in names}
    mean_sd = pd.Series(z["mean_sd"], index=X.index)
else:
    D = {n: pd.DataFrame(np.nan, index=X.index, columns=X.columns) for n in names}
    mean_sd = pd.Series(np.nan, index=X.index)
    for d, ids, L in read_tpm_sheets(base / "PCC" / "New_pangenome_Escherichia_coli_TPM5.xlsx"):
        if d not in X.index:
            continue
        order = pd.Series(np.arange(len(ids)), index=ids)
        order = order[~order.index.duplicated()]
        med, sd = np.nanmedian(L, axis=1), np.nanstd(L, axis=1)
        mean_sd[d] = sd.mean()
        rank = pd.Series(med, index=ids)
        rank = rank[~rank.index.duplicated()].reindex(k12).fillna(0.0).rank(pct=True)   # genes below the TPM filter rank lowest
        for u, gs in ug.items():
            ix = order.reindex(gs).dropna().astype(int).values
            D["det"].at[d, u] = len(ix) / len(gs)
            g2 = [g for g in gs if g in rank.index]
            D["pct"].at[d, u] = rank.loc[g2].mean() if g2 else np.nan
            if len(ix) >= 3 and L.shape[1] >= 4:
                sub = L[ix]; sub = sub[sub.std(1) > 0]
                if len(sub) >= 3:
                    c = np.corrcoef(sub)
                    D["coh"].at[d, u] = (c.sum() - len(sub)) / (len(sub) * (len(sub) - 1))
                D["sdv"].at[d, u] = sd[ix].mean()
    np.savez(cache, mean_sd=mean_sd.values, **{n: D[n].values for n in names})
det, pct, coh, sdv = (D[n] for n in names)
act = X > 0


def by_sub(M):
    return pd.DataFrame({s: M.loc[:, ur.index[ur.SubRegion == s]].mean(axis=1) for s in SUBS})


SA, SP, SC, SD_ = by_sub(act.astype(float)), by_sub(pct), by_sub(coh), by_sub(det)


def mwu(a, b):
    a, b = pd.Series(a).dropna(), pd.Series(b).dropna()
    return stats.mannwhitneyu(a, b).pvalue if len(a) > 1 and len(b) > 1 else np.nan


def ols(y, Xd):
    Xm = np.column_stack([np.ones(len(Xd))] + [Xd[c].values.astype(float) for c in Xd.columns]); yv = np.asarray(y, float)
    b, *_ = np.linalg.lstsq(Xm, yv, rcond=None); res = yv - Xm @ b; dof = len(yv) - Xm.shape[1]
    se = np.sqrt(np.diag(np.linalg.inv(Xm.T @ Xm) * (res @ res / dof)))
    return pd.DataFrame({"coef": b, "p": 2 * stats.t.sf(np.abs(b / se), dof)}, index=["const"] + list(Xd.columns))


# ---------------------------------------------------------------- 2. growth medium vs subregion activity
nc3 = feat.clade != 3
disc = feat.branch.str.startswith(("C1-ALE", "C1-nucleoid", "C2-iii"))      # branches in which the medium blocks were found
m, r = feat.medium == "MIN", feat.medium == "RICH"
d2 = feat[(m | r) & nc3]
Xd = pd.DataFrame({"minimal": (d2.medium == "MIN").astype(float), "palsson": d2.palsson.astype(float),
                   "log_n": np.log10(d2.n_samples), "mapping": d2.mapping / 100}, index=d2.index)
rows = []
for s in SUBS:
    a = SA[s]; o = m & nc3 & ~disc & ~feat.palsson; q = r & nc3 & ~disc; f = ols(a[d2.index], Xd)
    rows.append(dict(subregion=s, MIN=a[m & nc3].mean(), AA=a[(feat.medium == "AA") & nc3].mean(), RICH=a[r & nc3].mean(),
                     MIX=a[(feat.medium == "MIX") & nc3].mean(), p_MIN_vs_RICH=mwu(a[m & nc3], a[r & nc3]),
                     MIN_outside=a[o].mean(), RICH_outside=a[q].mean(), n_outside=f"{o.sum()}/{q.sum()}", p_outside=mwu(a[o], a[q]),
                     adj_coef_minimal=f.coef["minimal"], adj_p_minimal=f.p["minimal"]))
MT = pd.DataFrame(rows); MT.to_csv(out / "Medium_subregion_tests.csv", index=False)
print("Medium vs share of units active (Clades 1-2):"); print(MT.round(3).to_string(index=False))
cls = {c: (feat.medium == c) & nc3 for c in ["MIN", "AA", "RICH", "MIX"]}
rows = []
for s in ["Region_1.3", "Region_2.3"]:
    for u in ur.index[ur.SubRegion == s]:
        tb = [[act.loc[cls["MIN"], u].sum(), (~act.loc[cls["MIN"], u]).sum()], [act.loc[cls["RICH"], u].sum(), (~act.loc[cls["RICH"], u]).sum()]]
        rows.append(dict(unit=u, sub=s[-3:], **{f"act_{c}": act.loc[cls[c], u].mean() for c in cls}, **{f"pct_{c}": pct.loc[cls[c], u].mean() for c in cls},
                         p_act=stats.fisher_exact(tb)[1], p_pct=mwu(pct.loc[cls["MIN"], u], pct.loc[cls["RICH"], u]),
                         p_pct_AA_vs_RICH=mwu(pct.loc[cls["AA"], u], pct.loc[cls["RICH"], u]), p_pct_MIN_vs_AA=mwu(pct.loc[cls["MIN"], u], pct.loc[cls["AA"], u])))
pd.DataFrame(rows).to_csv(out / "Medium_unit_tests.csv", index=False)
RA = sdv.div(mean_sd, axis=0)                                               # unit SD relative to the dataset's mean gene SD
SR = by_sub(RA)
mix = feat.medium == "MIX"
print("Variation of subregion genes, minimal+rich datasets vs others:",
      {s[-3:]: (round(SR.loc[mix, s].mean(), 2), round(SR.loc[~mix, s].mean(), 2), round(mwu(SR.loc[mix, s], SR.loc[~mix, s]), 4)) for s in ["Region_1.3", "Region_2.3"]})

# ---------------------------------------------------------------- 2b. other dataset features vs subregions
c3 = feat.clade == 3
b_iv, b_c3ii, b_nuc = (feat.branch.str.startswith(k) for k in ("C2-iv", "C3-ii", "C1-nucleoid"))
cc, ph, ms, lib = (feat[c].astype(bool) for c in ("carbon_contrast", "phase_series", "multi_strain", "nonstd_library"))
ox, oxall = feat.oxygen == "CONTRAST", feat.oxygen.isin(["CONTRAST", "ANAEROBIC"])
series = cc | ph
gA, gB = nc3 & m & ~series, nc3 & series                                   # minimal medium without / designs with a carbon or phase series
glu, gly = gA & (feat.carbon_main_paper == "glucose"), gA & feat.carbon_main_paper.isin(["glycerol", "acetate"])
rawq = pd.read_csv(base / "FigureS9B_scheme2" / "Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv")
rawq = rawq[rawq.Community.isin(X.columns)]
wgt = pd.to_numeric(rawq.d_S_IM, errors="coerce").fillna(0.0)                # intra-unit edge weight of each unit in each dataset
in12 = rawq.Community.isin(ur.index[ur.SubRegion == "Region_1.2"])
share12 = (wgt[in12].groupby(rawq.Dataset[in12]).sum() / wgt.groupby(rawq.Dataset).sum()).reindex(X.index).fillna(0.0)
A, V, P_ = "share of units active", "relative variation of the genes", "TPM rank of the genes"
TESTS = [
    ("1.1 flagella vs carbon/medium contrast", A, SA["Region_1.1"], nc3 & cc, nc3 & ~cc, "contrast (Clades 1-2)", "no contrast (Clades 1-2)"),
    ("1.1 flagella vs carbon/medium contrast, outside C2-iv", A, SA["Region_1.1"], nc3 & cc & ~b_iv, nc3 & ~cc & ~b_iv, "contrast", "no contrast"),
    ("1.1 flagella vs multi-strain design", A, SA["Region_1.1"], nc3 & ms, nc3 & ~ms, "multi-strain (Clades 1-2)", "others (Clades 1-2)"),
    ("3.1 anaerobic respiration vs oxygen contrast", A, SA["Region_3.1"], ox, ~ox, "oxygen contrast", "others"),
    ("3.1 anaerobic respiration vs oxygen contrast", V, SR["Region_3.1"], ox, ~ox, "oxygen contrast", "others"),
    ("3.1 anaerobic respiration vs any oxygen design", A, SA["Region_3.1"], oxall, ~oxall, "contrast or anaerobic", "others"),
    ("3.1 anaerobic respiration vs any oxygen design", V, SR["Region_3.1"], oxall, ~oxall, "contrast or anaerobic", "others"),
    ("1.2 vs library type, all datasets", A, SA["Region_1.2"], lib, ~lib, "non-standard", "standard"),
    ("1.2 vs library type, inside Clade 3", A, SA["Region_1.2"], c3 & lib, c3 & ~lib, "non-standard", "standard"),
    ("1.2 vs library type, inside C3-ii", A, SA["Region_1.2"], b_c3ii & lib, b_c3ii & ~lib, "non-standard", "standard"),
    ("1.2 share of intra-unit edge weight, C3-ii", "share of edge weight", share12, b_c3ii, ~b_c3ii, "C3-ii", "all others"),
    ("1.2 share of intra-unit edge weight, C3-ii", "share of edge weight", share12, b_c3ii, c3 & ~b_c3ii, "C3-ii", "rest of Clade 3"),
    ("2.2 RpoS stress vs growth-phase series", A, SA["Region_2.2"], nc3 & ph, nc3 & ~ph, "phase series (Clades 1-2)", "others (Clades 1-2)"),
    ("2.2 RpoS stress vs growth-phase series", V, SR["Region_2.2"], ph, ~ph, "phase series", "others"),
    ("1.2 ribosome/respiration vs growth-phase series", V, SR["Region_1.2"], ph, ~ph, "phase series", "others"),
    ("2.3 synthesis genes vs mixed-medium design", V, SR["Region_2.3"], mix, ~mix, "minimal + rich in one dataset", "others"),
    ("1.3 synthesis genes vs mixed-medium design", V, SR["Region_1.3"], mix, ~mix, "minimal + rich in one dataset", "others"),
    ("3.2 CRP catabolism vs design", P_, SP["Region_3.2"], gA, gB, "minimal, no carbon/phase series", "carbon or phase series"),
    ("3.2 CRP catabolism vs design", V, SR["Region_3.2"], gA, gB, "minimal, no carbon/phase series", "carbon or phase series"),
    ("3.2 CRP catabolism vs design", A, SA["Region_3.2"], gA, gB, "minimal, no carbon/phase series", "carbon or phase series"),
    ("3.2 CRP catabolism vs design, minimal medium only", P_, SP["Region_3.2"], gA, gB & m, "minimal, no series", "minimal, series"),
    ("3.2 CRP catabolism, glucose vs glycerol/acetate (minimal, no series)", P_, SP["Region_3.2"], glu, gly, "glucose", "glycerol or acetate"),
]
OT = pd.DataFrame([dict(test=t, measure=me, group_a=la, n_a=int(a.sum()), mean_a=M[a].mean(), group_b=lb, n_b=int(b.sum()), mean_b=M[b].mean(),
                        p_mwu=mwu(M[a], M[b])) for t, me, M, a, b, la, lb in TESTS])
OT.to_csv(out / "Feature_tests_other.csv", index=False)
print("Other feature tests:"); print(OT.round(4).to_string(index=False))
BD = pd.DataFrame({"n": feat.groupby("branch").size(), **{f"{k}_{s[-3:]}": M[s].groupby(feat.branch).mean() for k, M in
                   [("active", SA), ("tpm_rank", SP), ("coherence", SC), ("detected", SD_)] for s in SUBS}}).reindex(BR)
BD.round(3).to_csv(out / "Branch_subregion_descriptives.csv")

# ---------------------------------------------------------------- 3. design -> module pairs
U31 = list(ur.index[ur.SubRegion == "Region_3.1"]); U11 = list(ur.index[ur.SubRegion == "Region_1.1"])
CRPU = ["Module_110", "Module_506", "Module_44", "Module_342"]; NTR = ["Module_1", "Module_597", "Module_529"]
FUR = ["Module_59_S1", "Module_60_S4", "Module_59_S2", "Module_8", "Module_60_S3"]; PHO = ["Module_28", "Module_427"]
RPOS = [u for u in ur.index[ur.SubRegion == "Region_2.2"] if u.startswith("Module_5_")]
PAIRS = [  # (dataset, design, matching units, module, seen before pairing)
 ("GSE235465", "fnr mutant, anaerobic", U31, "anaerobic respiration", True), ("GSE71562", "anaerobic to aerobic shift", U31, "anaerobic respiration", True),
 ("GSE78814", "aerobic vs anaerobic", U31, "anaerobic respiration", True), ("GSE175768", "oxic vs anoxic biofilm cells", U31, "anaerobic respiration", True),
 ("GSE78814", "with / without propionate", ["Module_163"], "propionate (prp)", False),
 ("GSE156143", "7 carbon sources, crp mutant", CRPU, "CRP catabolism", True), ("GSE104504", "crp / cya / fis mutants", CRPU, "CRP catabolism", False),
 ("GSE64848", "Crp study, 3 carbon sources", CRPU, "CRP catabolism", False), ("GSE156143", "7 carbon sources, crp mutant", U11, "flagella", True),
 ("GSE94117", "base vs high Na+", ["Module_366"], "proVWX (osmotic)", False),
 ("GSE48151", "phosphate starvation", PHO, "Pho uptake", False), ("GSE143855", "PhoRB stimulation", PHO, "Pho uptake", False),
 ("GSE54904", "4 nitrogen sources", NTR, "N assimilation (NtrC)", False), ("GSE111317", "N-deficient medium", NTR, "N assimilation (NtrC)", False),
 ("GSE226643", "C / N / S limitation", NTR, "N assimilation (NtrC)", False), ("GSE90743", "NH4-limited chemostat", NTR, "N assimilation (NtrC)", False),
 ("GSE226643", "C / N / S limitation", ["Module_114_S1", "Module_114_S3"], "S assimilation (CysB)", False),
 ("GSE135516", "evolution under iron excess", FUR, "iron uptake (Fur)", False), ("GSE197880", "iron-depleted medium", FUR, "iron uptake (Fur)", False),
 ("GSE224463", "rpoS mutant, stationary entry", RPOS, "RpoS stress", False),
 ("GSE103421", "cold shock", ["Module_91"], "cold-shock csp", False), ("GSE194037", "cold shock", ["Module_91"], "cold-shock csp", False),
 ("GSE224463", "cold shift", ["Module_91"], "cold-shock csp", False),
 ("GSE140478", "3 growth temperatures", ["Module_33_S1"], "heat-shock chaperones", False), ("GSE48151", "heat shock", ["Module_33_S1"], "heat-shock chaperones", False),
 ("GSE56372", "ethanol stress", ["Module_33_S1"], "heat-shock chaperones", False),
 ("GSE169499", "hns mutants", ["Module_366"], "proVWX (H-NS target)", True), ("GSE40313", "hns / stpA / hha mutants", ["Module_366"], "proVWX (H-NS target)", True),
 ("GSE168963", "slyA mutant", ["Module_22"], "sgc (SlyA target)", False),
 ("GSE220559", "mitomycin C, ciprofloxacin", ["Module_162"], "SOS (LexA)", False),
 ("GSE174487", "MotR / FliX sRNAs", U11, "flagella", True), ("GSE165151", "hyper-motile mutants", U11, "flagella", False),
 ("GSE174487", "MotR / FliX sRNAs", ["Module_6_S2"], "ribosomal proteins", False),
 ("GSE102381", "csrA mutant", ["Module_202"], "glycogen (CsrA target)", False), ("GSE107833", "csrA / csrBC / csrD mutants", ["Module_202"], "glycogen (CsrA target)", False),
 ("GSE164236", "respiratory-chain knockouts", ["Module_19", "Module_495", "Module_37"], "nuo / cyo / cyd", False),
]


def dcenter(M):
    return M.sub(M.mean(axis=1), axis=0).sub(M.mean(axis=0), axis=1) + np.nanmean(M.values)


lra = np.log(RA.astype(float).clip(lower=1e-3))
Ramp, Rval = dcenter(lra), dcenter(X)
ranks = {"amp": [Ramp[p[2]].mean(axis=1).rank(pct=True) for p in PAIRS], "act": [Rval[p[2]].mean(axis=1).rank(pct=True) for p in PAIRS]}
PT = pd.DataFrame({"dataset": [p[0] for p in PAIRS], "design": [p[1] for p in PAIRS], "module": [p[3] for p in PAIRS],
                   "n_units": [len(p[2]) for p in PAIRS], "seen_before_pairing": [p[4] for p in PAIRS],
                   "variation_percentile": [ranks["amp"][i][p[0]] for i, p in enumerate(PAIRS)],
                   "activity_percentile": [ranks["act"][i][p[0]] for i, p in enumerate(PAIRS)]})
PT["label"] = PT.design + " \u2192 " + PT.module
PT.to_csv(out / "Design_module_pairs.csv", index=False)
for key, col in [("amp", "variation_percentile"), ("act", "activity_percentile")]:
    sc = PT[col].values
    null = np.array([np.nanmean([v.values[rng.integers(0, len(v))] for v in ranks[key]]) for _ in range(20000)])
    blind = ~PT.seen_before_pairing.values
    print(f"{col}: mean {sc.mean():.2f} (null {null.mean():.2f}), permutation p = {(null >= sc.mean()).mean() + 1 / 20000:.2g}, "
          f"Wilcoxon p = {stats.wilcoxon(sc - 0.5, alternative='greater').pvalue:.2g}; top 10 %: {(sc >= 0.9).sum()}, top 25 %: {(sc >= 0.75).sum()}, "
          f"below median: {(sc < 0.5).sum()}; {blind.sum()} pairs not seen before: mean {sc[blind].mean():.2f}, "
          f"Wilcoxon p = {stats.wilcoxon(sc[blind] - 0.5, alternative='greater').pvalue:.2g}")

# ---------------------------------------------------------------- 4. figures
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400, "legend.frameon": False})
# Row labels name the most frequent checked feature of a branch (counts in Block_four_step_summary.csv and METHODS);
# branches without a checked feature get a neutral label.
row_lab = {"C3-i": "C3-i mixed, low yield", "C3-ii (non-standard libraries)": "C3-ii rich or +aa medium",
           "C2-i (diverse/clinical strains, older)": "C2-i strain sets", "C2-ii (starvation/stationary-rich)": "C2-ii mixed designs",
           "C2-iii (miniBac-seq lab)": "C2-iii M63 minimal", "C2-iv (growth-condition compendia; CRP/flagella high)": "C2-iv carbon/growth series",
           "C1-singleton": "C1 unassigned", "C1-nucleoid/supercoiling": "C1 LB mutant series",
           "C1-ALE (evolved strains; Fur/ModE high)": "C1 M9 ALE / knockouts",
           "C1-single-perturbation compendia (ppGpp/ribosome high)": "C1 perturbation series", "C1-antimicrobial/anaerobic": "C1 M9 mixed designs"}
col_lab = {"Region_1.1": "flagella", "Region_1.2": "ribosome, respiration", "Region_1.3": "nucleotide/aa synth.", "Region_1.4": "TCA, chaperones",
           "Region_2.1": "housekeeping", "Region_2.2": "RpoS stress", "Region_2.3": "aa/biotin synth.", "Region_3.1": "anaerobic resp.",
           "Region_3.2": "CRP catabolism", "Region_3.3": "accessory"}
confirmed = {("C1-ALE (evolved strains; Fur/ModE high)", "Region_2.3"), ("C1-nucleoid/supercoiling", "Region_2.3"),
             ("C1-nucleoid/supercoiling", "Region_1.3"), ("C2-iii (miniBac-seq lab)", "Region_1.3"),
             ("C2-iv (growth-condition compendia; CRP/flagella high)", "Region_1.1"), ("C3-ii (non-standard libraries)", "Region_1.3")}
T["status"] = "none"
T.loc[T.stable.values & ~T.real.values, "status"] = "relative only"
T.loc[T.stable.values & T.real.values, "status"] = "stable"
T.loc[np.array([(b, s) in confirmed for b, s in zip(T.branch, T.subregion)]) & T.stable.values, "status"] = "confirmed"
T.loc[T.branch == "C1-singleton", "status"] = "none"
T.to_csv(out / "Branch_subregion_blocks.csv", index=False)
Zm = T.pivot(index="branch", columns="subregion", values="z").reindex(index=BR, columns=SUBS)
nmap = T.drop_duplicates("branch").set_index("branch").n_datasets
fig = plt.figure(figsize=(7.2, 5.0))
gs = fig.add_gridspec(1, 2, width_ratios=[2.25, 1.0], wspace=0.5, left=0.255, right=0.985, top=0.925, bottom=0.27)
ax = fig.add_subplot(gs[0])
im = ax.imshow(Zm.values, cmap="RdBu_r", vmin=-6, vmax=6, aspect="auto")
style = {"confirmed": dict(lw=2.0, ls="-", ec="black"), "stable": dict(lw=0.9, ls="-", ec="#444444"), "relative only": dict(lw=0.9, ls=(0, (2, 1.5)), ec="#444444")}
for i, b in enumerate(BR):
    for j, s in enumerate(SUBS):
        rr = T[(T.branch == b) & (T.subregion == s)].iloc[0]
        ax.text(j, i, f"{rr.z:.1f}", ha="center", va="center", fontsize=7, color="white" if abs(rr.z) > 3.2 else "black")
        if rr.status in style:
            ax.add_patch(Rectangle((j - .46, i - .46), .92, .92, fill=False, **style[rr.status]))
ax.set_xticks(range(len(SUBS))); ax.set_xticklabels([f"{s.split('_')[1]} {col_lab[s]}" for s in SUBS], rotation=50, ha="right", rotation_mode="anchor")
ax.set_yticks(range(len(BR))); ax.set_yticklabels([f"{row_lab[b]} ({nmap[b]})" for b in BR])
ax.tick_params(length=0); [sp.set_visible(False) for sp in ax.spines.values()]
ax.set_title("Dataset branch \u00d7 module subregion", loc="left")
fig.colorbar(im, ax=ax, fraction=0.045, pad=0.025, ticks=[-6, -3, 0, 3, 6]).set_label("Interaction z")
handles = [Line2D([0], [0], color="black", lw=2.0, label="confirmed outside the branch"), Line2D([0], [0], color="#444444", lw=0.9, label="stable only"),
           Line2D([0], [0], color="#444444", lw=0.9, ls=(0, (2, 1.5)), label="relative only")]
fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.02, 0.005), ncol=3, fontsize=7, handlelength=1.8, columnspacing=1.2,
           title="Box around a block", title_fontsize=7, alignment="left")
ax.text(-0.62, 1.01, "a", transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
classes = [("MIN", "Min", "#1F6FB2"), ("AA", "+aa", "#2A9D8F"), ("RICH", "Rich", "#B03A2E"), ("MIX", "Mix", "#6B4E9B")]
sub = gs[1].subgridspec(2, 1, hspace=0.55)
axs = [fig.add_subplot(sub[0])]; axs.append(fig.add_subplot(sub[1], sharex=axs[0]))
for k, (s, ttl) in enumerate([("Region_2.3", "2.3 aa/biotin synth."), ("Region_1.3", "1.3 nucleotide/aa synth.")]):
    for g, (c, _, colr) in enumerate(classes):
        sel = nc3 & (feat.medium == c); v = SA.loc[sel, s].values; dd = disc[sel].values
        jx = g + np.random.default_rng(10 * k + g).uniform(-.22, .22, len(v))
        axs[k].scatter(jx[~dd], v[~dd], s=8, color=colr, alpha=0.8, lw=0)                                  # outside the discovery branches
        axs[k].scatter(jx[dd], v[dd], s=10, facecolor="white", edgecolor=colr, lw=0.8)                    # inside the discovery branches
        axs[k].plot([g - .32, g + .32], [np.median(v[~dd])] * 2, color="black", lw=1.6)                   # median of the datasets outside only
    pb = mwu(SA.loc[nc3 & m & ~disc, s], SA.loc[nc3 & r & ~disc, s])
    print(f"panel b {s}: outside discovery branches, Min vs Rich p = {pb:.3g}")
    axs[k].set_ylim(-0.05, 1.08); axs[k].set_xlim(-0.6, 3.6); axs[k].set_yticks([0, 0.5, 1]); axs[k].set_title(f"{ttl}\np = {pb:.1g} (Min vs Rich)", loc="left", fontsize=7.5)
axs[1].set_xticks(range(4)); axs[1].set_xticklabels([f"{l}\n{int((nc3 & (feat.medium == c) & ~disc).sum())}+{int((nc3 & (feat.medium == c) & disc).sum())}" for c, l, _ in classes])
fig.legend(handles=[Line2D([0], [0], marker="o", ls="", color="#555555", ms=3.5, label="outside the discovery branches"),
                    Line2D([0], [0], marker="o", ls="", markerfacecolor="white", markeredgecolor="#555555", ms=3.5, label="in the discovery branches"),
                    Line2D([0], [0], color="black", lw=1.6, label="median of filled points")],
           loc="lower right", bbox_to_anchor=(0.995, 0.005), fontsize=6.5, handlelength=1.2, frameon=False)
plt.setp(axs[0].get_xticklabels(), visible=False)
fig.text(axs[0].get_position().x0 - 0.062, (axs[0].get_position().y1 + axs[1].get_position().y0) / 2, "Share of units active", rotation=90, va="center", ha="center", fontsize=8)
fig.text((axs[1].get_position().x0 + axs[1].get_position().x1) / 2, axs[1].get_position().y0 - 0.115, "Medium (n filled + open)", ha="center", va="top", fontsize=8)
axs[0].text(-0.42, 1.04, "b", transform=axs[0].transAxes, fontweight="bold", fontsize=10, va="bottom")
# small open circle in front of the row labels of the three discovery branches (same symbol as the open points in panel b)
fig.canvas.draw(); rend = fig.canvas.get_renderer(); inv = fig.transFigure.inverted()
for lab, b in zip(ax.get_yticklabels(), BR):
    if b.startswith(("C1-ALE", "C1-nucleoid", "C2-iii")):
        bb = lab.get_window_extent(rend); x0, y0 = inv.transform((bb.x0, (bb.y0 + bb.y1) / 2))
        fig.add_artist(Line2D([x0 - 0.010], [y0], transform=fig.transFigure, marker="o", ms=3.8, mfc="white", mec="#555555", mew=0.9, ls=""))
fig.savefig(out / "Branch_subregion_blocks.png"); plt.close(fig)

P = PT.sort_values("variation_percentile").reset_index(drop=True)
fig, ax = plt.subplots(figsize=(7.2, 6.6)); fig.subplots_adjust(left=0.5, right=0.86, top=0.9, bottom=0.085)
y = np.arange(len(P))
ax.axvspan(0.75, 1.0, color="#E6EEF5", zorder=0); ax.axvline(0.5, color="#6B6B6B", lw=0.8, ls=(0, (3, 2)), zorder=1)
for i in y:
    ax.plot([P.variation_percentile[i], P.activity_percentile[i]], [i, i], color="#B5B5B5", lw=0.7, zorder=1)
ax.scatter(P.activity_percentile, y, s=20, marker="D", facecolor="white", edgecolor="#B03A2E", lw=1.0, zorder=2, label="Module activity (Figure 6 value)")
ax.scatter(P.variation_percentile, y, s=22, marker="o", color="#1F4E79", zorder=3, label="Expression variation of the module's genes")
ax.set_yticks(y); ax.set_yticklabels(P.label, fontsize=7); ax.set_ylim(-0.8, len(P) - 0.2); ax.set_xlim(0, 1.02)
ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); ax.set_xticklabels(["0", "25", "50", "75", "100"])
ax.set_xlabel("Percentile rank of the dataset among 106 datasets"); ax.tick_params(axis="y", length=0)
ax2 = ax.twinx(); ax2.set_ylim(ax.get_ylim()); ax2.set_yticks(y); ax2.set_yticklabels(P.dataset, fontsize=7); ax2.tick_params(length=0)
ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)
ax.text(0.5, len(P) - 0.05, "chance", ha="center", va="bottom", fontsize=7, color="#6B6B6B")
ax.text(0.875, len(P) - 0.05, "top quarter", ha="center", va="bottom", fontsize=7, color="#3B5B7A")
fig.legend(loc="upper left", bbox_to_anchor=(0.015, 0.995), ncol=1, fontsize=8, handletextpad=0.4)
fig.text(0.5, 0.955, "Designed perturbation \u2192 matching module", fontsize=9, ha="left", va="center")
fig.savefig(out / "Design_module_pairs.png"); plt.close(fig)
print("written to", out)
