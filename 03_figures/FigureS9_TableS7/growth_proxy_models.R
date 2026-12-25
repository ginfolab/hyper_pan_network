# Clade 2 against Clade 1, units of Regions 1 and 2: the edge types in the original networks and after removal of a growth proxy,
# either the ribosomal-protein genes or the first principal component of the expression data. Same mixed model as in FigureS9_analysis.R.
# Usage: Rscript growth_proxy_models.R <New_Escherichia_coli folder> [output folder]
# Run S9B_growth_partial.R first, once as it is and once with PROXY=PC1.
# Inputs under the folder:
#   FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv, S9B_growth_partial_unit_strengths.csv, S9B_growth_partial_unit_strengths_PC1.csv
#   FigureS9B_scheme2/TableS1_cladefix_sample_counts.csv; Dataset_features_curated.csv (column `mapping`)
#   Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt, Unit_Region_Mapping_scheme2.txt
suppressMessages({library(data.table); library(lme4); library(lmerTest)})
args <- commandArgs(TRUE); B <- if (length(args)) args[1] else "."; OUT <- if (length(args) > 1) args[2] else "."; f <- function(...) file.path(B, ...)
clade <- fread(f("Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt")); region <- fread(f("Figure6_scheme2_2026-12-17/Unit_Region_Mapping_scheme2.txt"))[, .(unit = Unit, Region)]
cov <- fread(f("FigureS9B_scheme2/TableS1_cladefix_sample_counts.csv"))[, .(Dataset, Sample_Count, K12 = K12_genome_coverage_Recall)]; feat <- fread(f("Dataset_features_curated.csv"))[, .(Dataset, mapping)]
ds <- merge(merge(clade, cov, by = "Dataset"), feat, by = "Dataset")[, `:=`(K12c = as.numeric(scale(K12)), mapz = as.numeric(scale(mapping)), log_n = log(Sample_Count))]
raw <- fread(f("FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv"))[, .(unit = Community, Dataset, Valid_Nodes, IM = d_S_IM + d_U_IM, IG = d_S_IG + d_U_IG, CG = d_S_CG + d_U_CG, Acc = d_Acc, Qc = Modularity)]
partial <- function(s) fread(f(paste0("FigureS9B_scheme2/S9B_growth_partial_unit_strengths", s, ".csv")))[, .(unit, Dataset, Valid_Nodes, IM, IG, CG, Acc, Qc)]
one <- function(x, name) {
  x <- merge(merge(x[Valid_Nodes >= 3 & Qc >= 0], region, by = "unit"), ds, by = "Dataset")[Clade %in% c("Clade_1", "Clade_2") & Region %in% c("Region_1", "Region_2")]
  x[, `:=`(IM = 2 * IM / Valid_Nodes, IG = 2 * IG / Valid_Nodes, CG = 2 * CG / Valid_Nodes, Acc = Acc / Valid_Nodes, Clade2 = as.integer(Clade == "Clade_2"), log_size = log(Valid_Nodes))]
  rbindlist(lapply(c("IM", "IG", "CG", "Acc"), function(e) {
    m <- suppressMessages(lmer(as.formula(paste0("log1p(", e, ") ~ Clade2 + log_size + log_n + K12c + mapz + (1|unit) + (1|Dataset)")), x)); s <- summary(m)$coefficients; ci <- confint(m, parm = "Clade2", method = "Wald")
    data.table(networks = name, edge = e, fold = exp(s["Clade2", 1]), low = exp(ci[1]), high = exp(ci[2]), p = s["Clade2", 5], unit_dataset_pairs = nrow(x)) }))[, p_BH := p.adjust(p, "BH")][]
}
res <- rbind(one(raw, "original"), one(partial(""), "without the ribosomal-protein proxy"), one(partial("_PC1"), "without the first principal component"))
fwrite(res, file.path(OUT, "growth_proxy_models.csv")); print(res, digits = 3)
