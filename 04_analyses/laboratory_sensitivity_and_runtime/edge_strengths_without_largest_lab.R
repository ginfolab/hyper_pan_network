# Edge-type strengths of Clade 2 relative to Clade 1 (mixed models of Figure S9B, Regions 1 and 2) without the datasets of the laboratory with the most datasets.
# Usage: Rscript edge_strengths_without_largest_lab.R <New_Escherichia_coli folder> <dataset_lab.csv>
# Inputs under the folder: the files read by 03_figures/FigureS9_TableS7/FigureS9_analysis.R; the models are the same.
suppressMessages({library(data.table); library(lme4); library(lmerTest)})
args <- commandArgs(TRUE); f <- function(...) file.path(args[1], ...)
raw <- fread(f("FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv"))
drop <- intersect(names(raw), c("Clade", "Region", "SubRegion")); if (length(drop)) raw[, (drop) := NULL]
clade <- fread(f("Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt")); region <- fread(f("Figure6_scheme2_2026-12-17/Unit_Region_Mapping_scheme2.txt"))
cov <- fread(f("FigureS9B_scheme2/TableS1_cladefix_sample_counts.csv")); feat <- fread(f("Dataset_features_curated.csv")); lab <- fread(args[2])
ds <- merge(merge(merge(clade[, .(Dataset, Clade)], cov[, .(Dataset, Sample_Count, K12 = K12_genome_coverage_Recall)], by = "Dataset"), feat[, .(Dataset, mapping)], by = "Dataset"), lab, by = "Dataset")
stopifnot(nrow(ds) == 106)
ds[, `:=`(K12c = as.numeric(scale(K12)), mapz = as.numeric(scale(mapping)), log_n = log(Sample_Count))]
d <- merge(merge(raw, ds, by = "Dataset"), region[, .(Community = Unit, Region)], by = "Community")
d <- d[Ratio_Silenced == 0 & Clade %in% c("Clade_1", "Clade_2") & Region %in% c("Region_1", "Region_2")]
d[, `:=`(IM = 2*(d_S_IM + d_U_IM)/Valid_Nodes, IG = 2*(d_S_IG + d_U_IG)/Valid_Nodes, CG = 2*(d_S_CG + d_U_CG)/Valid_Nodes, Acc = d_Acc/Valid_Nodes, Clade2 = as.integer(Clade == "Clade_2"), log_size = log(Valid_Nodes))]
fit <- function(x) { r <- rbindlist(lapply(c("IM", "IG", "CG", "Acc"), function(e) {
  s <- summary(suppressMessages(lmer(as.formula(paste0("log1p(", e, ") ~ Clade2 + log_size + log_n + K12c + mapz + (1|Community) + (1|Dataset)")), data = x)))$coefficients["Clade2", ]
  data.table(edge = e, fold = exp(s[["Estimate"]]), low = exp(s[["Estimate"]] - 1.96*s[["Std. Error"]]), high = exp(s[["Estimate"]] + 1.96*s[["Std. Error"]]), p = s[["Pr(>|t|)"]]) }))
  r[, p_BH := p.adjust(p, "BH")]; print(r[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)]) }
big <- names(sort(table(ds$lab), decreasing = TRUE))[1]
cat("All datasets of Clades 1 and 2:", uniqueN(d$Dataset), "\n"); fit(d)
cat("Without", big, ":", uniqueN(d[lab != big]$Dataset), "\n"); fit(d[lab != big])
