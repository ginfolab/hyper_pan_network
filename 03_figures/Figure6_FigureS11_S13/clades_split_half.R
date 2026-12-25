# Clades defined on one random half of the modules, edge strengths of Clades 1 and 2 compared in the other half.
# The clades of Figure 6 are defined by Q_c, which contains the edges within the units; this check removes that dependence.
# Usage: Rscript clades_split_half.R <New_Escherichia_coli folder> [output folder] [number of splits, default 1000] [cores, default 2]
# Inputs: as FigureS9_analysis.R (edge strengths, sample counts, mapping rate, unit regions) and Figure6_Heatmap_Matrix_Ordered_scheme2.csv (Figure6.R)
# In each split half of the parent modules (submodules stay with their module) define three clades as in Figure 6 (Euclidean distance, Ward.D2),
# numbered by mean modularity; the mixed model of Figure S9B is then fitted to the units of Regions 1 and 2 in the other half.
# Output: clades_split_half.csv (one row per split and edge type)
suppressMessages({library(data.table); library(lme4); library(lmerTest); library(parallel)})
args <- commandArgs(TRUE); B <- args[1]; OUT <- if (length(args) > 1) args[2] else "."; N <- if (length(args) > 2) as.integer(args[3]) else 1000L; cores <- if (length(args) > 3) as.integer(args[4]) else 2L
f <- function(...) file.path(B, ...)
raw  <- fread(f("FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv"))
clade <- fread(f("Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt"))
unit <- fread(f("Figure6_scheme2_2026-12-17/Unit_Region_Mapping_scheme2.txt"))
cov  <- fread(f("FigureS9B_scheme2/TableS1_cladefix_sample_counts.csv")); feat <- fread(Filter(file.exists, c(f("Dataset_features_curated.csv"), f("Figure6_scheme2_2026-12-17/Dataset_features_curated.csv")))[1])
heat <- read.csv(f("Figure6_scheme2_2026-12-17/Figure6_Heatmap_Matrix_Ordered_scheme2.csv"), row.names = 1, check.names = FALSE); heat[is.na(heat)] <- 0; heat <- as.matrix(heat)
parent <- unique(raw[, .(Community, Parent_Module)]); parent <- setNames(parent$Parent_Module, parent$Community)[colnames(heat)]
info <- merge(merge(clade, cov[, .(Dataset, Sample_Count, K12_cov = K12_genome_coverage_Recall)], by = "Dataset"), feat[, .(Dataset, mapping)], by = "Dataset")
info[, `:=`(K12c = as.numeric(scale(K12_cov)), mapz = as.numeric(scale(mapping)), log_n = log(Sample_Count))]
raw[, `:=`(IM = 2*(d_S_IM + d_U_IM)/Valid_Nodes, IG = 2*(d_S_IG + d_U_IG)/Valid_Nodes, CG = 2*(d_S_CG + d_U_CG)/Valid_Nodes, Acc = d_Acc/Valid_Nodes)]
raw[, c("Clade", "Region", "SubRegion") := NULL]
d <- merge(raw[Ratio_Silenced == 0], unit[Region %in% c("Region_1", "Region_2"), .(Community = Unit, Region)], by = "Community")
d <- merge(d, info[, .(Dataset, K12c, mapz, log_n)], by = "Dataset")[, log_size := log(Valid_Nodes)]
fit <- function(x, e) {                      # the mixed model of FigureS9_analysis.R
  m <- suppressWarnings(suppressMessages(lmer(as.formula(paste0("log1p(", e, ") ~ Clade2 + log_size + log_n + K12c + mapz + (1|Community) + (1|Dataset)")), data = x, REML = TRUE)))
  s <- summary(m)$coefficients; c(fold = exp(s["Clade2", "Estimate"]), p = s["Clade2", "Pr(>|t|)"])
}
label <- function(X) { l <- cutree(hclust(dist(X), "ward.D2"), 3); setNames(match(l, order(-tapply(rowMeans(X), l, mean))), rownames(X)) }
fig6 <- label(heat); stopifnot(all(paste0("Clade_", fig6[clade$Dataset]) == clade$Clade))
compare <- function(l, units) {
  x <- d[Community %in% units & l[Dataset] %in% 1:2]; x[, Clade2 := as.integer(l[Dataset] == 2)]
  rbindlist(lapply(c("IM", "IG", "CG", "Acc"), function(e) { r <- fit(x, e); data.table(edge = e, fold = r["fold"], p = r["p"]) }))
}
cat("all units, clades of Figure 6\n"); print(compare(fig6, colnames(heat)))
RNGkind("L'Ecuyer-CMRG"); set.seed(2026); P <- sort(unique(parent)); half <- lapply(seq_len(N), function(i) sample(P, length(P) %/% 2))
res <- rbindlist(mclapply(seq_len(N), function(i) {
  a <- parent %in% half[[i]]; l <- label(heat[, a]); r <- compare(l, colnames(heat)[!a])
  r[, `:=`(split = i, n1 = sum(l == 1), n2 = sum(l == 2), n3 = sum(l == 3), same_as_Figure6 = mean(l == fig6))]
}, mc.cores = cores))
fwrite(res, file.path(OUT, "clades_split_half.csv"))
cat("splits:", uniqueN(res$split), "\n")
print(res[, .(median_fold = median(fold), low = quantile(fold, .025), high = quantile(fold, .975), splits_below_1 = sum(fold < 1), splits_p_below_0.05 = sum(p < 0.05)), by = edge])
print(unique(res[, .(split, n1, n2, n3, same_as_Figure6)])[, lapply(.SD, median), .SDcols = -"split"]); cat("smallest Clade 1 or 2:", min(res$n1, res$n2), "\n")
