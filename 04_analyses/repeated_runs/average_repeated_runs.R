# In six datasets some samples were sequenced in more than one run, and each run was used as one sample. Here the TPM values of the runs of each
# sample are averaged, and the affinity propagation (AP) clustering of these datasets is repeated as in 01_pipeline: genes with TPM >= 5 in at least one sample,
# signed Pearson correlations with BH FDR >= 0.05 set to zero, preference quantile 0.5.
# Usage: Rscript average_repeated_runs.R <New_Escherichia_coli folder> [output folder] [dataset ...]
# Input: PCC/New_pangenome_Escherichia_coli_TPM5.xlsx under the folder; runs_of_the_same_sample.csv next to this script.
# Output: AP_info_runs_averaged.txt (columns as in 05_data/AP_info_all_0.5.txt), read by compare_core_network.py. About 5 minutes and up to 3 GB of memory per dataset.
suppressMessages({library(readxl); library(apcluster)})
args <- commandArgs(TRUE); B <- args[1]; OUT <- if (length(args) > 1) args[2] else "."; here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
runs <- read.csv(file.path(here, "runs_of_the_same_sample.csv")); sets <- if (length(args) > 2) args[-(1:2)] else unique(runs$dataset)
res <- do.call(rbind, lapply(sets, function(d) {
  t <- read_excel(file.path(B, "PCC/New_pangenome_Escherichia_coli_TPM5.xlsx"), sheet = d, .name_repair = "minimal"); id <- sub(".*&", "", t[[1]]); x <- as.matrix(t[, -1])
  k <- !duplicated(id); x <- x[k, ]; rownames(x) <- id[k]; r <- runs[runs$dataset == d, ]; stopifnot(setequal(colnames(x), r$run))
  s <- r$geo_sample[match(colnames(x), r$run)]; m <- t(rowsum(t(x), s) / as.vector(table(s)[sort(unique(s))]))
  m <- m[apply(m, 1, max) >= 5 & apply(m, 1, sd) > 0, ]; n <- ncol(m); r <- cor(t(m)); r[r > 1] <- 1; r[r < -1] <- -1; u <- upper.tri(r)
  p <- 2 * pt(-abs(r[u]) * sqrt((n - 2) / pmax(1 - r[u]^2, 1e-300)), n - 2); v <- r[u]; v[p.adjust(p, "BH") >= 0.05] <- 0; r[u] <- v; r <- t(r); r[u] <- t(r)[u]; diag(r) <- 1
  set.seed(1); a <- apcluster(r, q = 0.5); cat(d, ncol(x), "runs,", n, "samples,", nrow(m), "genes,", length(a@exemplars), "clusters\n")
  data.frame(batch_cluster = paste0(d, "_", labels(a, type = "enum")), ID = sub("^(Ec_)?", "Ec_", rownames(m))) }))
write.table(res, file.path(OUT, "AP_info_runs_averaged.txt"), quote = FALSE, sep = "\t", row.names = FALSE)
