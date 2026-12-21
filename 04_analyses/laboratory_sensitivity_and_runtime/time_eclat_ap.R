# runtime of the itemset-mining and AP-clustering steps.
# Eclat: the same calls as "From integrating the TPM files to Apriori (histogram-based statistical network features).R"
# on 03_data/AP_info_all_0.5.txt (pairs, maximal itemsets, closed itemsets with tidLists; U >= 15).
# AP: Pearson correlation, BH-adjusted p >= 0.05 set to 0, apcluster(q = 0.5), on six datasets that span
# the range of gene numbers (1,648 to 7,442 genes in the AP clusters).
# Usage: Rscript time_eclat_ap.R <AP_info_all_0.5.txt> <folder with one sub-folder per GSE holding TPM.txt> [out]
suppressMessages({library(apcluster); library(arules); library(Hmisc)})
a <- commandArgs(TRUE)
ap_file <- a[1]; D <- a[2]; out <- if (length(a) > 2) a[3] else "runtime"
dir.create(out, showWarnings = FALSE)
cat("R", R.version.string, "apcluster", as.character(packageVersion("apcluster")),
    "arules", as.character(packageVersion("arules")), "cores", parallel::detectCores(), "\n")
res <- list()
tm <- function(label, expr) {
  invisible(gc(reset = TRUE)); t <- system.time(v <- force(expr)); g <- gc()
  res[[length(res) + 1]] <<- data.frame(step = label, elapsed_s = unname(t["elapsed"]), peak_Rmem_MB = sum(g[, ncol(g)]))
  cat(label, round(t["elapsed"], 1), "s\n"); v
}
groceries <- tm("read transactions", read.transactions(ap_file, format = "single", sep = "\t", header = TRUE,
                                                       cols = c("batch_cluster", "ID")))
gf <- groceries[, itemFrequency(groceries, type = "absolute") >= 15]; gf <- gf[size(gf) > 1]
supp <- 15 / length(groceries)
pr <- tm("eclat pairs (maxlen 2) U>=15", eclat(groceries, parameter = list(support = supp, minlen = 2, maxlen = 2),
                                                control = list(verbose = FALSE)))
cat("pairs", length(pr), "\n")
mx <- tm("eclat maximal itemsets U>=15", eclat(groceries, parameter = list(support = supp, minlen = 2, maxlen = 100,
                                                target = "maximally frequent itemsets"), control = list(verbose = FALSE)))
cat("maximal itemsets", length(mx), "\n")
cl <- tm("eclat closed itemsets U>=15 (with tidLists)",
         eclat(gf, parameter = list(support = supp, minlen = 2, maxlen = 100, target = "closed frequent itemsets",
                                    tidLists = TRUE), control = list(verbose = FALSE)))
cat("closed itemsets", length(cl), "\n")
write.csv(do.call(rbind, res), file.path(out, "eclat_runtime.csv"), row.names = FALSE)
ids <- c("GSE160082", "GSE227624", "GSE159494", "GSE202144", "GSE164236", "GSE165421")
rows <- list()
for (g in ids) {
  f <- file.path(list.files(D, pattern = paste0("^", g), full.names = TRUE)[1], "TPM.txt")
  m <- as.matrix(read.delim(f, row.names = 1, check.names = FALSE)); m <- m[apply(m, 1, max) > 5, , drop = FALSE]
  t1 <- system.time({
    cr <- rcorr(t(m), type = "pearson"); r <- cr$r; p <- cr$P
    pa <- p; pa[upper.tri(pa)] <- p.adjust(p[upper.tri(p)], "BH"); pa[lower.tri(pa)] <- t(pa)[lower.tri(pa)]; diag(pa) <- 0
    r[pa >= 0.05] <- 0; diag(r) <- 1 })
  invisible(gc(reset = TRUE))
  t2 <- system.time(a <- apcluster(r, q = 0.5))
  gm <- gc()
  rows[[g]] <- data.frame(dataset = g, genes = nrow(m), samples = ncol(m), correlation_s = unname(t1["elapsed"]),
                          ap_s = unname(t2["elapsed"]), ap_clusters = length(a@clusters), peak_Rmem_MB = sum(gm[, ncol(gm)]))
  print(rows[[g]]); rm(cr, r, p, pa, a); invisible(gc())
  write.csv(do.call(rbind, rows), file.path(out, "ap_runtime_six_datasets.csv"), row.names = FALSE)
}
