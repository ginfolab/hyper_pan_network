# Gene -> module maps of the core network rebuilt at U >= 12, 15, 18 .
# Same network and Louvain settings as U_module_stability.R (weight U^2, resolution 1, level 1);
# of 20 seeds, the partition with the highest weighted modularity is kept.
# Usage: Rscript make_module_maps.R <New_Escherichia_coli folder> <output folder>
suppressMessages({library(data.table); library(igraph)})
a <- commandArgs(TRUE); B <- a[1]; OUT <- a[2]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
P <- as.data.table(readRDS(file.path(B, "PCC/Escherichia_coli_2items_AP0.5PCC_Uall.RDS")))[Universality >= 12]
P[, c("a","b") := tstrsplit(Itemsets, ",", fixed = TRUE)]
ann <- as.data.table(readRDS(file.path(B, "Module_Gene_Region_Annotation.RDS")))
gn <- unique(ann[, .(gene = Ec_clustid, Gene_name)])
summ <- list()
for (u in c(12, 15, 18)) {
  e <- P[Universality >= u]; g <- graph_from_data_frame(e[, .(a, b)], directed = FALSE); w <- e$Universality^2
  best <- NULL; bq <- -Inf; qs <- numeric(20)
  for (s in 1:20) { set.seed(s); cl <- cluster_louvain(g, weights = w, resolution = 1)
    m <- cl$memberships[1, ]; q <- modularity(g, m, weights = w); qs[s] <- q
    if (q > bq) { bq <- q; best <- m; bs <- s } }
  y <- data.table(gene = V(g)$name, Module = paste0("Module_", best))
  y <- merge(y, gn, by = "gene", all.x = TRUE)
  fwrite(y, file.path(OUT, sprintf("module_map_U%d.csv", u)))
  summ[[length(summ)+1]] <- data.table(U = u, best_seed = bs, Q = bq, Q_median = median(qs), genes = uniqueN(y$gene),
    modules = uniqueN(y$Module), modules_gt20 = sum(table(unique(y[, .(gene, Module)])$Module) > 20))
}
s <- rbindlist(summ); fwrite(s, file.path(OUT, "module_map_summary.csv")); print(s)
