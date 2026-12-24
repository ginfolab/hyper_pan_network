# Modules from gene pairs (Louvain, resolution 1, first level) with two edge weights:
#   pairs          U^2, as for the modules of the study
#   pairs_weighted U^2 * (m - 1) / (c + 1); m = size of the largest maximal itemset that contains both genes, c = number of their common neighbours
# usage: Rscript 01_modules_from_gene_pairs.R [U,U,...]; needs work/maximal_U<U>.csv. Output: work/<method>_U<U>.csv (gene, one column per seed 1-50).
suppressPackageStartupMessages({library(data.table); library(Matrix); library(igraph); library(parallel)})
a <- commandArgs(TRUE); US <- if (length(a)) as.integer(strsplit(a[1], ",")[[1]]) else c(5:12, 15, seq(20, 50, 5)); NC <- as.integer(Sys.getenv("NCORE", "2"))
ap <- fread("../../../05_data/AP_info_all_0.5.txt"); genes <- sort(unique(ap$ID)); cl <- as.integer(factor(ap$batch_cluster))
S <- summary(triu(tcrossprod(sparseMatrix(i = match(ap$ID, genes), j = cl, x = 1, dims = c(length(genes), max(cl)))), k = 1)); S <- data.table(i = S$i, j = S$j, s = as.integer(S$x))   # U of every gene pair
for (u in US) {
  gl <- lapply(strsplit(fread(sprintf("work/maximal_U%d.csv", u))$Itemsets, ","), sort); n <- lengths(gl)
  big <- rbindlist(lapply(sort(unique(n)), function(d) { M <- matrix(unlist(gl[n == d]), nrow = sum(n == d), byrow = TRUE); k <- combn(d, 2)
    unique(data.table(a = as.vector(M[, k[1, ]]), b = as.vector(M[, k[2, ]]), m = d)) }))[, .(m = max(m)), by = .(a, b)]
  E <- S[s >= u]; E[, `:=`(ga = genes[i], gb = genes[j])]; E[, `:=`(a = pmin(ga, gb), b = pmax(ga, gb))]; E <- merge(E, big, by = c("a", "b"), all.x = TRUE); stopifnot(!anyNA(E$m))
  N <- max(E$i, E$j); B <- sparseMatrix(i = c(E$i, E$j), j = c(E$j, E$i), x = 1, dims = c(N, N)); cn <- integer(nrow(E))
  for (st in seq(1L, nrow(E), 20000L)) { id <- st:min(st + 19999L, nrow(E)); cn[id] <- as.integer(rowSums(B[E$i[id], , drop = FALSE] * B[E$j[id], , drop = FALSE])) }
  E[, `:=`(pairs = s^2, pairs_weighted = s^2 * (m - 1) / (cn + 1))]
  g <- graph_from_data_frame(E[, .(i, j, pairs, pairs_weighted)], directed = FALSE)
  for (k in c("pairs", "pairs_weighted")) { w <- edge_attr(g, k)
    M <- do.call(cbind, mclapply(1:50, function(sd) { set.seed(sd); cluster_louvain(g, resolution = 1, weights = w)$memberships[1, ] }, mc.cores = NC))
    fwrite(data.table(gene = genes[as.integer(V(g)$name)], M), sprintf("work/%s_U%d.csv", k, u)) }
  cat(u, nrow(E), vcount(g), "\n")
}
