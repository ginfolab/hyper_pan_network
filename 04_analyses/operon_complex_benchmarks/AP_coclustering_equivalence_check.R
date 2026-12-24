# Is the hyperedge network the same as an AP co-clustering count network?
# Counts, for every gene pair, the datasets in which both genes sit in the same AP cluster, and compares this count with
#   1. the support of the pair in the 2-item itemsets (all pairs that share an AP cluster at least once),
#   2. the U in the edge list of the hyperedge-based network used in Figure 2,
#   3. the largest U among the closed itemsets (U >= 15) that contain the pair, i.e. clique expansion of the hyperedges.
# Result: 1 and 2 identical for all 9,475,840 pairs; 3 gives the same 9,764 pairs with the same weights.
# The maximum itemset length set in Eclat (100 genes) was never reached: the longest closed itemset has 25 genes.
# Environment variable BASE: folder with the input files (closed itemsets: step 5 of 01_pipeline).
suppressMessages(library(data.table))
B <- Sys.getenv("BASE", "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/")
ap <- fread(paste0(B, "PCC/APcluster_info/AP_info_all_0.5.txt"))     # batch_cluster (dataset_cluster), ID (Ec_ gene)
ap[, Dataset := sub("_[0-9]+$", "", batch_cluster)]
stopifnot(!any(duplicated(ap[, .(Dataset, ID)])))                    # each gene in at most one cluster per dataset
pp <- ap[ap, on = "batch_cluster", allow.cartesian = TRUE, nomatch = 0][ID < i.ID, .(g1 = ID, g2 = i.ID)]
cc <- pp[, .(U_coclust = .N), by = .(g1, g2)]

h2 <- as.data.table(readRDS(paste0(B, "Escherichia_coli_2items_AP0.5PCC_Uall.RDS")))
h2[, c("a","b") := tstrsplit(Itemsets, ",", fixed = TRUE)][, `:=`(g1 = pmin(a, b), g2 = pmax(a, b))]
m <- merge(h2[, .(g1, g2, U = Universality)], cc, by = c("g1","g2"), all = TRUE)
cat("2-item itemsets vs co-clustering: equal", m[U == U_coclust, .N], "of", nrow(m), "\n")

hc <- as.data.table(readRDS(paste0(B, "PCC/final_Hyper_edge_U_clean.RDS")))
hc[, `:=`(g1 = pmin(Source, Target), g2 = pmax(Source, Target))]
m2 <- merge(hc[, .(g1, g2, Uh = Universality)], cc, by = c("g1","g2"), all = TRUE)
cat("edge list of Figure 2 vs co-clustering: equal", m2[Uh == U_coclust, .N], "of", nrow(m2),
    "; U >= 15 pairs", m2[Uh >= 15, .N], "vs", m2[U_coclust >= 15, .N], "\n")

x <- as.data.table(readRDS(paste0(B, "Escherichia_coli_closed_U15.RDS")))
g <- strsplit(x$Itemsets, ",", fixed = TRUE); L <- lengths(g)
cat("closed itemsets at U >= 15:", nrow(x), "| genes per itemset", min(L), "to", max(L), "(limit in Eclat: 100)\n")
best <- NULL
for (k in sort(unique(L))) {                                          # all pairs of the itemsets with k genes, largest U per pair
  r <- which(L == k); m <- matrix(unlist(g[r]), nrow = k); cb <- combn(k, 2)
  a <- as.vector(m[cb[1, ], ]); b <- as.vector(m[cb[2, ], ])
  t <- data.table(g1 = pmin(a, b), g2 = pmax(a, b), Ux = rep(x$Universality[r], each = ncol(cb)))[, .(Ux = max(Ux)), by = .(g1, g2)]
  best <- rbind(best, t)[, .(Ux = max(Ux)), by = .(g1, g2)]
}
m3 <- merge(best, cc[U_coclust >= 15], by = c("g1", "g2"), all = TRUE)
cat("clique expansion of the closed itemsets vs co-clustering at U >= 15: equal", m3[Ux == U_coclust, .N], "of", nrow(m3), "pairs\n")
