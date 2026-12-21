# is the hyperedge network the same as an AP co-clustering count network?
# Counts, for every gene pair, the datasets in which both genes sit in the same AP cluster, and compares with U.
# Result: identical for all 9,475,840 pairs, both for the 2-item itemsets used in Figure 2A-C and for the
# clique-expanded closed itemsets used in Figure 2D; the U >= 15 core network has 9,764 pairs either way.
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
cat("clique expansion vs co-clustering: equal", m2[Uh == U_coclust, .N], "of", nrow(m2),
    "; U >= 15 pairs", m2[Uh >= 15, .N], "vs", m2[U_coclust >= 15, .N], "\n")
