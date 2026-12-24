# Core network of gene pairs (U >= 15) and its Louvain modules.
# The U of a gene pair is the number of datasets in which both genes are in the same AP cluster (= the support of the pair in the Eclat output of step 5).
# Louvain (igraph): edge weight U^2, resolution 1. Level 1 of the hierarchy = the modules of the paper, the highest level = the pair-based groups of Figure S19.
# The partition of the paper was computed once without a fixed random seed. It is stored in 05_data/core_network_louvain_modules.csv and is used by all later steps;
# a new run gives a very similar, but not identical, partition. This script prints how similar it is.
# Usage:  Rscript "Core network and Louvain modules.R" [AP_info_all_0.5.txt] [output folder] [seed]
# Output: core_network_edges_U15.csv, core_network_nodes_U15.csv (genes, largest U of their pairs, and the three Louvain levels of the new run)
suppressMessages({library(data.table); library(Matrix); library(igraph)})
a <- commandArgs(TRUE); here <- dirname(sub("^--file=", "", gsub("~\\+~", " ", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
data <- file.path(here, "..", "05_data"); AP <- if (length(a) > 0) a[1] else file.path(data, "AP_info_all_0.5.txt")
OUT <- if (length(a) > 1) a[2] else "."; SEED <- if (length(a) > 2) as.integer(a[3]) else 1L; U <- 15
ap <- fread(AP); genes <- sort(unique(ap$ID)); clusters <- unique(ap$batch_cluster)
B <- sparseMatrix(match(ap$batch_cluster, clusters), match(ap$ID, genes), x = 1, dims = c(length(clusters), length(genes)))
S <- as.data.table(summary(triu(crossprod(B), 1)))[x >= U]                      # one AP cluster per gene and dataset, so shared clusters = datasets
E_ <- S[, .(gene1 = genes[i], gene2 = genes[j], U = as.integer(x))]
g <- graph_from_data_frame(E_, directed = FALSE)
set.seed(SEED); cl <- cluster_louvain(g, weights = E(g)$U^2, resolution = 1); L <- cl$memberships
N <- data.table(gene = V(g)$name, max_U = sapply(incident_edges(g, V(g)), function(e) max(e$U)))
for (k in seq_len(nrow(L))) N[, paste0("level_", k) := L[k, ]]
dir.create(OUT, showWarnings = FALSE, recursive = TRUE); fwrite(E_, file.path(OUT, "core_network_edges_U15.csv")); fwrite(N, file.path(OUT, "core_network_nodes_U15.csv"))
cat(nrow(E_), "gene pairs,", nrow(N), "genes,", uniqueN(N$level_1), "modules in this run\n")
paper <- fread(file.path(data, "core_network_louvain_modules.csv")); m <- as.integer(factor(paper$Module))[match(N$gene, paper$gene)]
cat("modules of the paper:", uniqueN(paper$Module), "| adjusted Rand index between the two partitions:", round(compare(N$level_1, m, "adjusted.rand"), 3), "\n")
cat("modularity (weight U^2): this run", round(modularity(g, N$level_1, weights = E(g)$U^2), 4), "| paper", round(modularity(g, m, weights = E(g)$U^2), 4), "\n")
