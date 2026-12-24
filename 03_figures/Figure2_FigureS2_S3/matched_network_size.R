# The networks of Figure 2 at matched network size (number of genes), and against degree-preserving random networks.
# Part 1 (data/Figure2_new_data.csv only): operons matched one to one, modularity and clustering coefficient at the size of the
#   core network (the cutoff at which each network is closest to 2,604 genes), and the network sizes at which the
#   hyperedge-based network matches more operons than each other network. Between two cutoffs the number of operons is
#   interpolated linearly on the logarithm of the number of genes.
# Part 2 (edge lists of Figure2.R in BASE/PCC): modularity (Louvain, unweighted) and global clustering coefficient of the
#   hyperedge-based and the two correlation networks at this size, and of 20 rewired copies with the same gene degrees.
# Usage: Rscript matched_network_size.R        environment variable BASE = folder with PCC/ (part 2 is skipped if it is missing)
# Output: printed tables and matched_network_size.csv
suppressMessages({library(data.table); library(igraph)})
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), fixed = TRUE)))
B <- Sys.getenv("BASE", "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/")
d <- fread(file.path(here, "data", "Figure2_new_data.csv"))[!is.na(operons_D) & !is.na(n_nodes)]
core <- d[method == "Hyperedge_net" & U == 15, n_nodes]
near <- d[, .SD[which.min(abs(log(n_nodes / core)))], by = method][, .(method, U, n_nodes, n_edges, modularity, clustering, operons = operons_D)]
cat("At the size of the core network (", core, "genes):\n"); print(near)
f <- function(m, x) { e <- d[method == m][order(n_nodes)]; approx(log(e$n_nodes), e$operons_D, log(x), ties = mean)$y }
x <- seq(350, 6200, 10); h <- f("Hyperedge_net", x)
for (m in setdiff(unique(d$method), "Hyperedge_net")) {
  s <- h > f(m, x); ok <- !is.na(s); r <- rle(s[ok]); end <- cumsum(r$lengths); st <- c(1, head(end, -1) + 1); xs <- x[ok]
  cat(m, ":", paste0(xs[st], "-", xs[end], " genes ", ifelse(r$values, "hyperedge-based network higher", "this network higher or equal"), collapse = "; "), "\n")
}
sizes <- c(1000, 1500, 2000, core, 3000, 4000, 5000)
print(dcast(CJ(method = unique(d$method), genes = sizes)[, operons := round(f(method[1], genes)), by = method], method ~ genes, value.var = "operons"))
edges <- c(Hyperedge_net = "final_Hyper_edge_U_clean.RDS", single_net_CorCut001 = "final_old001_method_gene_pair_U_clean.RDS",
           single_net_CorCut005 = "final_old005_method_gene_pair_U_clean.RDS")
near[, c("modularity_rewired", "clustering_rewired") := NA_real_]
if (all(file.exists(file.path(B, "PCC", edges)))) for (m in names(edges)) {
  e <- as.data.table(readRDS(file.path(B, "PCC", edges[[m]])))[Universality >= near[method == m, U]]
  g <- simplify(graph_from_data_frame(e[, .(Source, Target)], directed = FALSE))
  z <- sapply(1:20, function(s) { set.seed(s); r <- rewire(g, keeping_degseq(niter = 10 * ecount(g))); c(max(cluster_louvain(r)$modularity), transitivity(r, "global")) })
  near[method == m, c("modularity_rewired", "clustering_rewired") := as.list(rowMeans(z))]
}
print(near); fwrite(near, "matched_network_size.csv")
