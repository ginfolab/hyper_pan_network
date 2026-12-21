# FigureS2_metrics.R - density and scale-free R2 for the five networks at U = 5-70 (Figure S2).
# Same definitions as the earlier script (Figure 2- Figure S3 .R): density = edge_density of the unweighted graph,
# scale-free R2 = R2 of lm(log10(Freq) ~ log10(degree)) over the degree frequency table.
# Community counts come from Figure2.R (fig2_*.csv, column n_communities).
# Runtime about 1 min. Check: original three networks match Final_statistics.RDS exactly
# (nodes, edges identical; density and R2 differ by < 1e-14).
suppressMessages(library(data.table))
INDIR <- Sys.getenv("INDIR", "."); OUTDIR <- Sys.getenv("OUTDIR", "."); inp <- function(f) file.path(INDIR, f)
sf <- function(a, b) {
  deg <- table(c(a, b)); n <- length(deg); m <- length(a)
  ft <- as.data.frame(table(as.integer(deg))); x <- as.numeric(as.character(ft$Var1)); y <- ft$Freq
  r2 <- if (length(x) > 1) summary(lm(log10(y) ~ log10(x)))$r.squared else NA_real_
  c(n_nodes = n, n_edges = m, density = 2 * m / (n * (n - 1)), ScaleFree_R2 = r2)
}
U <- 5:70; out <- list()
nets <- list(Hyperedge_net = "final_Hyper_edge_U_clean.RDS",
             single_net_CorCut001 = "final_old001_method_gene_pair_U_clean.RDS",
             single_net_CorCut005 = "final_old005_method_gene_pair_U_clean.RDS")
for (nm in names(nets)) {
  d <- as.data.table(readRDS(inp(nets[[nm]])))
  for (u in U) { s <- d[Universality >= u]; if (nrow(s)) out[[length(out) + 1]] <- c(list(method = nm, U = u), as.list(sf(s$Source, s$Target))) }
  rm(d); gc()
}
ica <- fread(cmd = paste("zcat", shQuote(inp("ica_pair_support_base300_s5.csv.gz"))))      # from ica_votes_base300.py
for (u in U) { s <- ica[s >= u]; if (nrow(s)) out[[length(out) + 1]] <- c(list(method = "ICA", U = u), as.list(sf(s$a, s$b))) }
w <- readRDS(inp("wgcna_cons_edges_top2pct.rds"))   # from Figure2.R: one row per pair and rank; the edge exists at U if rank U exists
for (u in U) { s <- w[rk == u]; if (nrow(s)) out[[length(out) + 1]] <- c(list(method = "WGCNA", U = u), as.list(sf(s$a, s$b))) }
res <- rbindlist(out)
f2 <- rbindlist(lapply(c("fig2_original3.csv", "fig2_ica.csv", "fig2_wgcna.csv"), function(f) fread(inp(f))), fill = TRUE)
res <- merge(res, f2[, .(method, U, n_communities)], by = c("method", "U"), all.x = TRUE)
# the three original networks past U = 70 (to their maximum U: 79 / 95 / 103), with seeded Louvain community counts
suppressMessages(library(igraph))
for (nm in names(nets)) {
  d <- as.data.table(readRDS(inp(nets[[nm]])))[Universality > 70]
  for (u in sort(unique(d$Universality))) {
    s <- d[Universality >= u]; g <- graph_from_data_frame(s[, .(Source, Target)], directed = FALSE)
    set.seed(2026); cl <- cluster_louvain(g)
    res <- rbind(res, c(list(method = nm, U = u), as.list(sf(s$Source, s$Target)), list(n_communities = length(sizes(cl)))), fill = TRUE)
  }
}
setorder(res, method, U)
fwrite(res, file.path(OUTDIR, "FigureS2_new_data.csv"))
