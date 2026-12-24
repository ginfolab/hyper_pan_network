# WGCNA settings of Figure 2: beta (6, 9, 12) x deepSplit (0-4) x minimum module size (2, 5, 10, 20) = 60 settings, U = 5-12 and 15.
# Inputs: folder EDGES with wg<beta>_<U>.csv written by wgcna_edges.py, and the RegulonDB table. Output: wgcna_settings_grid.csv
# Usage: EDGES=<folder> Rscript wgcna_settings_grid.R   (module-eigengene merging is left out here; it changes no module at U >= 6)
here <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); source(file.path(dirname(here), "grid_functions.R")); suppressMessages({library(fastcluster); library(dynamicTreeCut)})
EDGES <- Sys.getenv("EDGES", "."); BETAS <- if (nzchar(Sys.getenv("BETAS"))) as.integer(strsplit(Sys.getenv("BETAS"), ",")[[1]]) else c(6L, 9L, 12L); US <- if (nzchar(Sys.getenv("US"))) as.integer(strsplit(Sys.getenv("US"), ",")[[1]]) else c(5:12, 15L); out <- list()
for (b in BETAS) for (u in US) { e <- fread(file.path(EDGES, sprintf("wg%d_%d.csv", b, u))); g <- sort(unique(c(e$a, e$b))); M <- matrix(0, length(g), length(g)); i <- match(e$a, g); j <- match(e$b, g)
  M[cbind(i, j)] <- e$v; M[cbind(j, i)] <- e$v; diag(M) <- 1; D <- 1 - M; rm(M); h <- fastcluster::hclust(as.dist(D), method = "average")
  for (ds in 0:4) for (ms in c(2, 5, 10, 20)) { l <- cutreeDynamic(dendro = h, distM = D, deepSplit = ds, pamRespectsDendro = FALSE, minClusterSize = ms, verbose = 0); k <- l != 0
    if (any(k)) out[[length(out) + 1]] <- cbind(beta = b, deepSplit = ds, min_module_size = ms, U = u, score(setNames(as.integer(factor(l[k])), g[k]))) } }
r <- rbindlist(out); fwrite(r, file.path(OUTDIR, "wgcna_settings_grid.csv"))
print(r[, .(genes_covered = max(genes_covered), operon_pairs = max(operon_pairs)), by = .(beta, deepSplit, min_module_size)][order(-genes_covered)][1:5])
