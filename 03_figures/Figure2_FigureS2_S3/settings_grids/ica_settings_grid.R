# ICA settings of Figure 2: D'Agostino base (300, 550, 800) x Louvain resolution (1 to 2,048) x edge weight (s, s^2) = 72 settings, U = 5-12.
# Inputs: ica_pair_support_base<300|550|800>_s1.csv.gz (ica_votes_base300.py with the base as third argument) and the RegulonDB table.
# Output: ica_settings_grid.csv; then ten seeds for the two best settings (ica_settings_seeds.csv). Usage: Rscript ica_settings_grid.R
here <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); source(file.path(dirname(here), "grid_functions.R")); suppressMessages(library(igraph))
first_level <- function(cl) { m <- cl$memberships; if (is.null(m) || !nrow(m)) as.integer(membership(cl)) else as.integer(m[1, ]) }
run <- function(bases, resolutions, weights, seeds, U = 5:12) rbindlist(lapply(bases, function(b) {
  v <- fread(cmd = sprintf("gzip -dc '%s'", inp(sprintf("ica_pair_support_base%d_s1.csv.gz", b))))[s >= min(U)][order(-s, a, b)]
  rbindlist(lapply(U, function(u) { e <- v[s >= u]; if (nrow(e) < 2) return(NULL); g <- graph_from_data_frame(e[, .(a, b)], directed = FALSE)
    rbindlist(lapply(resolutions, function(r) rbindlist(lapply(weights, function(w) rbindlist(lapply(seeds, function(z) { set.seed(z)
      m <- setNames(as.integer(factor(first_level(cluster_louvain(g, weights = e$s^w, resolution = r)))), V(g)$name)
      cbind(base = b, resolution = r, weight_exponent = w, U = u, seed = z, score(m)) })))))) })) }))
RES <- if (nzchar(Sys.getenv("RES"))) as.numeric(strsplit(Sys.getenv("RES"), ",")[[1]]) else 2^(0:11); BASES <- if (nzchar(Sys.getenv("BASES"))) as.integer(strsplit(Sys.getenv("BASES"), ",")[[1]]) else c(300L, 550L, 800L)
g <- run(BASES, RES, 1:2, 2026); fwrite(g, file.path(OUTDIR, "ica_settings_grid.csv"))
best <- g[, .(genes_covered = max(genes_covered), operon_pairs = max(operon_pairs)), by = .(base, resolution, weight_exponent)][order(-genes_covered)]; print(head(best, 5))
s <- rbindlist(lapply(1:2, function(i) run(best$base[i], best$resolution[i], best$weight_exponent[i], 2026:2035))); fwrite(s, file.path(OUTDIR, "ica_settings_seeds.csv"))
print(s[, .(genes_covered = mean(genes_covered), operon_pairs = mean(operon_pairs)), by = .(base, resolution, weight_exponent, U)][, .SD[which.max(genes_covered)], by = .(base, resolution, weight_exponent)])
