# sensitivity of the core-network modules to the U threshold.
# Rebuilds the gene-pair core network at U >= 12, 15, 18 (same table and Louvain settings as
# "E. coli hyperedges as a pairwise network for Gephi" lines 49-206: weight U^2, resolution 1),
# takes Louvain level 1 (= the published module level S1), 20 seeds per threshold, and compares with
# the published 617 modules (Gephi/Gephi_cluster_info.RDS, level 1).
# Usage: Rscript U_module_stability.R <New_Escherichia_coli folder> [output folder]
suppressMessages({library(data.table); library(igraph)})
args <- commandArgs(TRUE); B <- if (length(args)) args[1] else "."; OUT <- if (length(args) > 1) args[2] else "."
P <- as.data.table(readRDS(file.path(B, "PCC/Escherichia_coli_2items_AP0.5PCC_Uall.RDS")))[Universality >= 12]
P[, c("a","b") := tstrsplit(Itemsets, ",", fixed = TRUE)]
cl  <- readRDS(file.path(B, "Gephi/Gephi_cluster_info.RDS"))
ref <- setNames(cl$memberships[1, ], cl$names)                         # published modules
units <- fread(file.path(B, "FigureS9B_scheme2/inputs/units_666_genes.csv"))
ul <- units[, .(gene = unlist(strsplit(genes, ";"))), by = unit]
eval152 <- fread(file.path(B, "Figure6_scheme2_2026-12-17/Unit_Region_Mapping_scheme2.txt"))$Unit
refmods <- split(names(ref), ref); refsets3 <- refmods[lengths(refmods) >= 3]
unitsets152 <- split(ul$gene, ul$unit)[eval152]

run_u <- function(u, seed) {
  e <- P[Universality >= u]
  g <- graph_from_data_frame(e[, .(a, b)], directed = FALSE); E(g)$w <- e$Universality^2
  set.seed(seed); cl_ <- cluster_louvain(g, weights = E(g)$w, resolution = 1)
  setNames(cl_$memberships[1, ], V(g)$name)
}
best_jacc <- function(sets, memb) {          # best Jaccard of each set with a new module
  mods <- split(names(memb), memb)
  sapply(sets, function(s) { x <- unique(na.omit(memb[s])); if (!length(x)) return(0)
    max(sapply(as.character(x), function(k) length(intersect(s, mods[[k]])) / length(union(s, mods[[k]])))) })
}
contain_present <- function(sets, memb)       # share of a set's genes still in the network that fall in one module
  sapply(sets, function(s) { x <- na.omit(memb[s]); if (length(x) < 2) NA else max(table(x)) / length(x) })

res <- rbindlist(lapply(c(12, 15, 18), function(u) rbindlist(lapply(1:20, function(seed) {
  m <- run_u(u, seed); sh <- intersect(names(m), names(ref))
  cm <- contain_present(refsets3, m); cu <- contain_present(unitsets152, m)
  data.table(U = u, seed = seed, n_genes = length(m), n_modules = length(unique(m)), shared_genes = length(sh),
             ARI = compare(ref[sh], m[sh], "adjusted.rand"), NMI = compare(ref[sh], m[sh], "nmi"),
             mod3_J50 = mean(best_jacc(refsets3, m) >= 0.5), mod3_J80 = mean(best_jacc(refsets3, m) >= 0.8),
             mod3_together80_present = mean(cm >= 0.8, na.rm = TRUE),
             unit152_J50 = mean(best_jacc(unitsets152, m) >= 0.5),
             unit152_together80_present = mean(cu >= 0.8, na.rm = TRUE),
             unit152_genes_kept = mean(sapply(unitsets152, function(s) mean(s %in% names(m)))))
}))))
fwrite(res, file.path(OUT, "U_module_stability_by_seed.csv"))
print(res[, lapply(.SD, median), by = U, .SDcols = !c("seed")])
