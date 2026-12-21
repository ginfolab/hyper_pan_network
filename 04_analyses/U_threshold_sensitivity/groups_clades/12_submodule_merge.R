# =====================================================================================
# 12_submodule_merge.R  -  step 3 of the Figure 5 / Figure 6 pipeline
# Merge the seed units of each module > 20 genes into submodules: hypergraph modularity on
# hyperedges (>= 3 genes) + gene pairs at u = 15, weight U^2, gamma = 2, 5 restarts (seeds 1..5).
# Inputs : <OUT>/work/sub_units/units_<M>_p10.csv, H_<M>_p10.csv (step 2)
# Output : <OUT>/work/sub_units/memb_<M>_p10_g2_U2.csv  (seed unit -> merged group)
# Run    : Rscript 12_submodule_merge.R     (data.table, Matrix, igraph; < 1 min)
# =====================================================================================
OUT <- Sys.getenv("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "lib_grouping.R"))
W <- file.path(OUT, "work", "sub_units"); P <- 10; GAMMA <- 2
mods <- sub("^units_(.*)_p10\\.csv$", "\\1", list.files(W, pattern = "^units_.*_p10\\.csv$"))
for (Mod in mods) {
  un <- fread(file.path(W, sprintf("units_%s_p%d.csv", Mod, P))); nu <- max(un$unit)
  H <- fread(file.path(W, sprintf("H_%s_p%d.csv", Mod, P)))
  if (nrow(H) == 0 || all(H[, .N, by = ei]$N < 2)) memb <- seq_len(nu) else {
    M <<- nu; Adj <<- cooc_adj(H); S <- build_S(H, function(U) U^2, GAMMA); memb <- optimiseG(S, restarts = 5)$memb }
  fwrite(data.table(unit = seq_len(nu), g = memb), file.path(W, sprintf("memb_%s_p%d_g%d_U2.csv", Mod, P, GAMMA)))
  cat(Mod, "seed units", nu, "-> groups", length(unique(memb)), "\n")
}
