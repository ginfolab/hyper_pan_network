# =====================================================================================
# 15_group_run.R  -  step 6 of the Figure 5 / Figure 6 pipeline
# Group layer: hypergraph modularity on the c = 8, u = 9 hyperedges, weight U^2, gamma = 4,
# 5 restarts (seeds 1..5). M = all 666 units (units > 8 genes stay singletons).
# Inputs : <OUT>/units_hyper.csv (step 4), <OUT>/work/group_in/hyper_c8_u9.csv (step 5)
# Output : <OUT>/work/group_memb_hyper_c8_u9_g4.csv  (mi, g, Q)
# Run    : Rscript 15_group_run.R      (data.table, Matrix, igraph; a few minutes)
# =====================================================================================
OUT <- Sys.getenv("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(HERE, "lib_grouping.R"))
CUT <- 8; U <- 9; GAMMA <- 4
UT <- fread(file.path(OUT, "units_hyper.csv"))
H <- fread(file.path(OUT, "work", "group_in", sprintf("hyper_c%d_u%d.csv", CUT, U)))
t0 <- Sys.time()
M <<- nrow(UT); Adj <<- cooc_adj(H)
S <- build_S(H, function(U) U^2, GAMMA); r <- optimiseG(S, restarts = 5)
fwrite(data.table(mi = seq_along(r$memb), g = r$memb, Q = r$q), file.path(OUT, "work", sprintf("group_memb_hyper_c%d_u%d_g%d.csv", CUT, U, GAMMA)))
cat("units", M, "| groups (incl. singletons)", length(unique(r$memb)), "| Q", round(r$q, 6), "|", format(Sys.time() - t0), "\n")
