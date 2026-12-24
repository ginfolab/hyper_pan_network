# =====================================================================================
# Figure2.R  -  Figure 2 of this study (computation part)
# Five networks: the three of the earlier figure (Hyperedge_net, single_net_CorCut001,
# single_net_CorCut005) re-run with a fixed seed, plus WGCNA and ICA.
# A-C: U = 1 up to each network's largest U (as in the earlier figure); D: U = 5..70.
# Software: R 4.5.3, igraph 2.3.4, WGCNA 1.74, data.table 1.18; fixed seed.
#
# Inputs (one folder, INDIR):
#   final_old001_method_gene_pair_U_clean.RDS, final_old005_method_gene_pair_U_clean.RDS,
#   final_Hyper_edge_U_clean.RDS          - edge lists (Source, Target, Universality)
#   The latest annotation of RegulonDB genes.RDS            - RegulonDB terms (Type == "Operon" used)
#   New_pangenome_Escherichia_coli_TPM5.xlsx - 106 TPM sheets (WGCNA arm)
#   ica_pair_support_base300_s1.csv.gz    - from ica_votes_base300.py (ICA arm, all pairs with support >= 1)
# Output (OUTDIR): fig2_original3.csv, fig2_ica.csv, fig2_wgcna.csv, wgcna_cons_edges_top2pct.rds (used by FigureS2_metrics.R and FigureS3.R)
#
# Panel definitions (as in the earlier scripts "Figure 2- Figure S3 .R" and
# "External index module mapping of Operon's statistical graph.R"):
#   A-C  unweighted graph of pairs with support >= U; modularity = Newman Q of the method's
#        own partition on that graph; clustering = global transitivity.
#   D    operons matched one to one by a module, with F >= 0.5 and at least two shared genes; P = overlap/|module|,
#        R = overlap/|operon| (full operon size). One shared gene is enough for F = 0.5 when the module
#        and the operon are small, so pairs that share a single gene are not counted.
# Partitions:
#   original three: A-C cluster_louvain(unweighted); D cluster_louvain(w = U^2, res = 1),
#                   first level.  set.seed(2026) before every Louvain call.
#   ICA:   A-C cluster_louvain(unweighted); D cluster_louvain(w = s^2, resolution = 512), first level
#          (best of 72 settings, see ica_settings_grid.R).
#   WGCNA: beta 12 unsigned TOM, top 2% pairs per dataset, consensus = U-th largest value,
#          hclust(average) + cutreeDynamic(deepSplit 4, minClusterSize 2) + consensus ME
#          merge (max dissimilarity, cutHeight 0.25); grey genes dropped (best of 60 settings).
# =====================================================================================
suppressMessages({library(igraph); library(data.table); library(parallel)
                  library(WGCNA); library(dynamicTreeCut); library(fastcluster); library(readxl)})
INDIR  <- Sys.getenv("INDIR", ".");  OUTDIR <- Sys.getenv("OUTDIR", ".")
SEED <- 2026; U_D <- 5:70; U_MAX <- 200; NCORE <- as.integer(Sys.getenv("NCORE", "8"))
inp <- function(f) file.path(INDIR, f)

## ---- RegulonDB operons and the panel-D rule -------------------------------------------
ref <- as.data.frame(readRDS(inp("The latest annotation of RegulonDB genes.RDS")))
op <- ref[ref$Type == "Operon", ]; opg <- strsplit(op$Term_clustid, ", ", fixed = TRUE)
op_long <- data.table(op = rep(seq_along(opg), lengths(opg)), gene = unlist(opg)); op_size <- op$Term_size
# one-to-one matching: pairs are taken in the order of decreasing F (ties: more shared genes, then the order of the operon and of the module);
# every module and every operon is used at most once
one_to_one <- function(ov) {
  o <- order(-round(ov$F, 9), -ov$N, ov$op, ov$mod); used_op <- used_mod <- integer(0); keep <- logical(nrow(ov))
  for (i in o) if (!(ov$op[i] %in% used_op) && !(ov$mod[i] %in% used_mod)) { keep[i] <- TRUE; used_op <- c(used_op, ov$op[i]); used_mod <- c(used_mod, ov$mod[i]) }
  ov[keep]
}
operon_map <- function(mem) {
  m_size <- tabulate(mem); hit <- op_long[gene %in% names(mem)]
  if (!nrow(hit)) return(c(pairs = 0, operons = 0))
  hit[, mod := mem[gene]]; ov <- hit[, .N, by = .(op, mod)]
  ov[, P := N / m_size[mod]][, R := N / op_size[op]][, F := 2 * P * R / (P + R)]
  k <- one_to_one(ov[F >= 0.5 - 1e-9 & N >= 2]); c(pairs = nrow(k), operons = uniqueN(k$op))
}
first_level <- function(cl) { m <- cl$memberships; if (is.null(m) || !nrow(m)) membership(cl) else m[1, ] }

## ---- 1. the three networks of the earlier figure -------------------------------------
nets <- c(single_net_CorCut001 = "final_old001_method_gene_pair_U_clean.RDS",
          single_net_CorCut005 = "final_old005_method_gene_pair_U_clean.RDS",
          Hyperedge_net        = "final_Hyper_edge_U_clean.RDS")
rows <- list()
for (nm in names(nets)) {
  e <- as.data.table(readRDS(inp(nets[[nm]])))
  for (u in 1:U_MAX) {
    sub <- e[Universality >= u]; if (!nrow(sub)) break
    g <- graph_from_data_frame(sub[, .(Source, Target)], directed = FALSE)
    set.seed(SEED); cA <- cluster_louvain(g, weights = NA)
    memD <- NULL; om <- c(pairs = NA, operons = NA)
    if (u %in% U_D) {                               # panel D: U = 5..70 only, as in the earlier figure
      set.seed(SEED); cD <- cluster_louvain(g, weights = sub$Universality^2, resolution = 1)
      memD <- setNames(cD$memberships[1, ], cD$names); om <- operon_map(memD)
    }
    rows[[length(rows) + 1]] <- data.table(method = nm, U = u, n_nodes = vcount(g), n_edges = ecount(g),
      avg_degree = mean(degree(g)), modularity = modularity(cA), clustering = transitivity(g, type = "global"),
      density = edge_density(g), n_communities = length(sizes(cA)), n_modules_D = if (is.null(memD)) NA else max(memD),
      operon_pairs_D = om[["pairs"]], operons_D = om[["operons"]])
  }
}
fwrite(rbindlist(rows), file.path(OUTDIR, "fig2_original3.csv"))

## ---- 2. ICA arm: votes from ica_votes_base300.py; D: Louvain resolution 512, w = s^2 --------
ica <- fread(cmd = paste("zcat", shQuote(inp("ica_pair_support_base300_s1.csv.gz"))))
ir <- list()
for (u in 1:U_MAX) {
  sub <- ica[s >= u]; if (!nrow(sub)) break
  g <- graph_from_data_frame(sub[, .(a, b)], directed = FALSE)
  set.seed(SEED); cA <- cluster_louvain(g, weights = NA); mem <- NULL; om <- c(pairs = NA, operons = NA)
  if (u %in% U_D) { set.seed(SEED); cl <- cluster_louvain(g, weights = sub$s^2, resolution = 512)
                    mem <- setNames(as.integer(factor(first_level(cl))), V(g)$name); om <- operon_map(mem) }
  ir[[length(ir) + 1]] <- data.table(method = "ICA", U = u, n_nodes = vcount(g), n_edges = ecount(g),
    avg_degree = mean(degree(g)), modularity = modularity(cA), clustering = transitivity(g, type = "global"),
    density = edge_density(g), n_communities = length(sizes(cA)), n_modules_D = if (is.null(mem)) NA else max(mem),
    operon_pairs_D = om[["pairs"]], operons_D = om[["operons"]])
}
fwrite(rbindlist(ir), file.path(OUTDIR, "fig2_ica.csv"))

## ---- 3. WGCNA arm -----------------------------------------------------------------------
disableWGCNAThreads()
BETA <- 12; TOPFRAC_MAX <- 0.05; TOPFRAC <- 0.02; DEEPSPLIT <- 4; MINSIZE <- 2; MERGE_H <- 0.25
f <- inp("New_pangenome_Escherichia_coli_TPM5.xlsx"); am <- list()
for (sh in excel_sheets(f)) {                      # 00_load_tpm.R gene-ID conversion
  d <- suppressMessages(read_excel(f, sheet = sh))
  gid <- paste0("Ec_", sub("^[^&]*&", "", sub("^[^&]*&", "", d[[1]])))
  m <- as.matrix(as.data.frame(d[, -1])); rownames(m) <- gid; am[[sh]] <- m
}
genes_all_tpm <- sort(unique(unlist(lapply(am, rownames))))
one_ds <- function(k) {                            # per-dataset TOM, top 2% of that dataset's pairs
  x <- t(log2(am[[k]] + 1)); gs <- goodSamplesGenes(x, verbose = 0); x <- x[gs$goodSamples, gs$goodGenes, drop = FALSE]
  g <- colnames(x)
  TOM <- TOMsimilarity(adjacency(x, power = BETA, type = "unsigned"), TOMType = "unsigned", verbose = 0)
  TOM[lower.tri(TOM, diag = TRUE)] <- 0
  npair <- length(g) * (length(g) - 1) / 2
  thr <- quantile(TOM[TOM > 0], probs = 1 - TOPFRAC_MAX, names = FALSE)
  idx <- which(TOM >= thr & TOM > 0, arr.ind = TRUE)
  dt <- data.table(i = match(g[idx[, 1]], genes_all_tpm), j = match(g[idx[, 2]], genes_all_tpm), v = TOM[idx])
  rm(TOM); setorder(dt, -v); dt[, frac := seq_len(.N) / npair]
  dt[, `:=`(a = pmin(i, j), b = pmax(i, j), ds = k)][frac <= TOPFRAC, .(a, b, v, ds)]
}
edges <- rbindlist(mclapply(seq_along(am), one_ds, mc.cores = NCORE, mc.preschedule = FALSE))
setorder(edges, a, b, -v); edges[, rk := seq_len(.N), by = .(a, b)]   # rk == U  ->  U-th largest
cons <- edges[, .(a, b, v, rk)]; rm(edges); invisible(gc()); saveRDS(cons, file.path(OUTDIR, "wgcna_cons_edges_top2pct.rds"))   # rk runs to 70: no pair is in more than 70 datasets' top 2%
cons_ME_diss <- function(lab_vec) {
  mods <- sort(setdiff(unique(lab_vec), 0)); nm <- length(mods); if (nm < 2) return(NULL)
  Dlist <- list()
  for (k in seq_along(am)) {
    d <- am[[k]]; gsel <- intersect(names(lab_vec), rownames(d)); if (length(gsel) < 10) next
    x <- t(log2(d[gsel, , drop = FALSE] + 1)); x <- x[, apply(x, 2, function(z) sd(z, na.rm = TRUE) > 0), drop = FALSE]
    if (ncol(x) < 10) next
    lv <- lab_vec[colnames(x)]; ME <- matrix(NA_real_, nrow(x), nm)
    for (mi in seq_along(mods)) {
      gg <- colnames(x)[lv == mods[mi]]; if (!length(gg)) next
      ME[, mi] <- if (length(gg) == 1) scale(x[, gg]) else svd(scale(x[, gg, drop = FALSE]), nu = 1, nv = 0)$u[, 1]
    }
    Dlist[[length(Dlist) + 1]] <- 1 - abs(suppressWarnings(cor(ME, use = "pairwise.complete.obs")))
  }
  D <- apply(simplify2array(Dlist), c(1, 2), function(z) suppressWarnings(max(z, na.rm = TRUE)))
  D[!is.finite(D)] <- 1; diag(D) <- 0; D
}
one_U <- function(u) {
  ee <- cons[rk == u, .(a, b, v)]; if (!nrow(ee)) return(NULL)
  g_ids <- sort(unique(c(ee$a, ee$b))); n <- length(g_ids)
  M <- matrix(0, n, n, dimnames = list(genes_all_tpm[g_ids], genes_all_tpm[g_ids]))
  ia <- match(ee$a, g_ids); ib <- match(ee$b, g_ids); M[cbind(ia, ib)] <- ee$v; M[cbind(ib, ia)] <- ee$v; diag(M) <- 1
  diss <- 1 - M; rm(M)
  tree <- fastcluster::hclust(as.dist(diss), method = "average")
  lab <- cutreeDynamic(dendro = tree, distM = diss, deepSplit = DEEPSPLIT, pamRespectsDendro = FALSE,
                       minClusterSize = MINSIZE, verbose = 0); names(lab) <- rownames(diss); rm(diss)
  n_mod_before <- length(setdiff(unique(lab), 0))
  D <- cons_ME_diss(lab)
  if (!is.null(D)) { mods <- sort(setdiff(unique(lab), 0)); grp <- cutree(fastcluster::hclust(as.dist(D), method = "average"), h = MERGE_H)
                     new <- lab; for (mi in seq_along(mods)) new[lab == mods[mi]] <- grp[mi]; lab <- new }
  n_grey <- sum(lab == 0); mem <- lab[lab != 0]; mem <- setNames(as.integer(factor(mem)), names(mem))
  g <- graph_from_data_frame(data.frame(genes_all_tpm[ee$a], genes_all_tpm[ee$b]), directed = FALSE)
  g2 <- induced_subgraph(g, names(mem)); om <- if (u %in% U_D) operon_map(mem) else c(pairs = NA, operons = NA)
  data.table(method = "WGCNA", U = u, n_nodes = vcount(g), n_edges = ecount(g), avg_degree = mean(degree(g)),
             modularity = modularity(g2, mem[V(g2)$name]), clustering = transitivity(g, type = "global"),
             density = edge_density(g), n_communities = max(mem), n_grey = n_grey, n_modules_premerge = n_mod_before,
             n_modules_D = max(mem), operon_pairs_D = om[["pairs"]], operons_D = om[["operons"]])
}
res <- rbindlist(mclapply(sort(unique(cons$rk)), function(u) tryCatch(one_U(u), error = function(e) NULL),
                          mc.cores = NCORE, mc.preschedule = FALSE), fill = TRUE)
setorder(res, U); fwrite(res, file.path(OUTDIR, "fig2_wgcna.csv"))
