# =====================================================================================
# FigureS3.R - Figure S3: precision and recall of the mapped (module, operon)
# pairs (one-to-one, F >= 0.5, at least two shared genes) for the five networks of Figure 2, U = 5..70.
# Same partitions and scoring as panel D of Figure2.R:
#   original three: cluster_louvain(w = U^2, resolution 1), first level, seed 2026
#   ICA:   cluster_louvain(w = s^2, resolution 512), first level, seed 2026
#   WGCNA: consensus top-2% TOM (U-th largest), hclust average + cutreeDynamic(deepSplit 4,
#          minClusterSize 2) + consensus ME merge (cutHeight 0.25); grey dropped
#   P = overlap/|module|, R = overlap/|operon| (full operon size), F = 2PR/(P+R); keep F >= 0.5 and overlap >= 2,
#   then match modules and operons one to one
# Inputs: the edge lists, RegulonDB RDS and TPM workbook (project/), plus
#   ica_pair_support_base300_s5.csv.gz and wgcna_cons_edges_top2pct.rds (made by Figure2.R).
# Output: FigureS3_pairs.csv.gz (one row per mapped pair) and FigureS3_new_data.csv
#   (mean and t-based 95% CI of P and R per network and U, as ggplot's mean_cl_normal).
# =====================================================================================
suppressMessages({library(igraph); library(data.table); library(parallel)
                  library(WGCNA); library(fastcluster); library(dynamicTreeCut); library(readxl)})
DIRS <- strsplit(Sys.getenv("INDIRS", "."), ":")[[1]]; OUTDIR <- Sys.getenv("OUTDIR", ".")
inp <- function(f) { p <- file.path(DIRS, f); p <- p[file.exists(p)]; if (!length(p)) stop("missing ", f); p[1] }
SEED <- 2026; U_GRID <- 5:70; NCORE <- as.integer(Sys.getenv("NCORE", "8"))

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
operon_pairs <- function(mem) {           # mapped (module, operon) pairs with their P and R
  m_size <- tabulate(mem); hit <- op_long[gene %in% names(mem)]
  if (!nrow(hit)) return(data.table())
  hit[, mod := mem[gene]]; ov <- hit[, .N, by = .(op, mod)]
  ov[, P := N / m_size[mod]][, R := N / op_size[op]][, F := 2 * P * R / (P + R)]
  one_to_one(ov[F >= 0.5 - 1e-9 & N >= 2])[, .(op, mod, overlap = N, module_size = m_size[mod], operon_size = op_size[op], P, R, F)]
}
first_level <- function(cl) { m <- cl$memberships; if (is.null(m) || !nrow(m)) membership(cl) else m[1, ] }
out <- list()

## 1. the three original networks
nets <- c(single_net_CorCut001 = "final_old001_method_gene_pair_U_clean.RDS",
          single_net_CorCut005 = "final_old005_method_gene_pair_U_clean.RDS",
          Hyperedge_net        = "final_Hyper_edge_U_clean.RDS")
for (nm in names(nets)) {
  e <- as.data.table(readRDS(inp(nets[[nm]])))[Universality >= min(U_GRID)]
  for (u in U_GRID) {
    sub <- e[Universality >= u]; if (!nrow(sub)) break
    g <- graph_from_data_frame(sub[, .(Source, Target)], directed = FALSE)
    set.seed(SEED); cD <- cluster_louvain(g, weights = sub$Universality^2, resolution = 1)
    pp <- operon_pairs(setNames(cD$memberships[1, ], cD$names))
    if (nrow(pp)) out[[length(out) + 1]] <- pp[, `:=`(method = nm, U = u)]
  }
  rm(e); invisible(gc())
}
cat("original three done\n")

## 2. ICA
ica <- fread(cmd = paste("zcat", shQuote(inp("ica_pair_support_base300_s5.csv.gz"))))
for (u in U_GRID) {
  sub <- ica[s >= u]; if (!nrow(sub)) break
  g <- graph_from_data_frame(sub[, .(a, b)], directed = FALSE)
  set.seed(SEED); cl <- cluster_louvain(g, weights = sub$s^2, resolution = 512)
  pp <- operon_pairs(setNames(as.integer(factor(first_level(cl))), V(g)$name))
  if (nrow(pp)) out[[length(out) + 1]] <- pp[, `:=`(method = "ICA", U = u)]
}
rm(ica); cat("ICA done\n")

## 3. WGCNA (consensus edges cached by Figure2.R)
disableWGCNAThreads(); DEEPSPLIT <- 4; MINSIZE <- 2; MERGE_H <- 0.25
f <- inp("New_pangenome_Escherichia_coli_TPM5.xlsx"); am <- list()
for (sh in excel_sheets(f)) {
  d <- suppressMessages(read_excel(f, sheet = sh))
  gid <- paste0("Ec_", sub("^[^&]*&", "", sub("^[^&]*&", "", d[[1]])))
  m <- as.matrix(as.data.frame(d[, -1])); rownames(m) <- gid; am[[sh]] <- m
}
genes_all_tpm <- sort(unique(unlist(lapply(am, rownames))))
cons <- readRDS(inp("wgcna_cons_edges_top2pct.rds"))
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
  D <- cons_ME_diss(lab)
  if (!is.null(D)) { mods <- sort(setdiff(unique(lab), 0)); grp <- cutree(fastcluster::hclust(as.dist(D), method = "average"), h = MERGE_H)
                     new <- lab; for (mi in seq_along(mods)) new[lab == mods[mi]] <- grp[mi]; lab <- new }
  mem <- lab[lab != 0]; if (!length(mem)) return(NULL)
  pp <- operon_pairs(setNames(as.integer(factor(mem)), names(mem)))
  if (nrow(pp)) pp[, `:=`(method = "WGCNA", U = u)] else NULL
}
out <- c(out, mclapply(U_GRID, function(u) tryCatch(one_U(u), error = function(e) NULL),
                       mc.cores = NCORE, mc.preschedule = FALSE))
pairs <- rbindlist(out, fill = TRUE); setcolorder(pairs, c("method", "U"))
fwrite(pairs, file.path(OUTDIR, "FigureS3_pairs.csv.gz"))

## 4. summary: mean and t-based 95% CI (ggplot2 mean_cl_normal) per network and U
ci <- function(x) { n <- length(x); m <- mean(x); h <- if (n > 1) qt(0.975, n - 1) * sd(x) / sqrt(n) else NA_real_; c(m, m - h, m + h) }
summ <- pairs[, { p <- ci(P); r <- ci(R)
  .(n_pairs = .N, P_mean = p[1], P_lo = p[2], P_hi = p[3], R_mean = r[1], R_lo = r[2], R_hi = r[3]) }, by = .(method, U)]
setorder(summ, method, U); fwrite(summ, file.path(OUTDIR, "FigureS3_new_data.csv"))
