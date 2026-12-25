# does the Clade 2 excess of CG and Acc edges survive removal of a shared growth axis?
# For each dataset, every gene's TPM profile is regressed on a growth proxy (mean z-scored log2 TPM of the
# ribosomal-protein genes rpl/rpm/rps present in that dataset); Pearson correlation of the residuals is the
# partial correlation. p from t with n - 3 df, BH FDR, then FDR < 0.05 and the top 5% by |r|, as for the
# original networks. Edge strengths per unit are then computed as in Figure S9B.
# PROXY=PC1 uses the first principal component of the log2(TPM + 1) values of all genes in place of the
# ribosomal-protein genes; the output then ends in _PC1.csv (compared in growth_proxy_models.R).
source(Sys.getenv("S9B_COMMON", "S9B_common.R"))
library(parallel); library(readxl)
NCORES <- as.integer(Sys.getenv("NCORES", "2"))
PROXY <- Sys.getenv("PROXY", "ribosomal"); stopifnot(PROXY %in% c("ribosomal", "PC1")); SUFFIX <- if (PROXY == "PC1") "_PC1" else ""
xl <- paste0(B, "PCC/New_pangenome_Escherichia_coli_TPM5.xlsx")
sheets <- excel_sheets(xl)
gn <- fread(paste0(B, "Ec_gene_Name_ descr.txt"))
ribo_ids <- unique(gid(gn[grepl("^rp[lms][A-Z]$", Gene_name), clustid]))
cat("ribosomal-protein clusters:", length(ribo_ids), "\n")
pdir <- paste0(OUT, "growth_partial", SUFFIX, "/"); dir.create(pdir, showWarnings = FALSE)

one <- function(sh) {
  dst <- paste0(pdir, sh, ".csv")
  if (file.exists(dst)) return(fread(dst))
  m <- read_excel(xl, sheet = sh, .name_repair = "minimal"); ids <- as.integer(sub(".*&", "", m[[1]]))
  x <- as.matrix(m[, -1]); rownames(x) <- ids; x <- x[!duplicated(ids), , drop = FALSE]
  n <- ncol(x)
  rb <- intersect(rownames(x), as.character(ribo_ids))
  lx <- log2(x[rb, , drop = FALSE] + 1); z <- t(scale(t(lx))); z <- z[is.finite(rowSums(z)), , drop = FALSE]
  g <- colMeans(z)
  if (PROXY == "PC1") g <- prcomp(t(log2(x + 1)), center = TRUE, scale. = FALSE)$x[, 1]
  res <- t(apply(x, 1, function(v) resid(lm(v ~ g))))       # same raw-TPM scale as the original correlations
  keep <- apply(res, 1, sd) > 0; res <- res[keep, ]
  r <- cor(t(res)); ut <- which(upper.tri(r), arr.ind = TRUE)
  rv <- r[ut]; tt <- rv * sqrt((n - 3) / pmax(1e-12, 1 - rv^2)); p <- 2 * pt(-abs(tt), df = n - 3)
  fdr <- p.adjust(p, "BH")
  g1 <- as.integer(rownames(r)[ut[, 1]]); g2 <- as.integer(rownames(r)[ut[, 2]])
  e <- data.table(a = pmin(g1, g2), b = pmax(g1, g2), r = rv, fdr = fdr)[fdr < FDR_THRESHOLD]
  e <- e[order(-abs(r))][seq_len(floor(.N * TOP_PROP))][, w := abs(r)]
  # variance of each gene explained by the proxy, for the report
  r2g <- median(apply(x[keep, ], 1, function(v) summary(lm(v ~ g))$r.squared))
  gu <- rep(NA_integer_, max(c(e$a, e$b, unlist(unit_gene_list)))); for (i in seq_along(unit_gene_list)) gu[unit_gene_list[[i]]] <- i
  out <- unit_strengths(e[, .(a, b, w)], gu)[, `:=`(Dataset = sh, n_samples = n, n_ribo = nrow(z), median_R2_proxy = r2g, n_edges = nrow(e))]
  fwrite(out, dst); out
}
res <- rbindlist(mclapply(sheets, one, mc.cores = NCORES, mc.preschedule = FALSE))
fwrite(res, paste0(OUT, "S9B_growth_partial_unit_strengths", SUFFIX, ".csv"))
print(rbind(clade_shift(res)[, region := "all"], clade_shift(res, "Region_2")[, region := "Region_2"]))
