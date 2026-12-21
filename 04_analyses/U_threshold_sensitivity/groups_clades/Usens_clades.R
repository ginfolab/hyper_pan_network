# Figure 6 clades rebuilt from a given unit table .
# Q_c per unit per dataset from the cached top-5% |PCC| networks (FDR < 0.05; FigureS9B_scheme2/edge_cache, columns a, b, w = |r|):
#   Q_c = E_c/m - (K_c/2m)^2, units with >= 3 genes present in the dataset's network (else NA), as FigureS9B_edge_counts.R.
# Clustering as Figure6.R: units >= 5 genes; Q_c / size^k (k refit: lm(log Q_c ~ log size), Q_c > 0); < 0 -> NA;
# log10(+1e-6); NA -> -6; global min-max; Euclidean + Ward.D2; k = 3; Clade 1 = highest mean.
# Usage: Rscript Usens_clades.R <units csv (unit,n,genes ';')> <edge_cache folder> <out prefix> [unit list file to restrict columns]
suppressMessages(library(data.table))
a <- commandArgs(TRUE); U <- fread(a[1]); EC <- a[2]; PFX <- a[3]
U <- U[n >= 5]
if (length(a) >= 4) { keep <- readLines(a[4]); U <- U[unit %in% keep] }
ul <- U[, .(gene = as.integer(sub("^Ec_", "", unlist(strsplit(genes, ";"))))), by = unit]
files <- sort(list.files(EC, pattern = "\\.rds$", full.names = TRUE))
qc <- rbindlist(lapply(files, function(f) {
  e <- readRDS(f); m <- sum(e$w); ds <- e$dataset[1]
  st <- rbind(e[, .(g = a, w)], e[, .(g = b, w)])[, .(s = sum(w)), by = g]
  nodes <- st$g
  x <- ul[gene %in% nodes]; nn <- x[, .N, by = unit]
  ea <- merge(e[, .(a, b, w)], x[, .(a = gene, ua = unit)], by = "a", allow.cartesian = TRUE)
  ea <- merge(ea, x[, .(b = gene, ub = unit)], by = "b", allow.cartesian = TRUE)[ua == ub, .(Ec = sum(w)), by = .(unit = ua)]
  kc <- merge(x, st[, .(gene = g, s)], by = "gene")[, .(Kc = sum(s)), by = unit]
  r <- merge(merge(U[, .(unit)], nn, by = "unit", all.x = TRUE), ea, by = "unit", all.x = TRUE)
  r <- merge(r, kc, by = "unit", all.x = TRUE); r[is.na(N), N := 0L]; r[is.na(Ec), Ec := 0]; r[is.na(Kc), Kc := 0]
  r[, Q_c := ifelse(N >= 3, Ec/m - (Kc/(2*m))^2, NA_real_)]; r[, Dataset := ds]; r[, .(Dataset, unit, N, Q_c)] }))
qc <- merge(qc, U[, .(unit, n)], by = "unit")
fwrite(qc, paste0(PFX, "_Qc_long.csv"))
fit <- lm(log(Q_c) ~ log(n), data = qc[!is.na(Q_c) & Q_c > 0]); k <- unname(coef(fit)[2])
qc[, qn := Q_c / n^k]
W <- dcast(qc, Dataset ~ unit, value.var = "qn"); M <- as.matrix(W[, -1]); rownames(M) <- W$Dataset
M[M < 0] <- NA; L <- log10(M + 1e-6); L[is.na(L)] <- -6; S <- (L - min(L)) / (max(L) - min(L))
vr <- apply(S, 1, sd) > 0; vc <- apply(S, 2, sd) > 0; S <- S[vr, vc]
hr <- hclust(dist(S), method = "ward.D2"); cl <- cutree(hr, 3)
rk <- rank(-tapply(rowMeans(S), cl, mean)); clade <- paste0("Clade ", rk[as.character(cl)])
hc <- hclust(dist(t(S)), method = "ward.D2"); cc <- cutree(hc, 3); crk <- rank(-tapply(colMeans(S), cc, mean))
out <- data.table(Dataset = rownames(S), Clade = clade)
fwrite(out, paste0(PFX, "_Dataset_Clade.csv"))
fwrite(data.table(Unit = colnames(S), Region = paste0("Region ", crk[as.character(cc)])), paste0(PFX, "_Unit_Region.csv"))
cat(sprintf("%s: units %d (columns used %d), datasets %d, k = %.3f, clade sizes %s\n", PFX, nrow(U), ncol(S), nrow(S), k,
            paste(table(out$Clade), collapse = "/")))
