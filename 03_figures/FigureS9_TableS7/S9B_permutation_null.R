# Uses the Figure 6 clades and regions.
# label-permutation null for the Figure S9B Clade 2 - Clade 1 shifts.
# Step 1 caches each dataset's top-5% network (same filter and ordering as the S9 prerequisite script).
# Step 2 shuffles genes across the 666 units (unit sizes, groups and regions kept) and recomputes the per-unit
# strengths and the Clade 2 - Clade 1 shift; the observed labels are run first as a check.
source(Sys.getenv("S9B_COMMON", "S9B_common.R"))
library(parallel)
NPERM <- as.integer(Sys.getenv("NPERM", "100")); NCORES <- as.integer(Sys.getenv("NCORES", "2"))
cache_dir <- paste0(OUT, "edge_cache/"); dir.create(cache_dir, showWarnings = FALSE)

files <- list.files(paste0(B, "PCC/correlation"), pattern = "\\.RDS$", full.names = TRUE)
invisible(mclapply(files, function(f) {
  dst <- paste0(cache_dir, sub("_all_gene_pairs.RDS", ".rds", basename(f)))
  if (file.exists(dst)) return(NULL)
  net <- readRDS(f); sig <- net %>% filter(FDR < FDR_THRESHOLD); rm(net)
  if (nrow(sig) < 10) return(NULL)
  top <- sig %>% arrange(desc(abs(Correlation))) %>% slice_head(prop = TOP_PROP)
  ab <- tstrsplit(top$Genepair, ",", fixed = TRUE)
  saveRDS(data.table(a = as.integer(ab[[1]]), b = as.integer(ab[[2]]), w = abs(top$Correlation), dataset = top$dataset[1]), dst)
  NULL
}, mc.cores = NCORES, mc.preschedule = FALSE))
cat("cached networks:", length(list.files(cache_dir)), "\n")

edges <- lapply(list.files(cache_dir, full.names = TRUE), readRDS)
names(edges) <- sapply(edges, function(e) e$dataset[1])
maxg <- max(sapply(edges, function(e) max(c(e$a, e$b))), max(unlist(unit_gene_list)))

run_labels <- function(gl) {     # gl: list of gene ids per unit index
  gu <- rep(NA_integer_, maxg); for (i in seq_along(gl)) gu[gl[[i]]] <- i
  res <- rbindlist(lapply(names(edges), function(ds) unit_strengths(edges[[ds]], gu)[, Dataset := ds]))
  list(res = res, all = clade_shift(res)[, region := "all"], r2 = clade_shift(res, "Region_2")[, region := "Region_2"])
}
obs <- run_labels(unit_gene_list)
fwrite(obs$res, paste0(OUT, "S9_newclades_2026-12-19/S9B_observed_unit_strengths_from_cache.csv"))
print(rbind(obs$all, obs$r2))

pool <- unlist(unit_gene_list); sizes <- lengths(unit_gene_list)
set.seed(2026)
perm_seeds <- sample.int(1e8, NPERM)
nulls <- mclapply(seq_len(NPERM), function(i) {
  set.seed(perm_seeds[i]); sh <- sample(pool)
  gl <- split(sh, rep(seq_along(sizes), sizes))
  r <- run_labels(gl); rbind(r$all, r$r2)[, perm := i]
}, mc.cores = NCORES, mc.preschedule = FALSE)
nulls <- rbindlist(nulls)
fwrite(nulls, paste0(OUT, Sys.getenv("NULL_OUT", "S9B_permutation_null.csv")))
obs_t <- rbind(obs$all, obs$r2)
# Two-sided permutation p on the location of the observed value in the null:
# p = min(1, 2 * min(P(null <= obs), P(null >= obs))), each tail (1 + count) / (N + 1).
# (The first version compared |null| with |obs|, which cannot detect an observed shift smaller than the null.)
p2 <- function(z, o) min(1, 2 * min((1 + sum(z <= o)) / (length(z) + 1), (1 + sum(z >= o)) / (length(z) + 1)))
summ <- merge(obs_t, nulls[, .(null_median_mean = mean(median_diff), null_median_lo = quantile(median_diff, .025), null_median_hi = quantile(median_diff, .975),
                               null_r_mean = mean(r_rb), null_r_lo = quantile(r_rb, .025), null_r_hi = quantile(r_rb, .975)), by = .(edge, region)], by = c("edge","region"))
summ <- merge(summ, merge(nulls, obs_t[, .(edge, region, obs_md = median_diff, obs_r = r_rb)], by = c("edge","region"))[,
  .(p_perm_median = p2(median_diff, obs_md[1]), p_perm_r = p2(r_rb, obs_r[1])), by = .(edge, region)], by = c("edge","region"))
fwrite(summ, paste0(OUT, Sys.getenv("SUMM_OUT", "S9B_permutation_summary.csv"))); print(summ)
