# Operon-aware benchmark of the units.
# Writes operon_aware_benchmark_long.csv (units, adjacency blocks) and operon_aware_benchmark_random_reps.csv (200 random sets),
# distant_loci_benchmark.csv, operon_aware_benchmark_per_term.csv, operon_aware_benchmark_mcnemar.csv,
# operon_aware_benchmark_strand.csv, operon_aware_benchmark_strand_counts.csv, operon_aware_benchmark_strand_per_term.csv and
# operon_aware_benchmark_units_vs_any_block.csv (strand-aware gene-order baselines; needs
# strand_blocks.R and K12_gene_info_precise-db.csv), cross_locus_matches.csv and cross_locus_matches_per_term.csv.
# Run from a folder that holds the inputs below, or set BASE / UNITS / GENE_INFO / STRAND_LIB.
suppressMessages(library(data.table))
EPS <- 1e-9   # [fixed 2026-12-16] F = 0.8 exactly can evaluate to 0.7999... in floating point (e.g. operon glgBXCAP); thresholds use a tolerance
MIN_SHARED <- as.integer(Sys.getenv("MIN_SHARED", "2"))   # a term and a unit (or block) match only if they share at least this many genes
B <- Sys.getenv("BASE", "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/")
UNITS <- Sys.getenv("UNITS", paste0(B, "FigureS9B_scheme2/inputs/units_666_genes.csv"))   # units (same table as grp2_units_hyper.csv in the Groups folder)
A <- as.data.table(readRDS(paste0(B, "Module_Gene_Region_Annotation.RDS")))
k12set <- unique(A[!is.na(B_name) & B_name != "", Ec_clustid])            # precision counts K-12 genes only, as in Figure 4
U <- fread(UNITS); ul <- U[, .(gene = unlist(strsplit(genes, ";"))), by = unit]
R <- as.data.table(readRDS(paste0(B, "RegulonDB/The latest annotation of RegulonDB genes.RDS")))[, .(Function_term, Term_clustid, Term_size, Type)]
R[, Type := fcase(Type == "RC_only", "RC_strict", Type == "RC_muti", "RC_extended", default = Type)]
tl <- R[, .(gene = trimws(unlist(strsplit(Term_clustid, ",")))), by = .(Function_term, Type, Term_size)]

# Genome-adjacency baseline: maximal runs of consecutive core K-12 genes along the genome (no expression data)
go <- fread(paste0(B, "K12_genome_order.txt"))$Ec_clustid
pos <- data.table(gene = go, idx = seq_along(go))[!duplicated(gene)]
cp <- pos[gene %in% unique(A$Ec_clustid)][order(idx)][, block := cumsum(c(1, diff(idx) != 1))]
adj <- cp[, .(id = paste0("Adj_", block), gene)]   # 694 blocks, median 2 genes

# Gene-level P/R/F as in Figure 4; only pairs with at least MIN_SHARED shared genes are kept
map_terms <- function(ent) {
  ent <- unique(ent); sz <- ent[, .(Size_only_K12 = sum(gene %in% k12set)), by = id]
  ov <- merge(ent, unique(tl[, .(Function_term, Type, Term_size, gene)]), by = "gene", allow.cartesian = TRUE)[, .(ov = .N), by = .(id, Function_term, Type, Term_size)]
  ov <- merge(ov, sz, by = "id"); ov[, `:=`(P = ov / Size_only_K12, R = ov / Term_size)][, F := ifelse(P + R > 0, 2*P*R/(P+R), 0)]; ov[ov >= MIN_SHARED]
}
# Transcription units: RegulonDB operons; a gene in no operon is its own unit
g2op <- unique(tl[Type == "Operon", .(gene, op = Function_term)])
opmap <- function(dt) { x <- merge(dt, g2op, by = "gene", all.x = TRUE, allow.cartesian = TRUE); x[is.na(op), op := paste0("solo_", gene)]; unique(x[, !"gene"]) }
term_ops <- opmap(tl[Type != "Operon", .(Function_term, Type, gene)])
multi <- term_ops[, .(n_op = uniqueN(op)), by = .(Function_term, Type)][n_op >= 2]   # 757 RC_extended, 328 Regulon
mR <- multi[Type == "RC_extended", Function_term]; mG <- multi[Type == "Regulon", Function_term]

score <- function(ent) {
  e <- unique(ent); g <- map_terms(e)[, .(bestF = max(F)), by = .(Function_term, Type)]
  # TU-collapsed: entity and term become sets of transcription units
  eo <- opmap(e[gene %in% k12set, .(id, gene)]); esz <- eo[, .(n_eop = .N), by = id]
  ov <- merge(eo, term_ops[Function_term %in% multi$Function_term], by = "op", allow.cartesian = TRUE)[, .(ov = .N), by = .(id, Function_term, Type)]
  ov <- merge(merge(ov, esz, by = "id"), multi, by = c("Function_term","Type"))
  ov[, `:=`(P = ov / n_eop, R = ov / n_op)][, F := 2*P*R/(P+R)]
  o <- ov[, .(bestF = max(F)), by = .(Function_term, Type)]
  cnt <- function(b, typ, sub, thr) b[Type == typ & (is.null(sub) | Function_term %in% sub) & bestF >= thr - EPS, .N]
  rbindlist(lapply(c(0.8, 0.5), function(thr) data.table(threshold = thr,
    target = c("Operon\n(gene level)", "RC_extended\n(multi-TU, gene level)", "Regulon\n(multi-TU, gene level)", "RC_extended\n(operon-collapsed)", "Regulon\n(operon-collapsed)"),
    n_terms = c(tl[Type == "Operon", uniqueN(Function_term)], length(mR), length(mG), length(mR), length(mG)),
    count = c(cnt(g, "Operon", NULL, thr), cnt(g, "RC_extended", mR, thr), cnt(g, "Regulon", mG, thr), cnt(o, "RC_extended", mR, thr), cnt(o, "Regulon", mG, thr)))))
}
set.seed(2026)
res <- rbind(score(ul[, .(id = unit, gene)])[, set := "Units (this study)"], score(adj)[, set := "Genome adjacency blocks"])
rnd <- rbindlist(lapply(1:200, function(i) { x <- copy(ul); x[, gene := sample(gene)]; score(x[, .(id = unit, gene)])[, rep := i] }))
rnd[, set := "Random size-matched units"]
fwrite(res, "operon_aware_benchmark_long.csv"); fwrite(rnd, "operon_aware_benchmark_random_reps.csv")

# Terms whose genes lie at >= 2 genome loci (gap > 10 K-12 genes)
tp <- merge(tl[Type != "Operon", .(Function_term, Type, gene)], pos, by = "gene")
loci <- tp[order(Function_term, idx)][, .(n_loci = sum(c(1, diff(idx) > 10))), by = .(Function_term, Type)]
dist <- loci[n_loci >= 2]
best <- function(ent) map_terms(unique(ent))[, .(bestF = max(F)), by = .(Function_term, Type)]
bu <- best(ul[, .(id = unit, gene)]); ba <- best(adj)
cnt2 <- function(b, typ, thr) b[Type == typ & Function_term %in% dist$Function_term & bestF >= thr - EPS, .N]
rr <- sapply(1:200, function(i) { x <- copy(ul); x[, gene := sample(gene)]; b <- best(x[, .(id = unit, gene)])
  c(cnt2(b, "RC_extended", .8), cnt2(b, "Regulon", .8), cnt2(b, "RC_extended", .5), cnt2(b, "Regulon", .5)) })
fwrite(data.table(target = c("RC_extended, >=2 loci","Regulon, >=2 loci"),
  n_terms = c(dist[Type == "RC_extended", .N], dist[Type == "Regulon", .N]),
  units_F08 = c(cnt2(bu, "RC_extended", .8), cnt2(bu, "Regulon", .8)), adj_F08 = c(cnt2(ba, "RC_extended", .8), cnt2(ba, "Regulon", .8)),
  random_F08_mean = rowMeans(rr[1:2, ]), units_F05 = c(cnt2(bu, "RC_extended", .5), cnt2(bu, "Regulon", .5)),
  adj_F05 = c(cnt2(ba, "RC_extended", .5), cnt2(ba, "Regulon", .5)), random_F05_mean = rowMeans(rr[3:4, ]), random_F05_max = apply(rr[3:4, ], 1, max)),
  "distant_loci_benchmark.csv")

# [added 2026-12-16] Per-term best F (units, adjacency) and exact McNemar tests, units vs adjacency
pt <- merge(bu[, .(Function_term, Type, F_unit = bestF)], ba[, .(Function_term, Type, F_adj = bestF)], by = c("Function_term","Type"), all = TRUE)
allt <- unique(tl[, .(Function_term, Type)]); pt <- merge(allt, pt, by = c("Function_term","Type"), all.x = TRUE)
setnafill(pt, fill = 0, cols = c("F_unit","F_adj")); pt[, multi_operon := Function_term %in% multi$Function_term]
fwrite(pt, "operon_aware_benchmark_per_term.csv")
mc <- function(d, thr) { u <- d$F_unit >= thr - EPS; a <- d$F_adj >= thr - EPS; b10 <- sum(u & !a); b01 <- sum(!u & a)
  data.table(threshold = thr, n_terms = nrow(d), units = sum(u), adjacency = sum(a), units_only = b10, adjacency_only = b01,
             p_mcnemar_exact = if (b10 + b01 > 0) binom.test(b10, b10 + b01, 0.5)$p.value else 1) }
tests <- rbindlist(lapply(c(0.8, 0.5), function(thr) rbind(
  cbind(target = "Operon", mc(pt[Type == "Operon"], thr)),
  cbind(target = "RC_extended, >=2 operons", mc(pt[Type == "RC_extended" & multi_operon], thr)),
  cbind(target = "Regulon, >=2 operons", mc(pt[Type == "Regulon" & multi_operon], thr)))))
fwrite(tests, "operon_aware_benchmark_mcnemar.csv"); print(tests)

# [added 2026-12-16] Strand-aware genome-order baselines (needs the gene table; see strand_blocks.R)
GI <- Sys.getenv("GENE_INFO", "K12_gene_info_precise-db.csv")
if (file.exists(GI)) {
  source(Sys.getenv("STRAND_LIB", "strand_blocks.R"))
  ann <- strand_annotate(cp[, .(gene, idx, block)], A, GI)
  cat("core genes in genome order:", nrow(ann), "; with strand:", ann[!is.na(strand), .N], "\n")
  sb <- strand_blocks(ann); sets <- c(list(adjacency = adj), sb)
  st <- rbindlist(lapply(names(sets), function(nm) { e <- sets[[nm]]
    b <- best(e); p2 <- merge(pt[, .(Function_term, Type, F_unit, multi_operon)], b[, .(Function_term, Type, F_base = bestF)], by = c("Function_term","Type"), all.x = TRUE)
    setnafill(p2, fill = 0, cols = "F_base")
    one <- function(d, target, thr) { u <- d$F_unit >= thr - EPS; a <- d$F_base >= thr - EPS; b10 <- sum(u & !a); b01 <- sum(!u & a)
      data.table(baseline = nm, n_blocks = uniqueN(e$id), median_block = as.numeric(median(e[, .N, by = id]$N)), target = target, threshold = thr, n_terms = nrow(d),
                 units = sum(u), baseline_count = sum(a), units_only = b10, baseline_only = b01,
                 p_mcnemar_exact = if (b10 + b01 > 0) binom.test(b10, b10 + b01, 0.5)$p.value else 1) }
    rbindlist(lapply(c(0.8, 0.5), function(thr) rbind(one(p2[Type == "Operon"], "Operon", thr),
      one(p2[Type == "RC_extended" & multi_operon], "RC_extended, >=2 operons", thr), one(p2[Type == "Regulon" & multi_operon], "Regulon, >=2 operons", thr)))) }))
  fwrite(st, "operon_aware_benchmark_strand.csv"); print(st[threshold == 0.8]); print(st[threshold == 0.5])
  # same five targets as operon_aware_benchmark_long.csv (operon-level scoring included), one row set per baseline; used by the plot script
  sc <- rbindlist(lapply(names(sets), function(nm) score(sets[[nm]])[, set := nm])); fwrite(sc, "operon_aware_benchmark_strand_counts.csv")
  # per-term best F of every gene-order block set, and the terms matched by a unit but by none of these block sets
  bw <- Reduce(function(a, b) merge(a, b, by = c("Function_term", "Type"), all = TRUE),
               lapply(names(sets), function(nm) setnames(best(sets[[nm]])[, .(Function_term, Type, bestF)], "bestF", paste0("F_", nm))))
  bw <- merge(pt[, .(Function_term, Type, multi_operon, F_unit)], bw, by = c("Function_term", "Type"), all.x = TRUE)
  for (j in paste0("F_", names(sets))) set(bw, which(is.na(bw[[j]])), j, 0)
  bw[, F_best_gene_order := do.call(pmax, .SD), .SDcols = paste0("F_", names(sets))]
  fwrite(bw, "operon_aware_benchmark_strand_per_term.csv")
  uo <- rbindlist(lapply(c(0.8, 0.5), function(thr) bw[, .(threshold = thr, n_terms = .N, units = sum(F_unit >= thr - EPS), any_gene_order_block = sum(F_best_gene_order >= thr - EPS),
    units_only = sum(F_unit >= thr - EPS & F_best_gene_order < thr - EPS), gene_order_only = sum(F_unit < thr - EPS & F_best_gene_order >= thr - EPS)), by = .(Type, multi_operon)]))
  fwrite(uo[order(threshold, Type, multi_operon)], "operon_aware_benchmark_units_vs_any_block.csv"); print(uo[order(threshold, Type, multi_operon)])
}

# [added 2026-12-16] Cross-locus matches: terms matched by a unit whose shared genes lie at >= 2 genome loci (gap > 10 genes in K12_genome_order).
# A contiguous genome-order block cannot make such a match by construction, so this counts what co-expression adds beyond gene order.
cross_pairs <- function(ent) {   # ent: data.table(id, gene)
  e <- unique(ent); sz <- e[, .(S = sum(gene %in% k12set)), by = id]
  og <- merge(merge(e, unique(tl[, .(Function_term, Type, Term_size, gene)]), by = "gene", allow.cartesian = TRUE), pos, by = "gene")
  ps <- og[order(id, Function_term, Type, idx), .(ov = .N, n_loci = sum(c(1, diff(idx) > 10))), by = .(id, Function_term, Type, Term_size)]
  ps <- merge(ps, sz, by = "id"); ps[, F := 2 * (ov / S) * (ov / Term_size) / (ov / S + ov / Term_size)]; ps[]
}
cross_count <- function(ps, thr) ps[F >= thr - EPS & n_loci >= 2, .(n_terms = uniqueN(Function_term)), by = Type]
cpu <- cross_pairs(ul[, .(id = unit, gene)])
types <- c("Operon", "RC_strict", "RC_extended", "Regulon")
fill <- function(d) { d <- merge(data.table(Type = types), d, by = "Type", all.x = TRUE); d[is.na(n_terms), n_terms := 0L]; d }
set.seed(2027)
rc <- rbindlist(lapply(1:200, function(i) { x <- copy(ul); x[, gene := sample(gene)]; ps <- cross_pairs(x[, .(id = unit, gene)])
  rbindlist(lapply(c(0.8, 0.5), function(thr) fill(cross_count(ps, thr))[, `:=`(threshold = thr, rep = i)])) }))
base_best <- if (exists("sets")) rbindlist(lapply(sets, best))[, .(F_base_max = max(bestF)), by = .(Function_term, Type)] else ba[, .(Function_term, Type, F_base_max = bestF)]
cl <- rbindlist(lapply(c(0.8, 0.5), function(thr) {
  hit <- unique(cpu[F >= thr - EPS & n_loci >= 2, .(Function_term, Type)])
  hit <- merge(hit, base_best, by = c("Function_term", "Type"), all.x = TRUE); hit[is.na(F_base_max), F_base_max := 0]
  a <- fill(hit[, .(n_terms = .N), by = Type]); b <- fill(hit[F_base_max < thr - EPS, .(n_terms = .N), by = Type])
  r <- rc[threshold == thr, .(random_mean = mean(n_terms), random_hi = quantile(n_terms, .975)), by = Type]
  merge(merge(a[, .(Type, threshold = thr, cross_locus_terms = n_terms)], b[, .(Type, not_matched_by_any_genome_order_block = n_terms)], by = "Type"), r, by = "Type") }))
cl <- merge(cl, tl[, .(n_all_terms = uniqueN(Function_term)), by = Type], by = "Type")
fwrite(cl, "cross_locus_matches.csv"); print(cl[order(threshold, Type)])
fwrite(unique(cpu[F >= 0.5 - EPS & n_loci >= 2][order(-F)], by = c("Function_term", "Type")), "cross_locus_matches_per_term.csv")
