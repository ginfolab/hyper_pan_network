# Protein-complex benchmark of the units.
# Inputs: UniProt proteome TSV (Entry, Gene Names (ordered locus)), Complex Portal 83333.tsv,
# Module_Gene_Region_Annotation.RDS, K12_genome_order.txt, units_666_genes.csv, RegulonDB annotation RDS.
# Downloads:
#   UniProt:        https://rest.uniprot.org/uniprotkb/stream?format=tsv&query=proteome:UP000000625&fields=accession,id,gene_primary,gene_names,gene_oln,protein_name,reviewed,length
#   Complex Portal: https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/83333.tsv
# Writes complex_benchmark_long.csv, complex_benchmark_random_reps.csv, complex_benchmark_per_complex.csv, complex_benchmark_mcnemar.csv,
# complex_core_genes.csv, complex_benchmark_strand.csv, complex_benchmark_strand_counts.csv, complex_benchmark_strand_per_complex.csv and
# complex_benchmark_units_vs_any_block.csv (strand-aware gene-order baselines; needs
# strand_blocks.R and K12_gene_info_precise-db.csv), complex_cross_locus_matches.csv and complex_cross_locus_matches_per_complex.csv.
suppressMessages(library(data.table))
EPS <- 1e-9   # [fixed 2026-12-16] tolerance for F thresholds (F = 0.8 exactly can evaluate to 0.7999... in floating point)
MIN_SHARED <- as.integer(Sys.getenv("MIN_SHARED", "2"))   # a complex and a unit (or block) match only if they share at least this many genes
B <- Sys.getenv("BASE", "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/")
UP <- Sys.getenv("UNIPROT", paste0(B, "Complex_benchmark/UniProt.tsv"))
CP <- Sys.getenv("CPX", paste0(B, "Complex_benchmark/83333.tsv"))
A <- as.data.table(readRDS(paste0(B, "Module_Gene_Region_Annotation.RDS")))
up <- fread(UP, sep = "\t", quote = ""); cp <- fread(CP, sep = "\t", quote = ""); setnames(cp, 1, "cpx")
pl <- cp[, .(tok = unlist(strsplit(`Expanded participant list`, "\\|"))), by = .(cpx, name = `Recommended name`)]
pl[, acc := sub("-[0-9]+$", "", sub("-PRO_.*$", "", sub("\\(.*$", "", tok)))]
prot <- pl[!grepl("^(CHEBI|URS|CPX)", acc)]
bmap <- up[, .(b = toupper(unlist(regmatches(`Gene Names (ordered locus)`, gregexpr("b[0-9]{4}", `Gene Names (ordered locus)`))))), by = .(acc = Entry)]
bn <- A[!is.na(B_name) & B_name != "", .(b = toupper(trimws(unlist(strsplit(B_name, "[,;| ]"))))), by = Ec_clustid][grepl("^B[0-9]{4}$", b)]
pg <- unique(merge(merge(prot, bmap, by = "acc"), bn, by = "b")[, .(cpx, name, Ec_clustid)])
cs <- pg[, .(n_core = uniqueN(Ec_clustid)), by = cpx]
gs <- pg[cpx %in% cs[n_core >= 2, cpx]][order(cpx, Ec_clustid), .(key = paste(sort(Ec_clustid), collapse = ";")), by = cpx]
keep <- gs[!duplicated(key), cpx]                                   # 219 distinct complexes with >= 2 core genes
k12set <- unique(A[!is.na(B_name) & B_name != "", Ec_clustid])
U <- fread(paste0(B, "FigureS9B_scheme2/inputs/units_666_genes.csv")); ul <- U[, .(gene = unlist(strsplit(genes, ";"))), by = .(id = unit)]
go <- fread(paste0(B, "K12_genome_order.txt"))$Ec_clustid
pos <- data.table(gene = go, idx = seq_along(go))[!duplicated(gene)]
cpos <- pos[gene %in% unique(A$Ec_clustid)][order(idx)][, block := cumsum(c(1, diff(idx) != 1))]
adj <- cpos[, .(id = paste0("Adj_", block), gene)]                 # 694 adjacency blocks
R <- as.data.table(readRDS(paste0(B, "RegulonDB/The latest annotation of RegulonDB genes.RDS")))
g2op <- unique(R[Type == "Operon", .(gene = trimws(unlist(strsplit(Term_clustid, ",")))), by = .(op = Function_term)])
tl <- unique(pg[cpx %in% keep, .(term = cpx, gene = Ec_clustid)]); tsz <- tl[, .(Term_size = .N), by = term]
opmap <- function(dt) { x <- merge(dt, g2op, by = "gene", all.x = TRUE, allow.cartesian = TRUE); x[is.na(op), op := paste0("solo_", gene)]; unique(x[, !"gene"]) }
fwrite(merge(tl, unique(cp[, .(term = cpx, name = `Recommended name`)]), by = "term"), "complex_core_genes.csv")   # the 219 complexes as core-gene sets (read by unit_locus_span.R)
term_ops <- opmap(tl); nop <- term_ops[, .(n_op = uniqueN(op)), by = term]; multi <- nop[n_op >= 2, term]   # 97
score <- function(ent) {
  e <- unique(ent); sz <- e[, .(S = sum(gene %in% k12set)), by = id]
  ov <- merge(e, tl, by = "gene", allow.cartesian = TRUE)[, .(ov = .N), by = .(id, term)]
  ov <- merge(merge(ov, sz, by = "id"), tsz, by = "term"); ov <- ov[ov >= MIN_SHARED]; ov[, `:=`(P = ov / S, Rr = ov / Term_size)][, F := 2*P*Rr/(P+Rr)]
  g <- ov[, .(bestF = max(F)), by = term]
  eo <- opmap(e[gene %in% k12set, .(id, gene)]); esz <- eo[, .(n_eop = .N), by = id]
  oo <- merge(eo, term_ops[term %in% multi], by = "op", allow.cartesian = TRUE)[, .(ov = .N), by = .(id, term)]
  oo <- merge(merge(oo, esz, by = "id"), nop, by = "term"); oo[, `:=`(P = ov / n_eop, Rr = ov / n_op)][, F := 2*P*Rr/(P+Rr)]
  o <- oo[, .(bestF = max(F)), by = term]
  rbindlist(lapply(c(0.8, 0.5), function(thr) data.table(threshold = thr,
    target = c("All complexes", "Multi-TU complexes", "Multi-TU, TU-collapsed"), n_terms = c(nrow(tsz), length(multi), length(multi)),
    count = c(g[bestF >= thr - EPS, .N], g[term %in% multi & bestF >= thr - EPS, .N], o[bestF >= thr - EPS, .N]))))
}
set.seed(2026)
res <- rbind(score(ul)[, set := "Units (this study)"], score(adj)[, set := "Genome adjacency blocks"])
rnd <- rbindlist(lapply(1:200, function(i) { x <- copy(ul); x[, gene := sample(gene)]; score(x)[, rep := i] }))[, set := "Random size-matched units"]
fwrite(res, "complex_benchmark_long.csv"); fwrite(rnd, "complex_benchmark_random_reps.csv")
bf <- function(ent) { e <- unique(ent); sz <- e[, .(S = sum(gene %in% k12set)), by = id]
  ov <- merge(e, tl, by = "gene", allow.cartesian = TRUE)[, .(ov = .N), by = .(id, term)]
  ov <- merge(merge(ov, sz, by = "id"), tsz, by = "term")[ov >= MIN_SHARED]; ov[, F := 2*(ov/S)*(ov/Term_size)/((ov/S)+(ov/Term_size))]; ov[, .SD[which.max(F)], by = term] }
bu <- bf(ul); ba <- bf(adj)
cmp <- merge(merge(tsz, bu[, .(term, unit = id, F_unit = F)], by = "term", all.x = TRUE), ba[, .(term, F_adj = F)], by = "term", all.x = TRUE)
cmp <- merge(cmp, unique(cp[, .(term = cpx, name = `Recommended name`)]), by = "term")[, multiTU := term %in% multi]
setnafill(cmp, fill = 0, cols = c("F_unit", "F_adj")); fwrite(cmp, "complex_benchmark_per_complex.csv")
# [added 2026-12-16] exact McNemar tests, units vs adjacency
mc <- function(d, thr) { u <- d$F_unit >= thr - EPS; a <- d$F_adj >= thr - EPS; b10 <- sum(u & !a); b01 <- sum(!u & a)
  data.table(threshold = thr, n_terms = nrow(d), units = sum(u), adjacency = sum(a), units_only = b10, adjacency_only = b01,
             p_mcnemar_exact = if (b10 + b01 > 0) binom.test(b10, b10 + b01, 0.5)$p.value else 1) }
tests <- rbindlist(lapply(c(0.8, 0.5), function(thr) rbind(cbind(target = "All complexes", mc(cmp, thr)), cbind(target = "Complexes in >=2 operons", mc(cmp[multiTU == TRUE], thr)))))
fwrite(tests, "complex_benchmark_mcnemar.csv"); print(tests)
# [added 2026-12-16] Strand-aware genome-order baselines (needs the gene table; see strand_blocks.R)
GI <- Sys.getenv("GENE_INFO", paste0(B, "Operon_aware_benchmark/K12_gene_info_precise-db.csv"))
if (file.exists(GI)) {
  source(Sys.getenv("STRAND_LIB", "strand_blocks.R"))
  ann <- strand_annotate(cpos[, .(gene, idx, block)], A, GI); sb <- strand_blocks(ann); sets <- c(list(adjacency = adj), sb)
  st <- rbindlist(lapply(names(sets), function(nm) { e <- sets[[nm]]; b <- bf(e)
    p2 <- merge(cmp[, .(term, F_unit, multiTU)], b[, .(term, F_base = F)], by = "term", all.x = TRUE); setnafill(p2, fill = 0, cols = "F_base")
    one <- function(d, target, thr) { u <- d$F_unit >= thr - EPS; a <- d$F_base >= thr - EPS; b10 <- sum(u & !a); b01 <- sum(!u & a)
      data.table(baseline = nm, n_blocks = uniqueN(e$id), target = target, threshold = thr, n_terms = nrow(d), units = sum(u), baseline_count = sum(a),
                 units_only = b10, baseline_only = b01, p_mcnemar_exact = if (b10 + b01 > 0) binom.test(b10, b10 + b01, 0.5)$p.value else 1) }
    rbindlist(lapply(c(0.8, 0.5), function(thr) rbind(one(p2, "All complexes", thr), one(p2[multiTU == TRUE], "Complexes in >=2 operons", thr)))) }))
  fwrite(st, "complex_benchmark_strand.csv"); print(st[threshold == 0.8]); print(st[threshold == 0.5])
  sc <- rbindlist(lapply(names(sets), function(nm) score(sets[[nm]])[, set := nm])); fwrite(sc, "complex_benchmark_strand_counts.csv")   # three targets per baseline, for the plot
  # per-complex best F of every gene-order block set, and the complexes matched by a unit but by none of these block sets
  bw <- Reduce(function(a, b) merge(a, b, by = "term", all = TRUE), lapply(names(sets), function(nm) setnames(bf(sets[[nm]])[, .(term, F)], "F", paste0("F_", nm))))
  bw <- merge(cmp[, .(term, name, Term_size, multiTU, unit, F_unit)], bw, by = "term", all.x = TRUE)
  for (j in paste0("F_", names(sets))) set(bw, which(is.na(bw[[j]])), j, 0)
  bw[, F_best_gene_order := do.call(pmax, .SD), .SDcols = paste0("F_", names(sets))]
  fwrite(bw, "complex_benchmark_strand_per_complex.csv")
  uo <- rbindlist(lapply(c(0.8, 0.5), function(thr) rbindlist(lapply(list(all = bw, multi = bw[multiTU == TRUE]), function(d) d[, .(threshold = thr, n_complexes = .N, units = sum(F_unit >= thr - EPS),
    any_gene_order_block = sum(F_best_gene_order >= thr - EPS), units_only = sum(F_unit >= thr - EPS & F_best_gene_order < thr - EPS), gene_order_only = sum(F_unit < thr - EPS & F_best_gene_order >= thr - EPS))]), idcol = "set")))
  fwrite(uo, "complex_benchmark_units_vs_any_block.csv"); print(uo)
  print(bw[F_unit >= 0.8 - EPS & F_best_gene_order < 0.8 - EPS, .(name, Term_size, multiTU, unit, F_unit = round(F_unit, 2), F_best_gene_order = round(F_best_gene_order, 2))])
}
# [added 2026-12-16] Cross-locus matches: complexes matched by a unit whose shared genes lie at >= 2 genome loci (gap > 10 genes).
cross_pairs <- function(ent) { e <- unique(ent); sz <- e[, .(S = sum(gene %in% k12set)), by = id]
  og <- merge(merge(e, tl, by = "gene", allow.cartesian = TRUE), pos, by = "gene")
  ps <- og[order(id, term, idx), .(ov = .N, n_loci = sum(c(1, diff(idx) > 10))), by = .(id, term)]
  ps <- merge(merge(ps, sz, by = "id"), tsz, by = "term"); ps[, F := 2 * (ov / S) * (ov / Term_size) / (ov / S + ov / Term_size)]; ps[] }
cpu <- cross_pairs(ul); set.seed(2027)
rc <- rbindlist(lapply(1:200, function(i) { x <- copy(ul); x[, gene := sample(gene)]; ps <- cross_pairs(x)
  data.table(rep = i, threshold = c(0.8, 0.5), n = c(ps[F >= 0.8 - EPS & n_loci >= 2, uniqueN(term)], ps[F >= 0.5 - EPS & n_loci >= 2, uniqueN(term)])) }))
bb <- if (exists("sets")) rbindlist(lapply(sets, function(e) bf(e)[, .(term, F)]))[, .(F_base_max = max(F)), by = term] else ba[, .(term, F_base_max = F)]
cl <- rbindlist(lapply(c(0.8, 0.5), function(thr) { hit <- merge(unique(cpu[F >= thr - EPS & n_loci >= 2, .(term)]), bb, by = "term", all.x = TRUE); hit[is.na(F_base_max), F_base_max := 0]
  data.table(threshold = thr, n_complexes = nrow(tsz), cross_locus_complexes = nrow(hit), not_matched_by_any_genome_order_block = hit[F_base_max < thr - EPS, .N],
             random_mean = rc[threshold == thr, mean(n)], random_hi = rc[threshold == thr, quantile(n, .975)]) }))
fwrite(cl, "complex_cross_locus_matches.csv"); print(cl)
xx <- merge(unique(cpu[F >= 0.5 - EPS & n_loci >= 2][order(-F)], by = "term"), unique(cp[, .(term = cpx, name = `Recommended name`)]), by = "term")
fwrite(xx[order(-F)], "complex_cross_locus_matches_per_complex.csv")
