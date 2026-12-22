# Unit-centred view of what co-expression adds beyond gene order (2026-12-16; follows the strand-aware baseline result).
# For every unit: at how many genome loci do its K-12 genes lie (a new locus starts where two consecutive unit genes are
# more than 10 positions apart in K12_genome_order.txt), and does a multi-locus unit lie inside one regulon / regulatory code / complex?
# "Inside": >= 80 % of the unit's K-12 genes belong to the term, and those shared genes lie at >= 2 loci.
# Null: 200 random gene shuffles across units with unit sizes kept (seed 2028).
# Inputs: Module_Gene_Region_Annotation.RDS, K12_genome_order.txt, units_666_genes.csv, RegulonDB annotation RDS,
#         complex_core_genes.csv (written by complex_benchmark.R; optional).
# Writes unit_locus_span.csv, unit_locus_span_summary.csv, multilocus_units_inside_terms.csv.
suppressMessages(library(data.table)); EPS <- 1e-9
B <- Sys.getenv("BASE", "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/")
UNITS <- Sys.getenv("UNITS", paste0(B, "FigureS9B_scheme2/inputs/units_666_genes.csv"))
CG <- Sys.getenv("CPX_GENES", paste0(B, "Complex_benchmark/complex_core_genes.csv"))
A <- as.data.table(readRDS(paste0(B, "Module_Gene_Region_Annotation.RDS"))); k12set <- unique(A[!is.na(B_name) & B_name != "", Ec_clustid])
U <- fread(UNITS); ul <- U[, .(gene = unlist(strsplit(genes, ";"))), by = .(id = unit)]
go <- fread(paste0(B, "K12_genome_order.txt"))$Ec_clustid; pos <- data.table(gene = go, idx = seq_along(go))[!duplicated(gene)]
R <- as.data.table(readRDS(paste0(B, "RegulonDB/The latest annotation of RegulonDB genes.RDS")))[, .(Function_term, Term_clustid, Term_size, Type)]
R[, Type := fcase(Type == "RC_only", "RC_strict", Type == "RC_muti", "RC_extended", default = Type)]
tl <- unique(R[, .(gene = trimws(unlist(strsplit(Term_clustid, ",")))), by = .(Function_term, Type, Term_size)])
if (file.exists(CG)) { cg <- fread(CG); cg[, Term_size := .N, by = term]
  tl <- rbind(tl, cg[, .(Function_term = paste0(term, " ", name), Type = "Complex", Term_size, gene)]) }
stat <- function(e) {
  e <- unique(e); ep <- merge(e[gene %in% k12set], pos, by = "gene")
  us <- ep[order(id, idx), .(n_k12_genes = .N, n_loci = sum(c(1, diff(idx) > 10))), by = id]
  og <- merge(ep, tl, by = "gene", allow.cartesian = TRUE)
  ps <- og[order(id, Function_term, Type, idx), .(shared = .N, shared_loci = sum(c(1, diff(idx) > 10))), by = .(id, Function_term, Type, Term_size)]
  ps <- merge(ps, us, by = "id"); ps[, precision := shared / n_k12_genes]
  inside <- ps[n_loci >= 2 & shared_loci >= 2 & precision >= 0.8 - EPS]
  list(us = us, inside = inside, n_multi = us[n_loci >= 2, .N], any = inside[Type != "Operon", uniqueN(id)],
       regulon = inside[Type == "Regulon", uniqueN(id)], rc = inside[Type %in% c("RC_strict", "RC_extended"), uniqueN(id)], complex = inside[Type == "Complex", uniqueN(id)])
}
o <- stat(ul); set.seed(2028)
rr <- rbindlist(lapply(1:200, function(i) { x <- copy(ul); x[, gene := sample(gene)]; s <- stat(x)
  data.table(rep = i, n_multi = s$n_multi, any = s$any, regulon = s$regulon, rc = s$rc, complex = s$complex) }))
p_emp <- function(obs, null) (1 + sum(null >= obs)) / (length(null) + 1)
sm <- data.table(metric = c("units with K-12 genes", "single-locus units", "multi-locus units", "K-12 genes in multi-locus units", "K-12 genes in all units",
    "multi-locus units inside one regulon / RC / complex", "  inside a Regulon", "  inside an RC_strict / RC_extended term", "  inside a complex"),
  observed = c(nrow(o$us), o$us[n_loci == 1, .N], o$n_multi, o$us[n_loci >= 2, sum(n_k12_genes)], sum(o$us$n_k12_genes), o$any, o$regulon, o$rc, o$complex),
  random_mean = c(NA, mean(nrow(o$us) - rr$n_multi), mean(rr$n_multi), NA, NA, mean(rr$any), mean(rr$regulon), mean(rr$rc), mean(rr$complex)),
  random_max = c(NA, max(nrow(o$us) - rr$n_multi), max(rr$n_multi), NA, NA, max(rr$any), max(rr$regulon), max(rr$rc), max(rr$complex)),
  p_one_sided = c(NA, p_emp(o$us[n_loci == 1, .N], nrow(o$us) - rr$n_multi), NA, NA, NA, p_emp(o$any, rr$any), p_emp(o$regulon, rr$regulon), p_emp(o$rc, rr$rc), p_emp(o$complex, rr$complex)))
fwrite(o$us, "unit_locus_span.csv"); fwrite(sm, "unit_locus_span_summary.csv"); fwrite(o$inside[Type != "Operon"][order(-shared)], "multilocus_units_inside_terms.csv")
print(sm); print(o$us[n_loci >= 2, .N, by = .(size = cut(n_k12_genes, c(1, 2, 4, 9, 19, 500)))][order(size)])
