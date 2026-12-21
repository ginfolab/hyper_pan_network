# Strand-aware genome-order baselines for the operon-aware and protein-complex benchmarks.
# Gene table: K12_gene_info_precise-db.csv = data/gene_info.csv of https://github.com/SBRG/precise-db
#   (E. coli K-12 MG1655, NC_000913.3: b-number, start, stop, strand, gene_name, operon, cog; 4,386 genes).
# cp: data.table(gene = Ec_clustid, idx = position in K12_genome_order.txt, block = adjacency block), core genes only, ordered by idx.
# A:  Module_Gene_Region_Annotation (Ec_clustid, B_name).
# Returns a list of entity tables data.table(id, gene):
#   directon      = adjacency blocks split where the strand changes;
#   directon_dXX  = additionally split where the intergenic gap (next start - previous stop) exceeds XX bp.
strand_annotate <- function(cp, A, gi_file) {
  gi <- fread(gi_file); setnames(gi, 1, "b"); gi[, b := toupper(b)]
  bn <- unique(A[!is.na(B_name) & B_name != "", .(gene = Ec_clustid, b = toupper(trimws(B_name)))])
  cand <- merge(merge(cp[, .(gene, idx)], bn, by = "gene"), gi[, .(b, start, stop, strand)], by = "b")
  # a cluster with several K-12 genes (paralogues): keep the gene whose coordinate fits the cluster's place in the genome order
  one <- cand[, if (.N == 1) .SD, by = gene]
  pred <- approxfun(one$idx, one$start, rule = 2)
  cand[, dev := abs(start - pred(idx))]
  pick <- cand[order(gene, dev)][!duplicated(gene)]
  out <- merge(cp, pick[, .(gene, b, start, stop, strand)], by = "gene", all.x = TRUE)[order(idx)]
  out[]
}
strand_blocks <- function(x, dists = c(25, 50, 100, 150, 200, 300)) {   # x: output of strand_annotate
  n <- nrow(x); i <- 2:n
  newblock <- x$block[i] != x$block[i - 1]
  strand_change <- !is.na(x$strand[i]) & !is.na(x$strand[i - 1]) & x$strand[i] != x$strand[i - 1]   # unknown strand: no break
  gap <- x$start[i] - x$stop[i - 1]
  mk <- function(brk, tag) data.table(id = paste0(tag, "_", cumsum(c(TRUE, brk))), gene = x$gene)
  res <- list(directon = mk(newblock | strand_change, "Dir"))
  for (d in dists) res[[paste0("directon_d", d)]] <- mk(newblock | strand_change | (!is.na(gap) & gap > d), paste0("Dir", d))
  res
}
