# Shared by the two settings grids: modules -> number of genes covered by matched operons and RC_strict sets.
# Each term is matched to its best module; a match needs F >= 0.5 and at least two shared genes; recall over the term's genes in the network;
# terms with fewer than two genes in the network and modules with fewer than two genes are not used.
# operon_pairs (all module-operon pairs, not one-to-one) is written for information; the settings are chosen by genes_covered.
suppressMessages(library(data.table)); setDTthreads(1)
INDIR <- Sys.getenv("INDIR", "."); OUTDIR <- Sys.getenv("OUTDIR", "."); inp <- function(f) file.path(INDIR, f)
ref <- as.data.table(readRDS(inp("The latest annotation of RegulonDB genes.RDS")))
term_genes <- function(d) { g <- strsplit(d$Term_clustid, ", ", fixed = TRUE); unique(data.table(op = rep(seq_along(g), lengths(g)), gene = unlist(g))) }
operons <- term_genes(ref[Type == "Operon"]); operon_size <- ref[Type == "Operon"]$Term_size; rc_strict <- term_genes(ref[Type == "RC_only"])
covered <- function(tg, m, size) {
  h <- tg[gene %in% names(m)][, mod := m[gene]]; n_term <- h[, .N, by = op]
  o <- h[, .(ov = .N), by = .(op, mod)][n_term, on = "op", n := i.N][n >= 2 & size[mod] >= 2][, F := 2 * ov / (n + size[mod])]
  b <- o[order(op, -F, mod)][!duplicated(op)][F >= 0.5 - 1e-9 & ov >= 2]; h[b, on = .(op, mod), nomatch = 0]$gene }
score <- function(m) {                                # m: module number, named by gene
  size <- tabulate(m); h <- operons[gene %in% names(m)][, mod := m[gene]][, .N, by = .(op, mod)][, F := 2 * N / (size[mod] + operon_size[op])]
  data.table(genes_covered = uniqueN(c(covered(operons, m, size), covered(rc_strict, m, size))), operon_pairs = h[F >= 0.5 - 1e-9 & N >= 2, .N], n_modules = length(size)) }
