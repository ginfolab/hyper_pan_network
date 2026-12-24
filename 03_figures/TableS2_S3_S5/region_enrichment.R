# Enrichment of any set of nodes (Additional file 2, Tables S2/S3): modules, submodules, groups and the subregions of Figure 6.
# Test of all rows of Table S2:
# clusterProfiler::enricher re-implemented (hypergeometric, BH, qvalue lambda 0.05 bootstrap), Count >= 5, q < 0.05.
#   KEGG/TIGR/COG/MBGD/Regulon/Operon/Kmodule: background = core genes with a term in Ec_gene2go (2,604)
#   GO (propagated to parent terms): background = the 2,175 GO-annotated core genes
# Usage: Rscript region_enrichment.R nodes.csv(Node_ID,Gene) core_genes.txt Ec_gene2go Ec_go2term GO_propagated.csv out.csv
suppressPackageStartupMessages(library(qvalue))
a <- commandArgs(TRUE)
nodes <- read.csv(a[1]); core <- readLines(a[2])
rd <- function(f) read.csv(f, header=FALSE, sep="\t", quote="", fill=TRUE)[,1:2]
t1 <- rd(a[3]); t1 <- unique(t1[t1[[2]] %in% core,]); nm <- rd(a[4]); nm <- nm[!duplicated(nm[[1]]),]
nm <- setNames(trimws(nm[[2]]), nm[[1]])
go <- unique(read.csv(a[5])[,c("GO","Ec_clustid")])
qv <- function(p) tryCatch(qvalue(p=p, lambda=0.05, pi0.method="bootstrap")$qvalues, error=function(e) rep(NA_real_, length(p)))   # as in clusterProfiler: NA if pi0 cannot be estimated
run <- function(term, gene, kind) {
  sets <- split(gene, term); univ <- unique(gene); N <- length(univ); cat(kind, "background", N, "terms", length(sets), "\n")
  do.call(rbind, lapply(unique(nodes$Node_ID), function(id) {
    g <- unique(nodes$Gene[nodes$Node_ID==id]); g <- g[g %in% univ]; n <- length(g); if (n == 0) return(NULL)
    k <- vapply(sets, function(s) sum(g %in% s), 0L); s <- sets[k>0]; k <- k[k>0]; M <- lengths(s)
    p <- unname(phyper(k-1, M, N-M, n, lower.tail=FALSE))
    r <- data.frame(Node_ID=id, kind=kind, ID=names(s), GeneRatio=paste0(k,"/",n), BgRatio=paste0(M,"/",N), pvalue=p,
      p.adjust=p.adjust(p,"BH"), qvalue=qv(p),
      geneID=vapply(s, function(x) paste(sort(intersect(g,x)), collapse="/"), ""), Count=unname(k))
    r <- r[order(r$pvalue),]; r[which(r$Count>=5 & r$qvalue<0.05),] }))
}
x <- run(t1[[1]], t1[[2]], "cat"); x$Description <- ifelse(is.na(nm[x$ID]), x$ID, nm[x$ID])
x <- x[!grepl("Unknown|Others|unknown|Other", x$Description),]
y <- run(go$GO, go$Ec_clustid, "GO"); y$Description <- NA
write.csv(rbind(x,y), a[6], row.names=FALSE); print(table(rbind(x,y)[,c("Node_ID","kind")]))
