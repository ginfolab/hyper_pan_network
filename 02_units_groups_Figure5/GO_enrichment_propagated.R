# GO enrichment of modules, submodules (if the S5 sheet has them), groups and subregions (Additional file 2, Table S2)
# Works on the unit table (units and groups) and on a table of the original 617 modules and groups (original 617 modules and groups).
# Test as clusterProfiler::enricher with the paper's Table S2 settings: hypergeometric, BH, qvalue
# (lambda 0.05, bootstrap), minGSSize 1, no maximum; kept Count >= 5 and qvalue < 0.05.
# GO annotation: RegulonDB Gene2GO mapped to the core genes (Annotation/Ec_core_gene2GO.csv), either
# direct (MODE=direct) or propagated to all ancestors (MODE=propagated; is_a, part_of, regulates,
# positively/negatively regulates, as GO.db's ANCESTOR maps; hierarchy from GO.db 3.22).
# Background: the core genes with at least one GO annotation (2,175).
# Usage: MODE=propagated Rscript GO_enrichment_propagated.R  (env: XLSX, GO_T2G, GO_ANC, OUT)
suppressPackageStartupMessages({ library(dplyr); library(qvalue); library(readxl) })
mode   <- Sys.getenv("MODE", "propagated")
xlsx   <- Sys.getenv("XLSX", "Additional_file_2_newgroups.xlsx")
t2g_f  <- Sys.getenv("GO_T2G", "Annotation/Ec_core_gene2GO.csv")
anc_f  <- Sys.getenv("GO_ANC", "Annotation/GOdb322_ancestors.tsv")
out    <- Sys.getenv("OUT", paste0("GO_rows_", mode, ".csv"))

t2g <- unique(read.csv(t2g_f, stringsAsFactors = FALSE)[, c("GO", "Ec_clustid")])
if (mode == "propagated") {
  anc <- read.delim(anc_f, header = FALSE, col.names = c("GO", "Ancestor"), stringsAsFactors = FALSE)
  up  <- inner_join(t2g, anc, by = "GO", relationship = "many-to-many") %>% transmute(GO = Ancestor, Ec_clustid)
  t2g <- unique(bind_rows(t2g, up))
}
UNIV <- unique(t2g$Ec_clustid); N <- length(UNIV)
sets <- lapply(split(t2g$Ec_clustid, t2g$GO), unique)
cat(mode, ": genes", N, "| GO terms", length(sets), "| gene-GO pairs", nrow(t2g), "\n")

s5 <- read_excel(xlsx, sheet = "Supp. Table S5", skip = 1)
nodes <- bind_rows(
  s5 %>% filter(!is.na(Module))    %>% transmute(Node_ID = Module,    Type = "Module",    Gene = Ec_clustid),
  if ("Submodule" %in% names(s5)) s5 %>% filter(!is.na(Submodule)) %>% transmute(Node_ID = Submodule, Type = "Submodule", Gene = Ec_clustid),   # original-module table (original modules) has no Submodule column
  s5 %>% filter(grepl("^Group_", Group)) %>% transmute(Node_ID = Group, Type = "Group", Gene = Ec_clustid),
  s5 %>% filter(!is.na(SubRegion)) %>% transmute(Node_ID = SubRegion, Type = "Region", Gene = Ec_clustid))

enrich <- function(genes) {
  genes <- intersect(unique(genes), UNIV); n <- length(genes); if (!n) return(NULL)
  k <- vapply(sets, function(s) sum(genes %in% s), 0L); keep <- k > 0; if (!any(keep)) return(NULL)
  M <- lengths(sets)[keep]; kk <- k[keep]
  p <- phyper(kk - 1, M, N - M, n, lower.tail = FALSE)
  qv <- tryCatch(qvalue(p = p, lambda = 0.05, pi0.method = "bootstrap")$qvalues, error = function(e) rep(NA_real_, length(p)))
  ids <- names(sets)[keep]
  gid <- vapply(ids, function(i) paste(sort(intersect(genes, sets[[i]])), collapse = "/"), "")
  r <- data.frame(ID = ids, GeneRatio = paste0(kk, "/", n), BgRatio = paste0(M, "/", N), pvalue = unname(p),
                  p.adjust = p.adjust(p, "BH"), qvalue = unname(qv), geneID = unname(gid), Count = unname(kk),
                  stringsAsFactors = FALSE)
  r[order(r$pvalue), ]
}
res <- list()
for (ty in c("Module", "Submodule", "Group", "Region")) {
  nd <- nodes %>% filter(Type == ty)
  for (x in unique(nd$Node_ID)) {
    r <- enrich(nd$Gene[nd$Node_ID == x]); if (is.null(r)) next
    r <- r %>% filter(Count >= 5, qvalue < 0.05)
    if (nrow(r)) { r$Node_ID <- x; r$Type <- ty; res[[paste(ty, x)]] <- r }
  }
}
go <- bind_rows(res)
write.csv(go, out, row.names = FALSE)
print(go %>% group_by(Type) %>% summarise(nodes = n_distinct(Node_ID), rows = n()))
cat("rows", nrow(go), "| distinct GO", n_distinct(go$ID), "\n")
