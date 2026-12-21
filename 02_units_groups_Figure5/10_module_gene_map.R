# =====================================================================================
# 10_module_gene_map.R  -  step 1 of the Figure 5 / Figure 6 pipeline
# Gene -> module map of the paper's 617 Louvain modules, from the author's annotation file.
# Input  : /Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Module_Gene_Region_Annotation.RDS
# Output : <OUT>/work/module_gene_map.csv  (gene, Module, Gene_name; duplicate rows of the RDS removed)
# Run    : Rscript 10_module_gene_map.R        (seconds)
# Packages: data.table
# =====================================================================================
suppressMessages(library(data.table))
ANNOT <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Module_Gene_Region_Annotation.RDS"
OUT   <- Sys.getenv("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
stopifnot(file.exists(ANNOT)); dir.create(file.path(OUT, "work"), showWarnings = FALSE, recursive = TRUE)
x <- as.data.table(readRDS(ANNOT))
y <- unique(x[!is.na(Module) & Module != "", .(gene = Ec_clustid, Module, Gene_name)])
fwrite(y, file.path(OUT, "work", "module_gene_map.csv"))
cat("rows", nrow(y), "| modules", uniqueN(y$Module), "| genes", uniqueN(y$gene), "\n")   # 2,604 genes, 617 modules
