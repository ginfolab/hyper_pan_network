# =====================================================================================
# 10_module_gene_map.R  -  step 1 of the Figure 5 / Figure 6 pipeline
# Gene -> module map of the paper's 617 Louvain modules.
# Input  : 05_data/core_network_louvain_modules.csv of this repository (made by 01_pipeline/Core network and Louvain modules.R)
# Output : <OUT>/work/module_gene_map.csv  (gene, Module)
# Run    : Rscript 10_module_gene_map.R        (seconds)
# Packages: data.table
# =====================================================================================
suppressMessages(library(data.table))
HERE  <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
ANNOT <- Sys.getenv("MODULE_MAP", file.path(HERE, "..", "05_data", "core_network_louvain_modules.csv"))
OUT   <- Sys.getenv("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
stopifnot(file.exists(ANNOT)); dir.create(file.path(OUT, "work"), showWarnings = FALSE, recursive = TRUE)
y <- unique(fread(ANNOT)[, .(gene, Module)])
fwrite(y, file.path(OUT, "work", "module_gene_map.csv"))
cat("rows", nrow(y), "| modules", uniqueN(y$Module), "| genes", uniqueN(y$gene), "\n")   # 2,604 genes, 617 modules
