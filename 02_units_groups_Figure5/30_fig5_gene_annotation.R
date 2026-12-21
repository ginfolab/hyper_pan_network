# =====================================================================================
# 30_fig5_gene_annotation.R  -  Figure 5, step F0
# Export the author's gene annotation table (RDS) to CSV for the COG annotation step (33_).
# The original analysis used exactly this export (write.csv of the RDS = module_gene_region_anno.csv,
# byte-identical); 2,689 rows x 13 columns (Ec_clustid, Module, Group, SubRegion, Region, ..., cog_anno, ...).
# Input  : /Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Module_Gene_Region_Annotation.RDS
# Output : <FIG56_OUT>/work/module_gene_region_anno.csv
# Run    : Rscript 30_fig5_gene_annotation.R      (base R; < 1 s)
# =====================================================================================
ANNOT <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Module_Gene_Region_Annotation.RDS"
OUT   <- Sys.getenv("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
stopifnot(file.exists(ANNOT)); dir.create(file.path(OUT, "work"), showWarnings = FALSE, recursive = TRUE)
x <- readRDS(ANNOT)
write.csv(x, file.path(OUT, "work", "module_gene_region_anno.csv"), row.names = FALSE)
cat("rows", nrow(x), "| cols", ncol(x), "\n")
