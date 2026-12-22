#clustid2genename2Bname2describe
library(dplyr)
library(stringr)
table1 <- read.table("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Ec_gene_Name2.txt", header=T, sep="\t", quote="")

table2 <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Module_Gene_Region_Annotation.RDS")
MBGD_anno <- read.table("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/MBGD_anno.txt", header=T, sep="\t", quote="") %>%
  mutate(Descri = paste0(category,": ",Descri))

final_table <- table2 %>%
  left_join(table1 , by = c("Gene" = "clustid"))   %>%
  mutate(Module = str_replace(Module, "S1_M", "Module_")) 


anno_map <- MBGD_anno %>%
  select(category, Descri) %>%
  # make sure there are no duplicates, so the join does not add rows
  distinct(category, .keep_all = TRUE)

# 2. Define the four columns to replace
target_cols <- c("KEGG", "COG", "TIGR", "MBGD")

# 3. Replace in a loop
final_table_translated <- final_table

for (col_name in target_cols) {
  final_table_translated <- final_table_translated %>%
    # left join the translation table
    left_join(anno_map, by = setNames("category", col_name)) %>%
    # replace the column with Descri where found, otherwise keep the original value
    mutate(!!sym(col_name) := ifelse(!is.na(Descri), Descri, !!sym(col_name))) %>%
    # drop the temporary Descri column before the next iteration
    select(-Descri)
}

# install the package on first run (skip if already installed)
# install.packages("writexl")
library(writexl)

# keep the .xlsx extension
output_filename <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/paper_figures/Table5 Genomic_Network_Positions_and_Annotations.xlsx"
output_path <- file.path(output_filename)

# use write_xlsx to export a real Excel file
write_xlsx(final_table_translated, path = output_path)

message(paste(">>> Excel file exported to:", output_path))

