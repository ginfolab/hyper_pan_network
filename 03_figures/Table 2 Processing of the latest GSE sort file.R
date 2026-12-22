# Load the required packages
library(readxl)
library(writexl)
library(dplyr)
library(purrr)
library(GEOquery) # for fetching data from NCBI

# =========================================================================
# Part 1: extract the exact samples used (Used_GSM_IDs & Sample_Count, required by NAR)
# =========================================================================
tpm_file <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/New_pangenome_Escherichia_coli_TPM5.xlsx"
dataset_names <- excel_sheets(tpm_file)

message("Extracting the list of samples actually used from the TPM matrices...")
sample_info_list <- map_dfr(dataset_names, function(gse) {
  # [key]: read only the first line (column names) instead of the whole matrix, saving memory and time
  col_names <- colnames(read_excel(tpm_file, sheet = gse, n_max = 1))
  
  # drop the first column "Gene_ID" (or similar); the rest are the samples (SRR/GSM) used to build the networks
  actual_samples <- col_names[-1] 
  
  data.frame(
    Dataset = gse,
    Sample_Count = length(actual_samples),
    Used_GSM_IDs = paste(actual_samples, collapse = ", "),
    stringsAsFactors = FALSE
  )
})


# =========================================================================
# Part 2: restore the GEO download code (Sequencing_Platform etc.)
# =========================================================================
message("Fetching GEO metadata from NCBI (106 datasets; this takes a few minutes)...")
geo_fetch_list <- map_dfr(dataset_names, function(gse) {
  message("  Fetching metadata for: ", gse)
  
  # [key]: GSEMatrix = FALSE downloads only the text records, not the multi-GB expression matrices
  geo_meta <- tryCatch(getGEO(gse, GSEMatrix = FALSE), error = function(e) NULL)
  
  if (is.null(geo_meta)) {
    return(data.frame(Dataset = gse, Sequencing_Platform = NA, stringsAsFactors = FALSE))
  }
  
  header <- Meta(geo_meta)
  
  # extract the sequencing platform (e.g. GPL11154, Illumina HiSeq); several platforms are joined with commas
  platforms <- ifelse(is.null(header$platform_id), NA, paste(header$platform_id, collapse = ", "))
  
  # note: add summary or title here if needed
  # summary_text <- paste(header$summary, collapse = " ")
  # pmid <- paste(header$pubmed_id, collapse = ", ")
  
  data.frame(
    Dataset = gse,
    Sequencing_Platform = platforms, # new columns required by NAR
    stringsAsFactors = FALSE
  )
})


# =========================================================================
# Part 3: merge with the existing NLP and Clade tables
# =========================================================================
# 1. Read the existing NLP and curated information table
original_gse_data <- read_excel("/Users/jiangzhenbo/Desktop/Rwork/test/GSE_info.xlsx")

# 2. Get the Clade groups from the heatmap (original logic)
data_order <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Heatmap_AutoCluster_Qc_FDR0.05_TOP0.05.RDS")
pdf(NULL) 
ht_drawn <- draw(data_order) 
dev.off() 

r_order_list <- row_order(ht_drawn)
original_rownames <- rownames(data_order@matrix)

dataset_clade_info <- map_dfr(seq_along(r_order_list), ~ data.frame(
  Dataset = original_rownames[r_order_list[[.x]]],
  Clade = paste0("Clade_", .x),
  stringsAsFactors = FALSE
))

# 3. Left join: Table 2 keeps its structure and gets the new data
final_table2 <- dataset_clade_info %>%
  left_join(sample_info_list, by = "Dataset") %>%    # add the exact samples and counts
  left_join(geo_fetch_list, by = "Dataset") %>%      # add the sequencing platform
  left_join(original_gse_data, by = "Dataset") %>%   # keep all NLP and other information
  # reorder columns so the columns NAR asks for come first
  select(
    Dataset, Clade, Sample_Count, Sequencing_Platform, Used_GSM_IDs,
    everything() # all other original columns (summary, NLP terms, etc.) follow
  )

# 4. Write the final table
output_path <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/paper_figures/Table2_GSE_info_sorted_NAR_Ready.xlsx"
write_xlsx(final_table2, path = output_path)

message(">>> Table 2 in NAR format generated. Path: ", output_path)