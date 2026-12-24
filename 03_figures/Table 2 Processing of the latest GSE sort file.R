# Table S1 of Additional file 2: the 106 GEO series with clade, samples used, sequencing platform and curated information.
# Load the required packages
library(readxl)
library(writexl)
library(dplyr)
library(purrr)
library(GEOquery) # for fetching data from NCBI

# =========================================================================
# Part 1: extract the exact samples used (Used_GSM_IDs & Sample_Count)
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
# Part 2: GEO metadata (sequencing platform)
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
    Sequencing_Platform = platforms, # sequencing platform
    stringsAsFactors = FALSE
  )
})


# =========================================================================
# Part 3: merge with the existing NLP and Clade tables
# =========================================================================
# 1. Read the existing NLP and curated information table
original_gse_data <- read_excel("/Users/jiangzhenbo/Desktop/Rwork/test/GSE_info.xlsx")

# 2. Dataset clades of Figure 6 (output of Figure6_FigureS11_S13/Figure6.R; columns Dataset, Clade)
dataset_clade_info <- read.delim("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt")

# 3. Left join
final_table2 <- dataset_clade_info %>%
  left_join(sample_info_list, by = "Dataset") %>%    # add the exact samples and counts
  left_join(geo_fetch_list, by = "Dataset") %>%      # add the sequencing platform
  left_join(original_gse_data, by = "Dataset") %>%   # keep all NLP and other information
  # reorder columns
  select(
    Dataset, Clade, Sample_Count, Sequencing_Platform, Used_GSM_IDs,
    everything() # all other original columns (summary, NLP terms, etc.) follow
  )

# 4. Write the final table
output_path <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/paper_figures/TableS1_GSE_info.xlsx"
write_xlsx(final_table2, path = output_path)

message(">>> Table written to: ", output_path)
