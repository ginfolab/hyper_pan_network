# Install and load the GEOquery package
library(GEOquery)
setwd("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli")
# Suppose your GSE list is a vector, for example:
gse_list <- read.table("./GSE_name.txt",header = T,sep = "\t")  # replace this with your list of GSE IDs
gse_list <- gse_list$GSE_ID
# Create an empty data frame to store the GSE information
gse_summary <- data.frame(GSE_ID = character(),
                          Summary = character(),
                          Strain = character(),
                          stringsAsFactors = FALSE)

# Loop over the GSE list and get the information of each GSE
for (gse in gse_list) {
  gse_data <- getGEO(gse, GSEMatrix = TRUE)  # get the GSE data
  
  # Get the metadata of the GSE
  gse_info <- pData(phenoData(gse_data[[1]]))  # get the metadata of the first dataset
  
  # Get the summary (if available)
  summary_info <- ifelse(length(gse_data[[1]]@experimentData@other[["summary"]]) > 0, gse_data[[1]]@experimentData@other[["summary"]], "No summary available")  # check whether a summary exists
  # Get the strain name (usually found in the `characteristics_ch1` column)
  strain_info <- ifelse(length(gse_info$characteristics_ch1) > 0, paste(unique(gse_info$`strain:ch1`), collapse = ", "), "No strain info available")  # check whether strain information exists
  
  # Add the data to the data frame
  gse_summary <- rbind(gse_summary, data.frame(GSE_ID = gse,
                                               Summary = summary_info,
                                               Strain = strain_info,
                                               stringsAsFactors = FALSE))
}

saveRDS(gse_summary,"gse_summary.RDS")


library(GEOquery)

setwd("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli")

# Read the list of GSE IDs
gse_list <- read.table("./GSE_name.txt", header = TRUE, sep = "\t")$GSE_ID

# Initialise the output table
gse_summary <- data.frame(
  GSE_ID = character(),
  Summary = character(),
  Strain = character(),
  Keyword = character(),
  Genotype_info = character(),
  Growth_info = character(),
  stringsAsFactors = FALSE
)

# Keep the GSEs that failed
failed_gse <- c()

# Set a long timeout to avoid dropped connections
options(timeout = 300)

# Loop over the GSE list
for (gse in gse_list) {
  message("Processing: ", gse)
  
  tryCatch({
    gse_data <- getGEO(gse, GSEMatrix = TRUE, destdir = tempdir())  # force download to a temporary folder to avoid cache errors
    
    gse_info <- pData(phenoData(gse_data[[1]]))
    expData <- gse_data[[1]]@experimentData
    
    # Extract the summary
    summary_info <- if (!is.null(expData@other[["summary"]])) {
      expData@other[["summary"]]
    } else {
      "No summary available"
    }
    
    # Extract keywords
    keyword_info <- if (!is.null(expData@other[["overall_design"]])) {
      paste(expData@other[["overall_design"]], collapse = ", ")
    } else {
      "No overall_design available"
    }
    
    # Extract the strain (try several fields)
    strain_info <- "No strain info available"
    if ("strain:ch1" %in% colnames(gse_info)) {
      strain_info <- paste(unique(gse_info$`strain:ch1`), collapse = "; ")
    } else if ("characteristics_ch1" %in% colnames(gse_info)) {
      strain_info <- paste(unique(gse_info$characteristics_ch1), collapse = "; ")
    }
    
    # Extract genotype information
    genotype_info <- "No genotype info"
    if ("genotype:ch1" %in% colnames(gse_info)) {
      genotype_info <- paste(unique(gse_info$`genotype:ch1`), collapse = "; ")
    } else if ("characteristics_ch1" %in% colnames(gse_info)) {
      geno_related <- grep("genotype", gse_info$characteristics_ch1, value = TRUE, ignore.case = TRUE)
      if (length(geno_related) > 0) {
        genotype_info <- paste(unique(geno_related), collapse = "; ")
      }
    }
    
    # Extract growth information
    growth_info <- "No growth info"
    if ("growth:ch1" %in% colnames(gse_info)) {
      growth_info <- paste(unique(gse_info$`growth:ch1`), collapse = "; ")
    } else if ("characteristics_ch1" %in% colnames(gse_info)) {
      grow_related <- grep("growth", gse_info$characteristics_ch1, value = TRUE, ignore.case = TRUE)
      if (length(grow_related) > 0) {
        growth_info <- paste(unique(grow_related), collapse = "; ")
      }
    }
    
    # Append the information to the table
    gse_summary <- rbind(
      gse_summary,
      data.frame(
        GSE_ID = gse,
        Summary = summary_info,
        Strain = strain_info,
        Keyword = keyword_info,
        Genotype_info = genotype_info,
        Growth_info = growth_info,
        stringsAsFactors = FALSE
      )
    )
    
  }, error = function(e) {
    warning("❌ Failed to process ", gse, ": ", conditionMessage(e))
    failed_gse <<- c(failed_gse, gse)  # collect the GSE IDs that failed
  })
}

# Save the results
saveRDS(gse_summary, "gse_summary.RDS")
write.csv(gse_summary, "gse_summary.csv", row.names = FALSE)

# Save the list of failures
if (length(failed_gse) > 0) {
  writeLines(failed_gse, "gse_failed_list.txt")
  message("⚠️ ", length(failed_gse), " GSE downloads failed; listed in gse_failed_list.txt")
} else {
  message("✅ All GSEs processed successfully")
}
