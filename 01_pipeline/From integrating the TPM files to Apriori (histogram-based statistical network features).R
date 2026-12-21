################################################################################
#####################################################Combine all TPM files and do the initial preprocessing
################################################################################
#############this part needs to be adapted
cutoff  <- 5
Species <- "Escherichia_coli"
path <- paste0("/lustre/home/users/exr/ncbi/public/sra/", Species)
setwd(path)

folder_paths <- list.dirs(path, recursive = FALSE)
folder_paths <- folder_paths[grep("^GSE", basename(folder_paths))]
folder_names <- basename(folder_paths)

library(readxl)
library(openxlsx)
wb <- createWorkbook()

# create the data frame
final_table <- data.frame(
  dataname = character(),
  gene_count = integer(),
  sample_count = integer(),
  shared_columns = integer()
)

# store the column names of all data frames
column_names_list <- list()

for (variable in 1:length(folder_names)) {
  current_path <- paste(folder_paths[variable], "/TPM.txt", sep = "")
  
  if (!file.exists(current_path)) {
    next  # file does not exist; go to the next iteration
  }
  
  TPM <- read.table(current_path, header = TRUE, sep = "\t", row.names = 1)
  
  filtered_TPM <- TPM[rowSums(TPM >= cutoff) >= 1, ]
  filtered_TPM <- filtered_TPM[, colSums(filtered_TPM > 0) > 1000]
  
  if (ncol(filtered_TPM) < 15) {
    next
  }
  
  # record the column names of the current sheet
  column_names_list[[folder_names[variable]]] <- colnames(filtered_TPM)
  
  # add the data to Excel
  addWorksheet(wb, sheetName = folder_names[variable])
  writeData(wb, sheet = folder_names[variable], filtered_TPM, startCol = 1, startRow = 1, colNames = TRUE, rowNames = TRUE)
  
  # counts
  dataname <- folder_names[variable]
  gene_count <- nrow(filtered_TPM)
  sample_count <- ncol(filtered_TPM)
  
  # create the data frame
  summary_table <- data.frame(
    dataname = dataname,
    gene_count = gene_count,
    sample_count = sample_count,
    shared_columns = 0  # placeholder
  )
  
  final_table <- rbind(final_table, summary_table)
}

# count duplicated column names
all_column_names <- unlist(column_names_list)
column_freq <- table(all_column_names)  # count how often each column name occurs

# compute shared_columns for each data frame
for (i in seq_along(final_table$dataname)) {
  dataset_name <- final_table$dataname[i]
  if (dataset_name %in% names(column_names_list)) {
    dataset_columns <- column_names_list[[dataset_name]]
    final_table$shared_columns[i] <- sum(column_freq[dataset_columns] > 1)  # count how often the current data frame's column names occur in the other data frames
  }
}
# save the statistics
saveRDS(final_table, paste0("New_pangenome_", Species, "_dataSizeStatistics.RDS"))
# write to Excel
existing_excel_path <- paste0("New_pangenome_", Species, "_TPM", cutoff, ".xlsx")
file.remove(existing_excel_path)
saveWorkbook(wb, existing_excel_path, overwrite = TRUE)

#####remove redundant suffixes from sheet names
# read the Excel file
file_path <- "New_pangenome_Escherichia_coli_TPM5.xlsx"
wb <- loadWorkbook(file_path)
# get all sheet names
sheets <- names(wb)
# only change sheets whose name contains `_`
modified_sheets <- sheets[grepl("_", sheets)]
base_names <- sub("_.*", "", modified_sheets)
# make sure new names are unique
existing_names <- setdiff(sheets, modified_sheets)  # existing sheet names that stay unchanged
all_names <- c(existing_names, base_names)  # merge first
unique_names <- make.unique(all_names, sep = "_")  # generate unique names
unique_names <- unique_names[(length(existing_names) + 1):length(unique_names)]  # take the changed part
# make sure unique_names is correct
print(data.frame(modified_sheets, unique_names))
# rename the sheets
for (i in seq_along(modified_sheets)) {
  renameWorksheet(wb, modified_sheets[i], unique_names[i])
}
# save the Excel file
saveWorkbook(wb, file_path, overwrite = TRUE)
######   ######   ############   ######   ######





######################Build the Apriori input ######
###################First run AP clustering.
q_value = 0.5
library(cluster)
library(apcluster)
library(tidyr)
library(readxl)
library(openxlsx)
library(readr)
library(tibble)
library(dplyr)
setwd("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/")
filenames <- "New_pangenome_Escherichia_coli_TPM5.xlsx"
sheet_names <- excel_sheets(filenames)

# Create a function for parallel processing
for (number in 1:length(sheet_names)) {
  mat <- read_excel(filenames, sheet = sheet_names[number]) %>%
    mutate(GENE_names = ...1 %>% sub("^[^&]*&", "", .) %>% sub("^[^&]*&", "", .)) %>%
    column_to_rownames("GENE_names") %>%
    select(-...1) %>%
    as.matrix()
  
  # Pearson correlation
  cor_res <- Hmisc::rcorr(t(mat), type = "pearson")
  cor_mat <- as.matrix(cor_res$r)
  p_raw <- cor_res$P
  
  # FDR-correct the p-values
  p_vec <- p_raw[upper.tri(p_raw)]
  p_adj_vec <- p.adjust(p_vec, method = "BH")
  
  # rebuild the symmetric matrix of adjusted p-values
  p_adj_mat <- matrix(NA, nrow = nrow(p_raw), ncol = ncol(p_raw),
                      dimnames = dimnames(p_raw))
  p_adj_mat[upper.tri(p_adj_mat)] <- p_adj_vec
  p_adj_mat[lower.tri(p_adj_mat)] <- t(p_adj_mat)[lower.tri(p_adj_mat)]
  diag(p_adj_mat) <- 0
  
  # filter: keep correlations with FDR < 0.05, set the rest to 0
  cor_mat[p_adj_mat >= 0.05] <- 0
  diag(cor_mat) <- 1  # diagonal set to 1 (self-correlation)
  
  # Affinity Propagation clustering
  apres_p100 <- apcluster(cor_mat, q = q_value)
  apres_p100@sim <- cor_mat  # keep the similarity matrix
  rawcluster <- labels(apres_p100, type = "exemplars")
  rcTransform <- labels(apres_p100, type = "enum")
  
  # collect the clustering result
  clusterdata <- as.data.frame(rcTransform)
  colnames(clusterdata) <- "cluster"
  clusterdata$batch <- sheet_names[number]
  clusterdata <- unite(clusterdata, "batch_cluster", batch, cluster)
  clusterdata$ID <- rownames(cor_mat)
  rownames(clusterdata) <- clusterdata$ID
  
  # Save the results
  RESULT <- paste0("./APcluster_info/", sheet_names[number], "_q=", q_value, ".txt")
  write.table(clusterdata, RESULT, quote = FALSE, sep = "\t", row.names = FALSE)
}
#combine all datasets
setwd("./APcluster_info/")
path <- paste("_q=",q_value,".txt",sep = "")
file_names <- list.files(pattern = path)
AP_info <- read.table(file_names[1],header = T,sep = "\t")
for (variable in 2:length(file_names)) {
  candidate_data <- read.table(file_names[variable],header = T,sep = "\t")
  AP_info <- rbind(AP_info,candidate_data)
} 
length(unique(AP_info$batch_cluster))
path1 <- paste("./AP_info_all_",q_value,".txt",sep = "")
AP_info$ID <-  paste0("Ec_",AP_info$ID)
write.table(AP_info,path1,sep = "\t",row.names = F,quote = F)
#################



#####################Itemset mining
######### setup
setwd("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/APcluster_info")
library(arules)
library(foreach)
library(doParallel)
library(stringr)
library(data.table)
library(dplyr)
library(tidyr)
library(purrr)
Species = c("Escherichia_coli")
cutoff = 0.5
inputfile = "PCC"
corenet_cutoff = 15
path1 <- paste("./AP_info_all_0.5.txt")
groceries <- read.transactions(path1, format="single", sep="\t",header = T,cols=c("batch_cluster", "ID"))
groceries_filter_Items <- groceries[, itemFrequency(groceries, type = "absolute") >= corenet_cutoff]
txn_size <- size(groceries_filter_Items)
groceries_final <-  groceries_filter_Items[txn_size > 1]
######### setup

#########pairwise itemsets only #########
# eclat parameters; run eclat
support_threshold <- 1 / dim(groceries@itemsetInfo)[1]
grocery_rules <- eclat(data = groceries,
                       parameter = list(support = support_threshold,
                                        minlen = 2,
                                        maxlen = 2))
# convert the result to a data frame

# process with data.table and save the result
resultapriori <- as.data.table(as(grocery_rules, "data.frame"))
resultapriori[, gene_count := str_count(items, ",") + 1]
resultapriori[, items := gsub("\\{|\\}", "", items)]
resultapriori <- resultapriori[, .(items, count, gene_count)]
names(resultapriori) <- c("Itemsets", "Universality", "Gene_count")
resultapriori  <- as.data.frame(resultapriori)

resultapriori_final <- resultapriori %>%
  mutate(Itemsets = str_remove_all(Itemsets, "Ec_"))%>%    # remove "EC_"
  separate(Itemsets, into = c("gene1", "gene2"), sep = ",", convert = TRUE) %>%  # split into two columns and convert to numbers
  mutate(Itemsets = pmap_chr(list(gene1, gene2), ~ paste(sort(c(..1, ..2)), collapse = ","))) %>%  # sort and merge 
  dplyr::select(Itemsets, Universality,Gene_count)%>%
mutate(Itemsets = str_replace_all(Itemsets, "\\b(\\w+)\\b", "Ec_\\1"))  # add "EC_"

path_normal <-  paste("../../",Species[1],"_2items_AP",cutoff,inputfile,"_Uall.RDS",sep = "")
saveRDS(resultapriori_final, path_normal)
#########pairwise itemsets only #########




#########closed itemsets (multi-core version)
###threshold for closed itemsets:
support_threshold <- corenet_cutoff / dim(groceries@itemsetInfo)[1]

message(">>> [1/4] Running Eclat with tidLists (time depends on data size)...")
grocery_rules <- eclat(data = groceries_final,
                       parameter = list(support = support_threshold,
                                        minlen = 2,
                                        maxlen = 100,
                                        target = "closed frequent itemsets",
                                        tidLists = TRUE),
                       control = list(verbose = FALSE)) 

message(">>> [2/4] Extracting and converting the tidLists...")
tids <- tidLists(grocery_rules)           
tids_list <- as(tids, "list")             

# ==============================================================================
# speed-up: parallel string concatenation (Mac/Linux only)
# ==============================================================================
message(">>> [3/4] Joining strings in parallel...")
library(parallel)
# detect the number of CPU cores; keep 1 for the system, use the rest
no_cores <- detectCores() - 1 

# mclapply replaces vapply (N times faster, N = number of cores)
tids_strings <- unlist(mclapply(tids_list, function(x) paste(x, collapse = ";"), mc.cores = no_cores))

# ==============================================================================
# speed-up: modify data.table in place
# ==============================================================================
message(">>> [4/4] Cleaning with data.table and stringi...")
library(stringi)

# convert to data.table
resultapriori <- as.data.table(as(grocery_rules, "data.frame"))

# fast assignment (no memory copy)
resultapriori[, Dataset_List := tids_strings]

# stri_ functions for replacement and counting (much faster than gsub)
resultapriori[, items := stri_replace_all_fixed(items, c("{", "}"), "", vectorize_all = FALSE)] 
resultapriori[, gene_count := stri_count_fixed(items, ",") + 1]

# extract and rename the columns
resultapriori <- resultapriori[, .(Itemsets = items, 
                                   Universality = count, 
                                   Gene_count = gene_count, 
                                   Dataset_List)] 

output_path <- sprintf("../../%s_closed_U%s.RDS", Species[1], corenet_cutoff)
saveRDS(resultapriori, file = output_path) 
message(paste0("[+] Done. Results saved to:\n    ", output_path))
#########closed itemsets




#########maximal itemsets
support_threshold <- corenet_cutoff / dim(groceries@itemsetInfo)[1]

grocery_rules <- eclat(data = groceries,
                       parameter = list(support = support_threshold,
                                        minlen = 2,
                                        maxlen = 100,
                                        target = "maximally frequent itemsets"),
control = list(verbose = FALSE)) # less output, faster

# convert the result to a data frame
# process with data.table and save the result

resultapriori <- as.data.table(as(grocery_rules, "data.frame"))
resultapriori[, gene_count := str_count(items, ",") + 1]
resultapriori[, items := gsub("\\{|\\}", "", items)]
resultapriori <- resultapriori[, .(items, count, gene_count)]
names(resultapriori) <- c("Itemsets", "Universality", "Gene_count")
resultapriori  <- as.data.frame(resultapriori)
path_normal <-  paste("../../",Species[1],"_maximal_U",corenet_cutoff,".RDS",sep = "")
saveRDS(resultapriori, path_normal)




########Pairwise edge and node counts across U ########
library(ggplot2)
library(dplyr)
library(stringr)
library(tidyr)

df  <- readRDS( "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Escherichia_coli_2items_AP0.5PCC_Uall.RDS")

final_df <- data.frame(Universality = integer(),
                       n_pairs = integer(),
                       n_genes = integer())


for (i in unique(sort(df$Universality))) {
  current_data <- df %>% filter(Universality >= i)
  current_statistics_df <- data.frame(Universality = paste0("≥",i),
                                      n_pairs = dim(current_data)[1],
                                      n_genes = current_data %>% separate_rows(Itemsets, sep = ",") %>% pull(Itemsets) %>% unique() %>% length())
  
  final_df <- rbind(final_df, current_statistics_df)
}

final_df$propotion_genes <- paste0(round( final_df$n_genes / final_df$n_genes[1],4) *100,"%")
final_df$propotion_pairs <- paste0(round( final_df$n_pairs / final_df$n_pairs[1],4) *100,"%")

write.csv(final_df,"pairwise_edge_node_statistics.csv",row.names = F)

library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(patchwork)

# ==== data preprocessing ====
final_df <- final_df %>%
  mutate(
    Universality_num = as.numeric(str_remove(Universality, "≥")),
    propotion_genes_num = as.numeric(str_remove(propotion_genes, "%")),
    propotion_pairs_num = as.numeric(str_remove(propotion_pairs, "%"))
  ) %>%
  select(Universality_num, propotion_genes_num, propotion_pairs_num)

# keep only the "Pairs" data
pair_df <- final_df %>%
  select(Universality_num, propotion_pairs_num) %>%
  rename(Percentage = propotion_pairs_num)

# keep only the "Genes" data
gene_df <- final_df %>%
  select(Universality_num, propotion_genes_num) %>%
  rename(Percentage = propotion_genes_num)

# ==== left panel (nodes / genes, no axis break) ====
p_nodes <- ggplot(gene_df, aes(x = Universality_num, y = Percentage)) +
  geom_line(color = "#1f78b4", size = 1.1) +
  geom_point(color = "#1f78b4", size = 2) +
  scale_x_continuous(breaks = seq(0, max(gene_df$Universality_num), by = 5)) +
  labs(x = "Universality threshold (≥U)",
       y = "Percentage of genes (%)",
       title = "Nodes (Genes)") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 14, face = "bold")
  )

# ==== upper part (pairs, 100–50%) ====
p_top <- ggplot(pair_df, aes(x = Universality_num, y = Percentage)) +
  geom_line(color = "#e31a1c", size = 1.1) +
  geom_point(color = "#e31a1c", size = 2) +
  coord_cartesian(ylim = c(50, 100)) +
  scale_x_continuous(breaks = seq(0, max(pair_df$Universality_num), by = 5)) +
  theme_minimal(base_size = 14) +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  ) +
  labs(y = "", title = "Edges (Gene pairs)") +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 14, face = "bold")
  )

# ==== lower part (pairs, 0–1%) ====
p_bottom <- ggplot(pair_df, aes(x = Universality_num, y = Percentage)) +
  geom_line(color = "#e31a1c", size = 1.1) +
  geom_point(color = "#e31a1c", size = 2) +
  coord_cartesian(ylim = c(0, 3)) +
  scale_x_continuous(breaks = seq(0, max(pair_df$Universality_num), by = 5)) +
  theme_minimal(base_size = 14) +
  labs(x = "Universality threshold (≥U)", y = "")

# ==== join the right panel (broken axis, upper and lower) ====
p_pairs <- p_top / p_bottom + plot_layout(heights = c(1, 3))

# ==== final left-right join (left: nodes; right: pairs) ====
final_plot <- p_nodes | p_pairs +
  plot_layout(widths = c(1, 1.5))  # width ratio of the two panels

final_plot

########Pairwise edge and node counts across U ########

####Count edges, nodes, AP clusters and samples per dataset ####
library(dplyr)
library(cluster)
library(apcluster)
library(tidyr)
library(readxl)
library(openxlsx)
library(readr)
library(tibble)
setwd("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/")
filenames <- "New_pangenome_Escherichia_coli_TPM5.xlsx"
sheet_names <- excel_sheets(filenames)

# Create a function for parallel processing
data_statistics <- data.frame(
  data_name = character(),
  edge_number = integer(),
  edge_number_positive = integer(),
  edge_number_negative =  integer(),
  minimal_PCC_abs_correlation = numeric()
)
data_c_df_final <- data.frame()

for (number in 1:length(sheet_names)) {
  mat <- read_excel(filenames, sheet = sheet_names[number]) %>%
    mutate(GENE_names = ...1 %>% sub("^[^&]*&", "", .) %>% sub("^[^&]*&", "", .)) %>%
    column_to_rownames("GENE_names") %>%
    select(-...1) %>%
    as.matrix()
  
  # Pearson correlation
  cor_res <- Hmisc::rcorr(t(mat), type = "pearson")
  cor_mat <- as.matrix(cor_res$r)
  p_raw <- cor_res$P
  
  # FDR-correct the p-values
  p_vec <- p_raw[upper.tri(p_raw)]
  p_adj_vec <- p.adjust(p_vec, method = "BH")
  
  # rebuild the symmetric matrix of adjusted p-values
  p_adj_mat <- matrix(NA, nrow = nrow(p_raw), ncol = ncol(p_raw),
                      dimnames = dimnames(p_raw))
  p_adj_mat[upper.tri(p_adj_mat)] <- p_adj_vec
  p_adj_mat[lower.tri(p_adj_mat)] <- t(p_adj_mat)[lower.tri(p_adj_mat)]
  diag(p_adj_mat) <- 0
  
  # filter: keep correlations with FDR < 0.05, set the rest to 0
  cor_mat[p_adj_mat >= 0.05] <- 0
  diag(cor_mat) <- 1  # diagonal set to 1 (self-correlation)
  
  data_c_df <- as.data.frame(as.table(cor_mat)) %>%
    setNames(c("Gene1", "Gene2", "Correlation")) %>%
    filter(Correlation != 0,
           Gene1 != Gene2)
  data_c_df_save <- data_c_df %>% select(Correlation)
  data_c_df_final <- rbind(data_c_df_final,data_c_df_save)
  
  
  current_data <- data.frame(
    data_name = sheet_names[number],
    edge_number = dim(data_c_df)[1],
    gene_number =  length(unique(c(data_c_df$Gene1, data_c_df$Gene2))),
    edge_number_positive = sum(data_c_df$Correlation > 0),
    edge_number_negative = sum(data_c_df$Correlation < 0),
    minimal_PCC_abs_correlation = abs(data_c_df$Correlation[which.min(abs(data_c_df$Correlation))])
  )
  data_statistics <- rbind(data_statistics,current_data)
}
saveRDS(data_statistics,"data_statistics.RDS")
saveRDS(data_c_df_final,"data_c_df_final.RDS")

#change folder settings
setwd("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/")
data_statistics <- readRDS("data_statistics.RDS")
data_c_df_final <-  readRDS("data_c_df_final.RDS")
#read and combine the number of AP clusters of each dataset
AP_count <- read.table("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/APcluster_info/AP_info_all_0.5.txt", header = TRUE, sep = "\t") %>%
  mutate(data = str_remove(batch_cluster, "_.*")) %>%
  select(-ID) %>%
  distinct() %>%
  count(data, name = "AP_cluster_count") %>%
  rename(data_name = data)


# read and combine the number of samples of each dataset
sample_count <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/New_pangenome_Escherichia_coli_dataSizeStatistics.RDS") %>%
  select(dataname, sample_count) %>%
  mutate(dataname = str_remove(dataname, "_.*")) %>%
  rename(data_name = dataname) %>%
  left_join(data_statistics,by = "data_name" ) %>%
  left_join(AP_count, "data_name")

saveRDS(sample_count,"/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/PCC_statistics.RDS")




#######Plot ##############
# custom order
library(ggplot2)
sample_count <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/PCC_statistics.RDS") %>%
 select(gene_number,edge_number,sample_count,AP_cluster_count)
# convert to long format and set factor order
metric_order <- c("sample_count","gene_number", "edge_number",  "AP_cluster_count")

metric_labels <- c("Sample Count","Gene Number", "Edge Number",  "AP cluster number")

data_long <- sample_count %>%
  pivot_longer(
    cols = all_of(metric_order),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(metric = factor(metric, levels = metric_order, labels = metric_labels))


# plot
ggplot(data_long, aes(x = value)) +
  geom_histogram(bins = 15, fill = "#4C9F70", color = "white") +
  facet_wrap(~ metric, scales = "free", ncol = 2) +
  labs(x = "Value Range", y = "Number of Networks") +
  theme_minimal(base_size = 14)
####Count edges, nodes, AP clusters and samples per dataset ####

####Distribution of PCCs over all datasets ####
data_c_df_final  <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/data_c_df_final.RDS")
sample_count <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/PCC_statistics.RDS")
library(tidyverse)
# build long-format data
plot_data <- tibble(
  value = c(data_c_df_final$Correlation, sample_count$minimal_PCC_abs_correlation),
  metric = c(
    rep("Correlation", length(data_c_df_final$Correlation)),
    rep("Minimal PCC (abs)", length(sample_count$minimal_PCC_abs_correlation))
  )
)

# plot
ggplot(plot_data, aes(x = value)) +
  geom_histogram(bins = 15, fill = "#4C9F70", color = "white") +
  facet_wrap(~ metric, scales = "free", ncol = 2) +
  labs(x = "Value Range", y = "Number of Networks") +
  theme_minimal(base_size = 14)
####Distribution of PCCs over all datasets ####

####additional statistics #######
table(plot_data$metric)

#Correlation Minimal PCC (abs) 
#832037914               106 
 positive_count <- sum(plot_data$value > 0)
negative_count <- sum(plot_data$value < 0)

 # compute proportions
 total_count <- positive_count + negative_count
 positive_ratio <- positive_count / total_count
negative_ratio <- negative_count / total_count

 # print results
cat("positive share:", round(positive_ratio, 3), "\n")
#positive share: 0.86 
cat("negative share:", round(negative_ratio, 3), "\n")
#negative share: 0.14 
####additional statistics #######





######################Venn diagram comparing the edges of the new and old methods ######
library(cluster)
library(apcluster)
library(tidyr)
library(readxl)
library(openxlsx)
library(readr)
library(tibble)
library(dplyr)
setwd("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/")
filenames <- "New_pangenome_Escherichia_coli_TPM5.xlsx"
sheet_names <- excel_sheets(filenames)
final_old001_method_gene_pair <- data_frame()
final_old005_method_gene_pair <- data_frame()
final_new_method_gene_pair <- data_frame()

# extract and save all FDR-significant edges
for (number in 1:length(sheet_names)) {
  mat <- read_excel(filenames, sheet = sheet_names[number]) %>%
    mutate(GENE_names = ...1 %>% sub("^[^&]*&", "", .) %>% sub("^[^&]*&", "", .)) %>%
    column_to_rownames("GENE_names") %>%
    select(-...1) %>%
    as.matrix()
  
  # Pearson correlation
  cor_res <- Hmisc::rcorr(t(mat), type = "pearson")
  cor_mat <- as.matrix(cor_res$r)
  p_raw <- cor_res$P
  
  # FDR-correct the p-values
  p_vec <- p_raw[upper.tri(p_raw)]
  p_adj_vec <- p.adjust(p_vec, method = "BH")
  
  # rebuild the matrix of adjusted p-values
  p_adj_mat <- matrix(NA, nrow = nrow(p_raw), ncol = ncol(p_raw))
  rownames(p_adj_mat) <- rownames(p_raw)
  colnames(p_adj_mat) <- colnames(p_raw)
  p_adj_mat[upper.tri(p_adj_mat)] <- p_adj_vec
  p_adj_mat[lower.tri(p_adj_mat)] <- t(p_adj_mat)[lower.tri(p_adj_mat)]
  diag(p_adj_mat) <- 0  # optional: set to 0 or NA
  
  # extract gene pairs, correlations and adjusted p-values as three columns
  gene_names <- rownames(cor_mat)
  combn_index <- which(upper.tri(cor_mat), arr.ind = TRUE)
  
  genepair_df <- data.frame(
    Genepair = paste(pmin(as.numeric(gene_names[combn_index[, 1]]), as.numeric(gene_names[combn_index[, 2]])),
                     pmax(as.numeric(gene_names[combn_index[, 1]]), as.numeric(gene_names[combn_index[, 2]])),
                     sep = ","),
    Correlation = cor_mat[upper.tri(cor_mat)],
    FDR = p_adj_mat[upper.tri(p_adj_mat)],
    dataset = sheet_names[number]
  ) %>%
    unique()
  
  saveRDS(genepair_df,paste0("./correlation/",sheet_names[number],"_all_gene_pairs.RDS"))
  
  
  #gene pairs in the top 1% of correlations (old method)
  top1_percent_threshold <- quantile(genepair_df$Correlation, probs = 0.99, na.rm = TRUE)
  current_old001_method_gene_pair <- genepair_df %>%
    filter(Correlation >= top1_percent_threshold) %>%
    select(Genepair)
  final_old001_method_gene_pair <- final_old001_method_gene_pair %>%
    bind_rows(current_old001_method_gene_pair) 
  
  #gene pairs in the top 5% of correlations (old method)
  top5_percent_threshold <- quantile(genepair_df$Correlation, probs = 0.95, na.rm = TRUE)
  current_old005_method_gene_pair <- genepair_df %>%
    filter(Correlation >= top5_percent_threshold) %>%
    select(Genepair)
  final_old005_method_gene_pair <- final_old005_method_gene_pair %>%
    bind_rows(current_old005_method_gene_pair) 
  
  #significant gene pairs (new method)
  current_new_method_gene_pair <- genepair_df %>%
    filter(FDR < 0.05)%>%
    select(Genepair)
  final_new_method_gene_pair <- final_new_method_gene_pair %>%
    bind_rows(current_new_method_gene_pair) 
}

final_old005_method_gene_pair_U <- final_old005_method_gene_pair %>%
  count(Genepair, name = "Universality")
saveRDS(final_old005_method_gene_pair_U,"final_old005_method_gene_pair_U.RDS")

final_old001_method_gene_pair_U <- final_old001_method_gene_pair %>%
  count(Genepair, name = "Universality")
saveRDS(final_old001_method_gene_pair_U,"final_old001_method_gene_pair_U.RDS")

#plot
library(stringr)
library(dplyr)
final_old005_method_gene_pair <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/final_old005_method_gene_pair_U.RDS")
final_old001_method_gene_pair <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/final_old001_method_gene_pair_U.RDS")
final_new_method_gene_pair <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Escherichia_coli_2items_AP0.5PCC_Uall.RDS") %>%
 rename(Genepair = Itemsets) %>%
mutate(Genepair = str_remove_all(Genepair,"Ec_"))
  
new_pairs <- as.character(na.omit(final_new_method_gene_pair$Genepair))
old001_pairs <- as.character(na.omit(final_old001_method_gene_pair$Genepair))
old005_pairs <- as.character(na.omit(final_old005_method_gene_pair$Genepair))
library(eulerr)

# prepare the data
venn_data <- list(Significant_cor_edge = new_pairs,
                  Top1_percentage_cor_edge = old001_pairs ,
                  Top5_percentage_cor_edge =  old005_pairs)

# build the Euler diagram object
fit <- euler(venn_data)
plot(fit,
     fills = list(fill = c("orange", "lightblue", "navy"), alpha = 0.6),
     quantities = TRUE)
######################Venn diagram comparing the edges of the new and old methods ######


#########create PCC_correlation_all(TPM5_FDR0.05).rds
rds_files <- list.files("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/correlation", 
                        pattern = "\\.RDS$", full.names = TRUE)

library(purrr)  # make sure purrr is loaded
library(dplyr)
library(stringr)
combined_data <- lapply(rds_files, function(f) {
  tryCatch({
    readRDS(f)
  }, error = function(e) {
    message("Cannot read file: ", f)
    return(NULL)
  })
}) %>% purrr::compact() %>% bind_rows() %>%   mutate(Genepair = str_replace_all(Genepair, "\\b(\\w+)\\b", "Ec_\\1"))

saveRDS(combined_data,"PCC_correlation_all(TPM5_FDR0.05).rds")



####################################################################################################################################
############################################Universality of gene edges with the old method ############################################
################################################################################################################################################################################
# Load the required packages
library(dplyr)
library(purrr)

# 1. Set the folder path
folder_path <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/correlation/"

# 2. Get the full paths of all RDS files in the folder
rds_files <- list.files(path = folder_path, pattern = "\\.RDS$", full.names = TRUE)

# 3. Read, filter and merge
message("Reading and filtering significant edges, please wait...")

sig_edges_combined <- map_dfr(rds_files, function(file) {
  # read one RDS file
  df <- readRDS(file)
  
  # filter immediately and drop extra columns to save memory
  df %>%
    filter(FDR < 0.05) %>%   # [key] keep FDR < 0.05
    select(Genepair)         # [key] keep only the Genepair column
})

# 4. Count universality (number of datasets in which each gene pair occurs)
message("Counting universality...")

final_universality_df <- sig_edges_combined %>%
  count(Genepair, name = "Universality") %>%
  arrange(desc(Universality)) # sort by count, highest first

# look at the first rows of the result
head(final_universality_df)

# 5. (optional) Save the final result
# saveRDS(final_universality_df, "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/Gene_Universality_Summary.RDS")

message("All done.")
library(stringr)

# add the Ec_ prefix to each gene ID
final_universality_df <- final_universality_df %>%
  mutate(
    # "(\\d+)" matches any run of digits; "Ec_\\1" puts Ec_ in front of it
    Genepair = str_replace_all(Genepair, "(\\d+)", "Ec_\\1")
  )
saveRDS(final_universality_df, "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/Old_method_pairs_Universality_Summary.RDS")

