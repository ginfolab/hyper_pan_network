# ==============================================================================
# 0. Load the network-computing packages
# ==============================================================================
library(dplyr)
library(tidyr)
library(stringr)
library(igraph)   
library(purrr)    
# --- [added: parallel-computing packages] ---
library(future)
library(furrr)

FDR_THRESHOLD <- 0.05    # FDR significance threshold
TOP_PROP      <- 0.05  # fraction of the strongest edges to keep (0.05 = 5%)
MIN_NODES     <- 3       # minimum number of unit genes remaining in the network

# ==============================================================================
# 1. Clean and merge the community dictionary (two-track logic)
# ==============================================================================
message(">>> Building the community dictionary from Module_anno...")







Module_anno <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Module_Gene_Region_Annotation.RDS")
module_dict <- split(Module_anno$Gene, Module_anno$Module)

clean_group_anno <- Module_anno %>%
  filter(!is.na(Group) & str_detect(Group, "^Group_"))
group_dict <- split(clean_group_anno$Gene, clean_group_anno$Group)

# 1.3 Merge into the original full dictionary (modules of all sizes)
original_community_list <- c(module_dict, group_dict)

# --- [logic fix 1: extract the original, unfiltered global list of core genes here] ---
global_core_genes <- unique(unlist(original_community_list))
message(paste0(">>> Global list of core genes established: ", length(global_core_genes), " core genes in total."))

# 1.4 [rule]: remove communities with fewer than 5 genes; they are not evaluated as separate units
eval_community_list <- original_community_list[lengths(original_community_list) >= 5]  
message(paste0(">>> Filtering done: ", length(eval_community_list), " communities (Size >= 5) will be evaluated in the 106 datasets."))

# ==============================================================================
# 2. Define the core scanning function (corrected version)
# ==============================================================================
evaluate_communities_in_network <- function(rds_file, comm_list, core_gene_pool) {
  
  net_df <- readRDS(rds_file)
  dataset_name <- net_df$dataset[1]
  
  # --- keep the top 5% strongest edges ---
  significant_edges <- net_df %>% filter(FDR < FDR_THRESHOLD)
  if(nrow(significant_edges) < 10) return(NULL) 
  
  valid_edges <- significant_edges %>%
    arrange(desc(abs(Correlation))) %>%
    slice_head(prop = TOP_PROP)
  
  message(paste0(">>> [", dataset_name, "] significant edges: ", nrow(significant_edges), 
                 " | kept (top ",TOP_PROP," edges: ", nrow(valid_edges)))
  
  # --- build the edge table ---
  edge_list <- valid_edges %>%
    separate(Genepair, into = c("Gene1", "Gene2"), sep = ",") %>%
    mutate(
      Gene1 = paste0("Ec_", Gene1),
      Gene2 = paste0("Ec_", Gene2),
      weight = abs(Correlation)
    ) %>% 
    select(Gene1, Gene2, weight)     
  
  # [key step: create the graph object and compute global measures]
  g <- graph_from_data_frame(edge_list, directed = FALSE)
  total_m <- sum(E(g)$weight)              
  node_strengths_all <- strength(g)          
  
  # --- logic fix 2: use the original list of core genes passed in from outside ---
  valid_all_core_in_net <- intersect(core_gene_pool, V(g)$name)
  
  # build a closed subnetwork containing only core genes
  g_core_only <- induced_subgraph(g, valid_all_core_in_net)
  node_strengths_core_only <- strength(g_core_only)
  # --------------------------------------------------
  
  res_df <- map_dfr(names(comm_list), function(comm_name) {
    
    comm_genes <- comm_list[[comm_name]]
    valid_genes <- intersect(comm_genes, V(g)$name)
    n_nodes <- length(valid_genes)
    
    # at least 3 remaining nodes are needed for the statistic to be meaningful
    if(n_nodes < MIN_NODES) {
      return(data.frame(
        Community = comm_name, Q_c = NA, Density = NA, Mean_PCC = NA,
        Ratio_Internal = NA, Ratio_CrossCore = NA, Ratio_Accessory = NA, 
        Valid_Nodes = n_nodes
      ))
    }
    
    sub_g <- induced_subgraph(g, valid_genes)
    E_c <- sum(E(sub_g)$weight)               
    K_c <- sum(node_strengths_all[valid_genes])   
    Q_c <- (E_c / total_m) - (K_c / (2 * total_m))^2 
    
    density <- ecount(sub_g) / (n_nodes * (n_nodes - 1) / 2)
    mean_pcc <- ifelse(ecount(sub_g) > 0, mean(E(sub_g)$weight), 0)
    
    # --- three-way edge classification ---
    strength_internal <- 2 * E_c 
    strength_all_core <- sum(node_strengths_core_only[valid_genes])
    strength_cross_core <- strength_all_core - strength_internal
    strength_accessory <- K_c - strength_all_core
    
    ratio_internal  <- ifelse(K_c > 0, strength_internal / K_c, 0)
    ratio_crosscore <- ifelse(K_c > 0, strength_cross_core / K_c, 0)
    ratio_accessory <- ifelse(K_c > 0, strength_accessory / K_c, 0)
    
    data.frame(
      Community = comm_name, 
      Q_c = Q_c, 
      Density = density, 
      Mean_PCC = mean_pcc,
      Ratio_Internal = ratio_internal,     
      Ratio_CrossCore = ratio_crosscore,   
      Ratio_Accessory = ratio_accessory,   
      Valid_Nodes = n_nodes
    )
  })
  
  res_df$Dataset <- dataset_name
  return(res_df)
}


# ==============================================================================
# 3. Run over the 106 datasets (multi-core version)
# ==============================================================================
message(">>> Detecting the number of available CPU cores...")

# detect the number of CPU cores and keep 1 core free for the operating system
# with little memory (e.g. 8 GB), set workers = 4
num_cores <- availableCores() - 3 
plan(multisession, workers = num_cores)

message(paste0(">>> Started ", num_cores, " parallel workers; scanning..."))

rds_dir <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/correlation/"
rds_files <- list.files(rds_dir, pattern = "\\.RDS$", full.names = TRUE)

# [main change]: map_dfr replaced by future_map_dfr
# .options = furrr_options(seed = TRUE) keeps random numbers reproducible across workers (no random numbers are used here, but it is good practice)
# set .progress to TRUE to see progress in real time
all_network_results <- future_map_dfr(
  rds_files, 
  function(x) {
    # use the file name as identifier
    current_file <- basename(x)
    
    # run the core function
    res <- evaluate_communities_in_network(x, eval_community_list, global_core_genes)
    
    # [key]: report once each dataset finishes
    # this message is sent back to the main console when each worker finishes
    message(paste0("Done: [", current_file, "] - ", Sys.time()))
    
    return(res)
  },
  .options = furrr_options(seed = TRUE),
  .progress = TRUE  # show the furrr progress bar
)

# reorder the columns
all_network_results <- all_network_results %>%
  select(Dataset, Community, Valid_Nodes, Q_c, Density, Mean_PCC, 
         Ratio_Internal, Ratio_CrossCore, Ratio_Accessory)

message(">>> Scan finished: combined matrix generated.")

# Export the final data table
suffix <- paste0("FDR", gsub("\\.", "", as.character(FDR_THRESHOLD)), 
                 "_Top", gsub("\\.", "", as.character(TOP_PROP)))
# --- build the output file name from the parameters ---
output_base <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/Community_Performance_"
csv_path <- paste0(output_base, suffix, ".csv")
rds_path <- paste0(output_base, suffix, ".RDS")

write.csv(all_network_results, csv_path, row.names = FALSE)
saveRDS(all_network_results, rds_path)
message(paste0(">>> Results saved to: ", output_base))

# close the parallel workers to free memory
plan(sequential)












# ==============================================================================
# Clustered heatmap: Euclidean distance + 0-1 scaling + adaptive colour scale
# ==============================================================================
# --- parameters ---
FDR_THRESHOLD <- 0.05    
TOP_PROP      <- 0.05   
suffix <- paste0("FDR", gsub("\\.", "", as.character(FDR_THRESHOLD)), 
                 "_Top", gsub("\\.", "", as.character(TOP_PROP)))

output_base <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/Community_Performance_"
rds_path <- paste0(output_base, suffix, ".RDS")
#colours of the top modules
ref_color_df <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Module_color_mapping.RDS") %>% 
     dplyr::select(Module, color_mapping) %>%
     filter(str_detect(Module, "^S1_M")) %>% 
     mutate(Module = str_replace(Module, "^S1_M", "Module_"))
# ==============================================================================
# 0. Load the required packages
# ==============================================================================
suppressMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ComplexHeatmap)
  library(circlize)
})

message(">>> 1. Loading data and rebuilding the matrix...")

# read data, filter and convert to a wide matrix
all_network_results <- readRDS(rds_path) %>%
  mutate(Community = str_replace(Community, "^S1_M", "Module_")) %>%
  filter(!str_detect(Community, "Group")) # make sure only valid modules are kept

df_wide <- all_network_results %>%
  select(Dataset, Community, Q_c) %>%
  pivot_wider(names_from = Community, values_from = Q_c)

mat_qc <- as.matrix(df_wide[, -1])

# clean row and column names (remove spaces and brackets)
rownames(mat_qc) <- str_trim(str_remove(df_wide$Dataset, "\\s*\\(.*?\\)"))
colnames(mat_qc) <- str_trim(str_remove(colnames(mat_qc), "\\s*\\(.*?\\)"))

# ==============================================================================
# Clustered heatmap: Spearman correlation + negative values removed + dimensions aligned
# ==============================================================================

# --- 1. Load and reshape the data ---
message(">>> 1. Loading data and rebuilding the matrix...")
all_network_results <- readRDS(rds_path) %>%
  mutate(Community = str_replace(Community, "^S1_M", "Module_")) %>%
  filter(!str_detect(Community, "Group")) 

df_wide <- all_network_results %>%
  select(Dataset, Community, Q_c) %>%
  pivot_wider(names_from = Community, values_from = Q_c)

mat_qc <- as.matrix(df_wide[, -1])
rownames(mat_qc) <- str_trim(str_remove(df_wide$Dataset, "\\s*\\(.*?\\)"))
colnames(mat_qc) <- str_trim(str_remove(colnames(mat_qc), "\\s*\\(.*?\\)"))

# --- 2. Matrix preprocessing: remove negative values and scale ---
message(">>> 2. Removing negative values and scaling to 0-1...")

# [key point]: set negative values to NA first
#mat_qc[mat_qc < 0] <- NA
is_na_idx <- is.na(mat_qc)

# copy of the matrix used for computation (NA set to 0)
mat_for_calc <- mat_qc
mat_for_calc[is_na_idx] <- 0

# global min-max scaling
min_val <- min(mat_for_calc, na.rm = TRUE)
max_val <- max(mat_for_calc, na.rm = TRUE)
mat_scaled <- (mat_for_calc - min_val) / (max_val - min_val)

# copy of the matrix used for plotting (NA restored)
mat_plot_final <- mat_scaled
mat_plot_final[is_na_idx] <- NA

# --- 3. Colour mapping and Region annotation ---
message(">>> 3. Preparing colours and Region annotation...")
colors_11 <- c("#313695", "#4575B4", "#74ADD1", "#ABD9E9", "#E0F3F8", 
               "#FFFFBF", "#FEE090", "#FDAE61", "#F46D43", "#D73027", "#A50026")
valid_vals <- mat_plot_final[!is.na(mat_plot_final)]
dynamic_breaks <- unique(quantile(valid_vals, probs = seq(0, 1, length.out = 11)))
col_fun <- colorRamp2(dynamic_breaks, colorRampPalette(colors_11)(length(dynamic_breaks)))

Module_anno <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Module_Gene_Region_Annotation.RDS")
community_region_map <- Module_anno %>%
  select(Community = Module, Region) %>%
  mutate(Community = str_replace(str_trim(Community), "^S1_M", "Module_"), Region = str_trim(Region)) %>%
  filter(!is.na(Region)) %>% distinct() 

col_regions <- community_region_map$Region[match(colnames(mat_plot_final), community_region_map$Community)]
col_regions[is.na(col_regions)] <- "Other"
region_colors <- c("Region_1" = "#E41A1C", "Region_2" = "#377EB8", "Region_3" = "#4DAF4A", "Region_4" = "#984EA3", "Other" = "grey")

# --- 4. Align dimensions and compute the clustering ---
message(">>> 4. Aligning dimensions and computing the Spearman clustering trees...")
# remove rows and columns with zero standard deviation
row_sds <- apply(mat_scaled, 1, sd)
col_sds <- apply(mat_scaled, 2, sd)
valid_rows <- row_sds > 0
valid_cols <- col_sds > 0

mat_calc_aligned <- mat_scaled[valid_rows, valid_cols]
mat_plot_aligned <- mat_plot_final[valid_rows, valid_cols]

# compute the trees
hc_rows <- hclust(as.dist(1 - cor(t(mat_calc_aligned), method = "spearman")), method = "ward.D2")
hc_cols <- hclust(as.dist(1 - cor(mat_calc_aligned, method = "spearman")), method = "ward.D2")

# ==============================================================================
# 5. Draw the heatmap (variable name corrected)
# ==============================================================================
ht_qc_auto <- Heatmap(
  mat_plot_aligned,        # <--- changed from mat_render to mat_plot_aligned
  name = "Norm Q_c",
  col = col_fun,
  na_col = "#505050",      # NA drawn in dark grey
  
  # filter the top annotation accordingly
  top_annotation = HeatmapAnnotation(
    Region = col_regions[valid_cols], 
    col = list(Region = region_colors),
    annotation_name_side = "left"
  ),
  
  cluster_rows = hc_rows,
  cluster_columns = hc_cols,
  
  # cut the trees automatically
  row_split = 3,           
  column_split = 4,        
  
  row_title = "Cluster %s", 
  column_title = "Group %s",
  row_title_gp = gpar(fontsize = 12, fontface = "bold"),
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  
  row_gap = unit(3, "mm"),
  column_gap = unit(3, "mm"),
  
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_names_gp = gpar(fontsize = 6),
  column_names_gp = gpar(fontsize = 6),
  
  border = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.5), 
  
  heatmap_legend_param = list(
    title = "Norm Q_c",
    title_gp = gpar(fontface = "bold"),
    color_bar = "continuous",
    legend_height = unit(5, "cm")
  )
)

# print the heatmap
draw(ht_qc_auto)





# export to PDF
output_pdf <- paste0("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Heatmap_AutoCluster_Qc_FDR", FDR_THRESHOLD, "_TOP", TOP_PROP, ".pdf")
pdf(output_pdf, width = 20, height = 12)

dev.off()

message(paste0(">>> Done: clustered heatmap exported to:\n", output_pdf))



# ==============================================================================
# Extract the clusters and groups of the heatmap
# ==============================================================================
# 1. Render and get the heatmap object
ht_obj <- draw(ht_qc_auto)

# 2. Extract row groups (Dataset)
r_order_list <- row_order(ht_obj)

df_rows <- data.frame() # initialise first
for(i in seq_along(r_order_list)) {
  indices <- r_order_list[[i]]
  tmp_df <- data.frame(
    Dataset = rownames(mat_render)[indices],
    Row_Cluster = paste0("Cluster_", i),
    stringsAsFactors = FALSE
  )
  df_rows <- rbind(df_rows, tmp_df)
}

# 3. Extract column groups (Community)
c_order_list <- column_order(ht_obj)

df_columns <- data.frame() # initialise first
for(j in seq_along(c_order_list)) {
  indices <- c_order_list[[j]]
  tmp_df <- data.frame(
    Community = colnames(mat_render)[indices],
    Column_Group = paste0("Group_", j),
    stringsAsFactors = FALSE
  )
  df_columns <- rbind(df_columns, tmp_df)
}

Module2region_info <-  df_columns  %>%
  rename(Module = Community,
         Region = Column_Group) %>%
  mutate(Region = str_replace(Region, "Group_", "Region_")) %>%
  
# ==============================================================================
# 4. Check immediately
# ==============================================================================
if(nrow(df_rows) > 0){
  message(">>> Extracted. Number of rows: ", nrow(df_rows))
  print(head(df_rows))
} else {
  # if still empty, mat_render has no row names
  message(">>> Error: row or column names of mat_render are NULL!")
  print(head(rownames(mat_render)))
}

Dataset2cluster_info <- df_rows %>%
  rename(Dataset = Dataset, Clade = Row_Cluster) %>%
  mutate(Clade = str_replace(Clade, "Cluster_", "Clade_"))







