# ==============================================================================
# Figure S11, full version: module efficiency heatmap + distribution plots 
# (log min-max scaled density + reversed RdYlGn diverging palette + RStudio preview)
# ==============================================================================

# ==============================================================================
# 0. Load environment
# ==============================================================================
suppressMessages({
  library(readxl); library(dplyr); library(stringr); library(tibble)
  library(readr); library(ComplexHeatmap); library(circlize)
  library(RColorBrewer); library(purrr); library(tidyr)
  library(ggplot2); library(patchwork); library(grid)
})

# ==============================================================================
# 1. Paths and parameters
# ==============================================================================
base_path <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli"
PCC_power <- 1 

s10_rds_input <- file.path(base_path, paste0("PCC/Raw_Weighted_7State_Top5PCT_withModularity_PCC", PCC_power, ".RDS"))
Dataset_Mapping_path <- file.path(base_path, "Dataset_Clade_Mapping.txt")
Module_Mapping_path  <- file.path(base_path, "Module_Region_Mapping.txt")

# ==============================================================================
# 2. Get the original layout (row and column order never changed)
# ==============================================================================
message(">>> 1. Loading the original layout...")

dataset_df <- read_tsv(Dataset_Mapping_path, show_col_types = FALSE)
exact_row_order <- dataset_df$Dataset
original_clade_levels <- unique(dataset_df$Clade) 

# build the mapping of original names
clade_dict_raw <- setNames(dataset_df$Clade, dataset_df$Dataset)

# build a label mapping that changes names but not positions
label_rename_dict <- c("Clade_1" = "Clade_3", "Clade_2" = "Clade_2", "Clade_3" = "Clade_1")

module_df <- read_tsv(Module_Mapping_path, show_col_types = FALSE) %>%
  mutate(Module = str_replace(Module, "^S1_M", "Module_"))
exact_col_order <- module_df$Module
col_subregions <- factor(module_df$SubRegion, levels = unique(module_df$SubRegion))

# ==============================================================================
# 4. Load the efficiency matrix from RDS (log + min-max scaling)
# ==============================================================================
message(">>> 2. Log-compressing and rescaling globally to 0-1...")
raw_data <- readRDS(s10_rds_input)

df_wide <- raw_data %>%
  select(Dataset, Community, Density_Weighted) %>%
  mutate(Community = str_replace(Community, "^S1_M", "Module_")) %>%
  pivot_wider(names_from = Community, values_from = Density_Weighted, values_fill = 0)

mat_raw <- as.matrix(df_wide[, -1])
rownames(mat_raw) <- df_wide$Dataset

# log scaling: ln(x + 1) to compress extreme values, then global normalisation
mat_log <- log1p(mat_raw * 15) 
min_v   <- min(mat_log, na.rm = TRUE)
max_v   <- max(mat_log, na.rm = TRUE)
mat_norm <- (mat_log - min_v) / (max_v - min_v)

# align strictly to the original layout
existing_ds  <- intersect(exact_row_order, rownames(mat_norm))
existing_mod <- intersect(exact_col_order, colnames(mat_norm))
plot_matrix  <- mat_norm[existing_ds, existing_mod]

# set tiny (inactive) values to NA so they show as grey
plot_matrix[plot_matrix < 1e-5] <- NA

# ==============================================================================
# 6. Colours and heatmap 
# ==============================================================================
region_base_colors <- c("Region_1"="#7876B1", "Region_2"="#E18727", "Region_3"="#0072B5", "Region_4"="#35A595")
sub_to_reg_lookup <- module_df %>% select(SubRegion, Region) %>% distinct()
subregion_colors <- setNames(region_base_colors[sub_to_reg_lookup$Region], sub_to_reg_lookup$SubRegion)

top_anno <- HeatmapAnnotation(
  SubRegion = as.character(col_subregions[match(existing_mod, exact_col_order)]),
  col = list(SubRegion = subregion_colors), show_annotation_name = FALSE, simple_anno_size = unit(0.3, "cm")
)

aligned_row_clades_raw <- factor(clade_dict_raw[existing_ds], levels = original_clade_levels)
clade_colors <- setNames(c("#D9A441", "#734C7A", "#3D726D"), original_clade_levels)

left_anno <- rowAnnotation(
  Clade = as.character(aligned_row_clades_raw),
  col = list(Clade = clade_colors), show_annotation_name = FALSE, simple_anno_size = unit(0.3, "cm")
)

# palette transformation
cv_colors <- colorRampPalette(rev(brewer.pal(11, "RdYlGn")))(100)
valid_vals <- plot_matrix[!is.na(plot_matrix)]
cv_breaks <- seq(min(valid_vals), max(valid_vals), length.out = 100)
col_fun <- colorRamp2(cv_breaks, cv_colors)

ht_final <- Heatmap(
  plot_matrix, 
  name = "Efficiency Score\n(Log-Norm Density)", 
  col = col_fun, na_col = "grey10",
  top_annotation = top_anno, left_annotation = left_anno,
  cluster_rows = FALSE, 
  row_split = aligned_row_clades_raw, 
  row_title = label_rename_dict[levels(aligned_row_clades_raw)],
  row_title_rot = 0, row_title_gp = gpar(fontsize = 10, fontface = "bold"),
  cluster_columns = FALSE, column_split = col_subregions[match(existing_mod, exact_col_order)],
  row_gap = unit(2, "mm"), column_gap = unit(2, "mm"),
  
  # change 1: column_names_gp and row_names_gp font size from 6 to 10
  show_column_names = TRUE, column_names_gp = gpar(fontsize = 10), column_names_rot = 45, 
  show_row_names = TRUE, row_names_gp = gpar(fontsize = 10),
  
  column_title_gp = gpar(fontsize = 10, fontface = "bold"), column_title_rot = 45,
  border = TRUE, use_raster = TRUE
)

# ==============================================================================
# 7. Stacked bars of within-clade proportions from the log-scaled data
# ==============================================================================
message(">>> 3. Computing within-clade proportions from the log-scaled data and stacking...")

df_long <- as.data.frame(plot_matrix) %>%
  rownames_to_column(var = "Dataset") %>%
  pivot_longer(cols = -Dataset, names_to = "Module", values_to = "Score")

df_all <- df_long %>%
  mutate(
    Clade_Raw = clade_dict_raw[Dataset],
    Clade_Display = factor(label_rename_dict[Clade_Raw], levels = c("Clade_1", "Clade_2", "Clade_3"))
  )

clade_totals <- df_all %>% 
  group_by(Clade_Display) %>% 
  summarise(Total_Cells = n(), .groups = "drop")

# --- plot A: share of each state within each clade ---
df_na_stacked <- df_all %>% 
  filter(is.na(Score) | Score == 0) %>%
  group_by(Clade_Display) %>%
  summarise(NA_Count = n(), .groups = "drop") %>%
  right_join(clade_totals, by = "Clade_Display") %>%
  mutate(NA_Count = replace_na(NA_Count, 0), Prop_Own_Clade = NA_Count / Total_Cells) 

p_na <- ggplot(df_na_stacked, aes(x = "Inactive", y = Prop_Own_Clade, fill = Clade_Display)) +
  geom_col(position = "stack", color = "grey20", linewidth = 0.3, width = 0.7, alpha = 0.9) +
  scale_fill_manual(values = c("Clade_1"="#3D726D", "Clade_2"="#734C7A", "Clade_3"="#D9A441")) +
  scale_y_continuous(labels = function(x) paste0(round(x * 100), "%"), expand = expansion(mult = c(0, 0.05))) +
  theme_bw() + labs(x = "", y = "Sum of Clade Internal Proportions") +
  theme(axis.text.x = element_text(face = "bold"), legend.position = "none")

# --- plot B: 20 bins, proportion within each clade, then stacked ---
breaks_seq_20 <- seq(0, 1, length.out = 21)

df_valid_binned <- df_all %>% 
  filter(!is.na(Score) & Score > 0) %>%
  mutate(Bin = cut(Score, breaks = breaks_seq_20, include.lowest = TRUE, right = FALSE)) %>%
  group_by(Bin, Clade_Display) %>%
  summarise(Bin_Count = n(), .groups = "drop") %>%
  complete(Bin, Clade_Display, fill = list(Bin_Count = 0)) %>%
  filter(!is.na(Bin)) %>%
  left_join(clade_totals, by = "Clade_Display") %>%
  mutate(
    Prop_Own_Clade = Bin_Count / Total_Cells,
    Bin_Mid = as.numeric(str_extract(Bin, "[0-9.]+")) + 0.025
  )

p_dist <- ggplot(df_valid_binned, aes(x = Bin_Mid, y = Prop_Own_Clade, fill = Clade_Display)) +
  geom_col(position = "stack", color = "grey20", linewidth = 0.2, width = 0.046, alpha = 0.9) +
  scale_fill_manual(values = c("Clade_1"="#3D726D", "Clade_2"="#734C7A", "Clade_3"="#D9A441")) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.1)) +
  scale_y_continuous(labels = function(x) paste0(round(x * 100, 1), "%"), expand = expansion(mult = c(0, 0.05))) +
  theme_bw() + 
  labs(x = "Efficiency Score (Log-Standardized Density) - 20 Bins", 
       y = "Sum of Clade Internal Proportions", fill = "Environmental Clade")

p_bottom <- p_na + p_dist + plot_layout(widths = c(1, 6)) + 
  plot_annotation(title = "Unbiased Clade Profiling: Log-Standardized Density Stacked Across 20 Intervals",
                  theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14)))

# ==============================================================================
# 8. Render twice (RStudio window first, then PDF)
# ==============================================================================

plot_figure_s11 <- function() {
  grid.newpage()
  # change 2: heights ratio from c(3, 1) to c(5, 1), making the bar charts much shorter
  pushViewport(viewport(layout = grid.layout(nrow = 2, ncol = 1, heights = unit(c(5, 1), "null"))))
  
  # upper part: heatmap
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  draw(ht_final, merge_legend = TRUE, newpage = FALSE)
  upViewport()
  
  # lower part: within-clade stacked bars
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(p_bottom, newpage = FALSE)
  upViewport()
}

# --- step 1: show in the RStudio Plots pane ---
message(">>> 4. [RStudio] Drawing the figure; see the Plots pane...")
plot_figure_s11()

# --- step 2: write the local PDF ---
message(">>> 5. [PDF] Writing to the local path...")
output_pdf <- file.path(base_path, paste0("Figure_S11_Ultimate_Landscape_PCC", PCC_power, "_LogNorm_RdYlGn_Style.pdf"))

pdf(output_pdf, width = 20, height = 16)
plot_figure_s11()
dev.off()

message(paste0(">>> [Done] RStudio preview and local PDF are ready.\nPDF saved to:\n ", output_pdf))



# ==============================================================================
# Extract the core density data of Figure S11 with Clade, Region and SubRegion
# ==============================================================================

message(">>> Extracting the density data with full classification information...")

# 1. Input and output paths
base_path <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli"
Dataset_Mapping_path <- file.path(base_path, "Dataset_Clade_Mapping.txt")
Module_Mapping_path  <- file.path(base_path, "Module_Region_Mapping.txt")

output_dir  <- file.path(base_path, "paper图片")
output_file <- file.path(output_dir, "Figure_S11_Density_with_Metadata.csv")

# create the output folder if it does not exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# 2. Load row and column metadata
message(">>> Reading the metadata mapping tables...")
dataset_meta <- read_tsv(Dataset_Mapping_path, show_col_types = FALSE) %>%
  select(Dataset, Clade)

module_meta  <- read_tsv(Module_Mapping_path, show_col_types = FALSE) %>%
  mutate(Module_Clean = str_replace(Module, "^S1_M", "Module_")) %>%
  select(Module_Clean, Region, SubRegion)

# 3. Read the raw RDS density data and attach all labels
message(">>> Merging density values with the metadata...")

# a. Convert the raw matrix to a long table
df_long_raw <- raw_data %>%
  select(Dataset, Community, Density_Weighted) %>%
  mutate(Module_Clean = str_replace(Community, "^S1_M", "Module_")) %>%
  select(-Community)

# b. Join the metadata on both sides
final_density_output <- df_long_raw %>%
  # join the dataset clade (Clade)
  left_join(dataset_meta, by = "Dataset") %>%
  # join the module region (Region & SubRegion)
  left_join(module_meta, by = "Module_Clean") %>%
  # standardise column names and reorder: metadata first, values last
  rename(Module = Module_Clean, Density = Density_Weighted) %>%
  select(Dataset, Clade, Module, Region, SubRegion, Density)

# 4. Write to disk
write_csv(final_density_output, output_file)

# ==============================================================================
# check and confirm
# ==============================================================================
if (file.exists(output_file)) {
  message(">>> [Done] Data with full Clade/Region/SubRegion information exported.")
  message(">>> File saved to:")
  message("    ", output_file)
  
  # print a data summary for checking
  total_records <- nrow(final_density_output)
  unique_ds     <- length(unique(final_density_output$Dataset))
  unique_mod    <- length(unique(final_density_output$Module))
  
  message(paste0(">>> [Summary] Long table with ", total_records, " rows generated."))
  message(paste0("    (covering ", unique_ds, " datasets and ", unique_mod, " core modules)"))
  message(">>> [Columns]: Dataset | Clade | Module | Region | SubRegion | Density")
} else {
  warning(">>> [Error] Could not write the file; check the path or permissions.")
}