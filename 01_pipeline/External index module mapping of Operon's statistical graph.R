# ==============================================================================
# 1. Load packages and set paths
# ==============================================================================
library(igraph)
library(dplyr)
library(tidyverse)
library(stringr)

# base path
base_path <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli"

# ==============================================================================
# 2. Prepare the reference (operons only)
# ==============================================================================
# read the database
Function_term_table_raw <- readRDS(file.path(base_path, "RegulonDB/The latest annotation of RegulonDB genes.RDS"))

# [key change]: keep operons only
Operon_table <- Function_term_table_raw %>%
  filter(Type == "Operon")

# ==============================================================================
# 3. Read the network data once (outside the loop, much faster)
# ==============================================================================
# read the raw edge list

Single_edge_001_clean <- readRDS(file.path(base_path, "PCC/final_old001_method_gene_pair_U_clean.RDS"))
Single_edge_005_clean <- readRDS(file.path(base_path, "PCC/final_old005_method_gene_pair_U_clean.RDS"))
Hyper_edge_clean <- readRDS(file.path(base_path, "PCC/final_Hyper_edge_U_clean.RDS"))



# ==============================================================================
# 4. Define the common computation function
# ==============================================================================
calculate_module_scores <- function(edge_data, network_name, u_val, reference_table) {
  
  # 1. Build the graph and cluster
  g <- graph_from_data_frame(edge_data, directed = FALSE)
  if (ecount(g) == 0) return(data.frame())
  
  E(g)$Weight_s <- E(g)$Universality^2
  clusters <- cluster_louvain(g, resolution = 1, weights = E(g)$Weight_s)
  
  # 2. Collect module information
  module_df <- data.frame(id = clusters$names, membership = clusters$memberships[1,]) %>%
    mutate(module_info = paste0("Module_", membership)) %>%
    group_by(module_info) %>%
    summarise(Genes = paste(id, collapse = ", "), .groups = "drop") %>%
    mutate(Module_size = str_count(Genes, ",") + 1)
  
  # 3. Match against the reference (operons)
  matched_df <- expand_grid(module_df, reference_table) %>%
    mutate(
      overlap_genes = map2_chr(
        str_split(Genes, ", "),
        str_split(Term_clustid, ", "),
        ~ intersect(.x, .y) %>% paste(collapse = ", ")
      )
    ) %>%
    filter(overlap_genes != "") %>% 
    mutate(overlap_genes_count = str_count(overlap_genes, ",") + 1) %>%
    mutate(
      Precision = overlap_genes_count / Module_size,
      Recall    = overlap_genes_count / Term_size,
      F_score   = if_else(Precision + Recall == 0, 0, 2 * Precision * Recall / (Precision + Recall))
    ) %>%
    # filter: keep F_score >= 0.5
    filter(F_score >= 0.5) %>%
    select(module_info, Function_term, Precision, Recall, F_score, Module_size, Term_size) %>%
    mutate(
      Network = network_name,
      Universality_cutoff = u_val
    )
  
  return(matched_df)
}

# ==============================================================================
# 5. Main loop (universality loop)
# ==============================================================================
start_U = 5
end_U = 70
results_list <- list()

message("Starting the loop...")
pb <- txtProgressBar(min = start_U, max = end_U, style = 3)

for (U_cut in start_U:end_U) {
  
  # --- 1. Top_0.01 (formerly S1) ---
  current_edge_s1 <- Single_edge_001_clean %>% filter(Universality >= U_cut)
  if(nrow(current_edge_s1) > 0) {
    # use the new name "Top_0.01"
    res_s1 <- calculate_module_scores(current_edge_s1, "Top_0.01", U_cut, Operon_table)
    results_list[[paste0("S1_", U_cut)]] <- res_s1
  }
  
  # --- 2. Top_0.05 (formerly S5) ---
  current_edge_s5 <- Single_edge_005_clean %>% filter(Universality >= U_cut)
  if(nrow(current_edge_s5) > 0) {
    # use the new name "Top_0.05"
    res_s5 <- calculate_module_scores(current_edge_s5, "Top_0.05", U_cut, Operon_table)
    results_list[[paste0("S5_", U_cut)]] <- res_s5
  }
  
  # --- 3. hyperedge-based (formerly Hyper) ---
  current_edge_hyper <- Hyper_edge_clean %>% filter(Universality >= U_cut)
  if(nrow(current_edge_hyper) > 0) {
    # use the new name "hyeperedge-based"
    res_hyper <- calculate_module_scores(current_edge_hyper, "hyeperedge-based", U_cut, Operon_table)
    results_list[[paste0("Hyper_", U_cut)]] <- res_hyper
  }
  
  setTxtProgressBar(pb, U_cut)
}
close(pb)

# merge the results
final_operon_statistics <- bind_rows(results_list)

# save intermediate results (backup)
output_file <- file.path(base_path, paste0("Operon_Detail_Scores_U", start_U, "_", end_U, ".RDS"))
saveRDS(final_operon_statistics, output_file)
message("Computation finished; saved to: ", output_file)

# ==============================================================================
# 6. Data preparation: quality and quantity groups
# ==============================================================================

# make sure the Network factor order is correct (legend order)
plot_df <- final_operon_statistics %>%
  mutate(Network = factor(Network, levels = c("Top_0.01", "Top_0.05", "hyeperedge-based")))

# --- A. Quality (precision and recall) ---
quality_data <- plot_df %>%
  select(Network, Universality_cutoff, Precision, Recall) %>% 
  pivot_longer(
    cols = c("Precision", "Recall"),
    names_to = "Metric",
    values_to = "Score"
  ) %>%
  mutate(Metric = factor(Metric, levels = c("Precision", "Recall")))

# --- B. Quantity (mapped count) ---
quantity_data <- plot_df %>%
  group_by(Network, Universality_cutoff) %>%
  summarise(Mapped_Count = n(), .groups = 'drop')

# ==============================================================================
# 7. Plot (left: P/R; right: count)
# ==============================================================================

# colours
my_colors <- c(
  "Top_0.01"         = "#1d9bf7",
  "Top_0.05"         = "navy",
  "hyeperedge-based" = "#ff7f0e"
)

# common theme
common_theme <- theme_bw() +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 12),
    axis.title = element_text(size = 11),
    strip.text = element_text(face = "bold", size = 11)
  )

# --- Left panel (precision and recall) ---
p_left <- ggplot(quality_data, aes(x = Universality_cutoff, y = Score, color = Network, fill = Network)) +
  # error band (95% CI)
  stat_summary(geom = "ribbon", fun.data = "mean_cl_normal", alpha = 0.2, color = NA) +
  # mean line
  stat_summary(geom = "line", fun = "mean", size = 1) +
  # dark-green dashed line at U = 15
  geom_vline(xintercept = 15, linetype = "dashed", color = "darkgreen", size = 0.8) +
  # facet by precision and recall
  facet_wrap(~Metric, ncol = 1, scales = "free_y") +
  # apply colours
  scale_color_manual(values = my_colors) +
  scale_fill_manual(values = my_colors) +
  labs(
    title = "A. Quality: Precision & Recall",
    y = "Score (Mean +/- 95% CI)",
    x = "Universality Cutoff (U)"
  ) +
  common_theme

# --- Right panel (mapped count) ---
p_right <- ggplot(quantity_data, aes(x = Universality_cutoff, y = Mapped_Count, color = Network)) +
  # line
  geom_line(size = 1.2) +
  # dark-green dashed line at U = 15
  geom_vline(xintercept = 15, linetype = "dashed", color = "darkgreen", size = 0.8) +
  # apply colours
  scale_color_manual(values = my_colors) +
  labs(
    title = "B. Quantity: Mapped Count",
    subtitle = "(Modules with F-score > 0.5)",
    y = "Number of Mapped Operons",
    x = "Universality Cutoff (U)"
  ) +
  common_theme

# ==============================================================================
# 8. Combine and save
# ==============================================================================
# side by side with a shared legend
final_plot <- p_left + p_right +
  plot_layout(widths = c(1, 1), guides = "collect") & 
  theme(legend.position = "top")

print(final_plot)