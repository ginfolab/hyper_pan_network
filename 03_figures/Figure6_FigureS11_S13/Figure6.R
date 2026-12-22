# ==============================================================================
# Figure 6: modularity profile with the units (606 modules + 60 submodules)
# Port of "Figure 6 heatmap and violin plots 3.0.R" (Ecoli folder), the script that drew the earlier Figure 6.
# Changes:
#   - columns = the 152 units with >= 5 genes (was 123 modules of scheme 1);
#     Q_c per dataset from FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv
#     (same Q_c formula; for unsplit units identical to PCC/Community_Performance_FDR005_Top005.RDS)
#   - size exponent k refitted on these units exactly as in "Calculation of the slope of Modularity.R" (lm(log Q_c ~ log Size), Q_c > 0)
#   - unit annotations: size = genes in the unit; core / K12 ratio from the unit's genes; hyperedges = itemsets with
#     >= 2 genes in the unit (rule that reproduces numberOfItemsets for all 617 original modules); hyperedge U for the
#     violin strip = itemsets with >= 1 gene in the unit (as Itemset2MG_relation(Overlap >=1)); gene U = Weight of the unit's genes
#   - submodules take their parent module's label colour; labels show the group
#   - Clade and Region numbers are given by mean activation (Clade 1 / Region 1 = highest), as the text defines them
#   - nothing in the original folders is overwritten: all outputs go to OUT; the Table 5 rebuild (step 7) is dropped
# Clustering, normalisation, colours, annotation layout and figure sizes are unchanged.
# 2026-12-21: the module-level violin strip (gene U / hyperedge U) is drawn under the heatmap, column-aligned, with the
#   unit labels below it, and A and B are also written as one combined figure, as in the earlier Figure 6.
# ==============================================================================
suppressMessages({
  library(dplyr); library(tidyr); library(readxl); library(readr); library(stringr); library(purrr)
  library(ComplexHeatmap); library(circlize); library(dendextend); library(ggplot2); library(patchwork); library(ggdist)
})

IN  <- Sys.getenv("FIG6_IN",  "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/")
OUT <- Sys.getenv("FIG6_OUT", file.path(IN, "Figure6_scheme2_2026-12-17"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
k_cols <- 10; MIN_SIZE <- 5

# --- 1. units, Q_c and the size exponent -------------------------------------------------------
U  <- read_csv(file.path(IN, "FigureS9B_scheme2/inputs/units_666_genes.csv"), show_col_types = FALSE)
G  <- read_csv(file.path(IN, "FigureS9B_scheme2/inputs/groups_65_units.csv"), show_col_types = FALSE)
qc <- read_csv(file.path(IN, "FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv"), show_col_types = FALSE) %>%
  select(Dataset, Community, Q_c = Modularity) %>%
  left_join(U %>% select(Community = unit, Module_size = n), by = "Community")
fit <- lm(log(Q_c) ~ log(Module_size), data = filter(qc, !is.na(Q_c), Q_c > 0))
slope_k <- unname(coef(fit)[2])
message(sprintf(">>> size exponent k = %.4f (R2 = %.3f) on %d units", slope_k, summary(fit)$r.squared, n_distinct(qc$Community)))

# --- 1.5 unit annotations ----------------------------------------------------------------------
ul <- U %>% select(unit, parent, n, genes) %>% separate_rows(genes, sep = ";") %>% rename(Ec_clustid = genes)
core_gene_list <- paste0("Ec_", read_delim(file.path(IN, "backup/PCC/EC_coregene.txt"), delim = "\t", col_names = FALSE, show_col_types = FALSE)$X1)
t5  <- read_xlsx(file.path(IN, "paper_figures/Table5 Genomic_Network_Positions_and_Annotations.xlsx")) %>% distinct(Ec_clustid, .keep_all = TRUE)
k12_genes <- t5$Ec_clustid[!is.na(t5$B_name)]
it  <- readRDS(file.path(IN, "Gephi/Itemset2MG_relation(Overlap >=1).RDS")) %>% filter(Module_type == "S1") %>%
  transmute(parent = str_replace(Id, "^S1_M", "Module_"), Itemsets, Universality)
units_used <- U %>% filter(n >= MIN_SIZE)
hyper <- units_used %>% select(unit, parent, genes) %>% inner_join(it, by = "parent", relationship = "many-to-many") %>%
  mutate(ov = map2_int(strsplit(genes, ";"), strsplit(str_remove_all(Itemsets, "[{} ]"), ","), ~ length(intersect(.x, .y)))) %>%
  filter(ov >= 1)
Module_info <- units_used %>% select(Module = unit, parent, Module_size = n) %>%
  left_join(ul %>% group_by(unit) %>% summarise(Core_ratio = mean(Ec_clustid %in% core_gene_list), K12_Ratio = mean(Ec_clustid %in% k12_genes)), by = c("Module" = "unit")) %>%
  left_join(hyper %>% group_by(unit) %>% summarise(Hyperedge_num = sum(ov >= 2)), by = c("Module" = "unit")) %>%
  left_join(G %>% select(Module = unit, Group = group), by = "Module") %>%
  mutate(Hyperedge_num = replace_na(Hyperedge_num, 0L), Module_info = if_else(!is.na(Group), paste0(Module, " (", Group, ")"), Module))

df_wide <- qc %>% filter(Community %in% Module_info$Module) %>%
  mutate(Qc_normalized = Q_c / (Module_size ^ slope_k)) %>% select(Dataset, Community, Qc_normalized) %>%
  pivot_wider(names_from = Community, values_from = Qc_normalized)
mat_qc <- as.matrix(df_wide[, -1]); rownames(mat_qc) <- df_wide$Dataset

# --- 2. normalisation and clustering (unchanged) -------------------------------------------------
mat_qc[mat_qc < 0] <- NA
mat_log <- log10(mat_qc + 1e-6); mat_log[is.na(mat_log)] <- -6
mat_scaled <- (mat_log - min(mat_log)) / (max(mat_log) - min(mat_log))
valid_rows <- apply(mat_scaled, 1, sd) > 0; valid_cols <- apply(mat_scaled, 2, sd) > 0
mat_calc_aligned <- mat_scaled[valid_rows, valid_cols]
hc_rows <- hclust(dist(mat_calc_aligned, method = "euclidean"), method = "ward.D2")
hc_cols <- hclust(dist(t(mat_calc_aligned), method = "euclidean"), method = "ward.D2")
dend_rows <- set(color_branches(as.dendrogram(hc_rows), k = 3, col = c("#D9A441", "#734C7A", "#3D726D")), "branches_lwd", 1)
dend_cols <- set(color_branches(as.dendrogram(hc_cols), k = 3, col = c("#7876B1", "#E18727", "#0072B5")), "branches_lwd", 1)

# --- 3. annotations (unchanged layout) ---------------------------------------------------------
avg_qc <- colMeans(mat_qc[, colnames(mat_calc_aligned)], na.rm = TRUE); log_avg_qc <- log10(avg_qc + 1e-6)
safe_color_mapping <- function(x_data, color_palette) {
  x_valid <- as.numeric(x_data[!is.na(x_data)])
  if (length(x_valid) == 0) return(colorRamp2(c(0, 1), c("white", color_palette[length(color_palette)])))
  breaks <- unique(quantile(x_valid, probs = seq(0, 1, length.out = length(color_palette)), na.rm = TRUE))
  if (length(breaks) < 2) breaks <- c(min(x_valid), max(x_valid))
  colorRamp2(breaks, colorRampPalette(color_palette)(length(breaks)))
}
mat_plot_aligned <- mat_scaled[valid_rows, valid_cols]
mat_plot_aligned[is.na(mat_qc[valid_rows, valid_cols])] <- NA
dynamic_breaks <- unique(quantile(mat_plot_aligned[!is.na(mat_plot_aligned)], probs = seq(0, 1, length.out = 11), na.rm = TRUE))
col_fun <- colorRamp2(dynamic_breaks, colorRampPalette(c("#313695", "#ABD9E9", "#FFFFBF", "#FDAE61", "#A50026"))(length(dynamic_breaks)))
anno_col_df <- Module_info[match(colnames(mat_plot_aligned), Module_info$Module), ]
top_anno <- HeatmapAnnotation(
  Avg_Modularity = log_avg_qc, Log_Size = log10(anno_col_df$Module_size + 1), Log_Hyperedge = log10(anno_col_df$Hyperedge_num + 1),
  Core_Ratio = anno_col_df$Core_ratio, K12_Ratio = anno_col_df$K12_Ratio,
  col = list(Avg_Modularity = safe_color_mapping(log_avg_qc, c("#f7fbff", "#084594")),
             Log_Size = safe_color_mapping(log10(anno_col_df$Module_size + 1), c("white", "#D94801")),
             Log_Hyperedge = safe_color_mapping(log10(anno_col_df$Hyperedge_num + 1), c("white", "#00695C")),
             Core_Ratio = safe_color_mapping(anno_col_df$Core_ratio, c("white", "#BF360C")),
             K12_Ratio = safe_color_mapping(anno_col_df$K12_Ratio, c("white", "#7F0000"))),
  annotation_label = c("Avg modularity (log10)", "Module size (log10)", "Hyperedge count (log10)", "Core gene ratio", "K12 gene ratio"),
  annotation_name_side = "right", height = unit(1.5, "cm"), annotation_name_gp = gpar(fontsize = 8))
target_rows <- rownames(mat_plot_aligned)
k12_stats_df <- readRDS(file.path(IN, "k12_stats_in_all_data.RDS")); sample_counts <- readRDS(file.path(IN, "sample_counts.RDS"))
anno_row_df <- data.frame(Log_Sample_Count = log10(sample_counts$Sample_Count[match(target_rows, sample_counts$Dataset)]),
  K12_Recall = k12_stats_df$K12_Recall[match(target_rows, k12_stats_df$Dataset)],
  K12_Precision = k12_stats_df$K12_Precision[match(target_rows, k12_stats_df$Dataset)],
  K12_Fscore = k12_stats_df$K12_Fscore[match(target_rows, k12_stats_df$Dataset)])
row_anno <- rowAnnotation(Log_Sample = anno_row_df$Log_Sample_Count, K12_Cov = anno_row_df$K12_Recall,
  K12_Content = anno_row_df$K12_Precision, Similarity = anno_row_df$K12_Fscore,
  col = list(Log_Sample = safe_color_mapping(anno_row_df$Log_Sample_Count, c("white", "#54278F")),
             K12_Cov = colorRamp2(seq(0, 1, len = 11), colorRampPalette(c("white", "#8F0E24"))(11)),
             K12_Content = colorRamp2(seq(0, 1, len = 11), colorRampPalette(c("white", "#00383B"))(11)),
             Similarity = colorRamp2(seq(0, 1, len = 11), colorRampPalette(c("white", "#4A148C"))(11))),
  annotation_label = c("Sample Count (Log10)", "K12 cov (Recall)", "K12 content (Precision)", "Similarity (F1_score)"),
  annotation_name_side = "top", width = unit(1.2, "cm"), annotation_name_gp = gpar(fontsize = 8))

# --- 4. Clade and Region names by mean activation (1 = highest) ---------------------------------
row_cl <- cutree(hc_rows, k = 3); row_slices <- unique(row_cl[hc_rows$order])           # top-to-bottom slice order
row_rank <- rank(-tapply(rowMeans(mat_calc_aligned), row_cl, mean))                      # 1 = highest activation
row_titles <- paste("Clade", row_rank[as.character(row_slices)])
major_groups_raw <- cutree(hc_cols, k = 3); minor_groups_raw <- cutree(hc_cols, k = k_cols)
major_rank <- rank(-tapply(colMeans(mat_calc_aligned), major_groups_raw, mean))
ordered_modules <- colnames(mat_calc_aligned)[order.dendrogram(as.dendrogram(hc_cols))]
groups_in_order <- unique(minor_groups_raw[ordered_modules])
custom_region_titles <- character(k_cols); sub_counters <- integer(0)
for (i in seq_along(groups_in_order)) {
  m1 <- names(minor_groups_raw)[minor_groups_raw == groups_in_order[i]][1]
  r <- as.character(major_rank[as.character(major_groups_raw[m1])])
  sub_counters[r] <- if (is.na(sub_counters[r])) 1L else sub_counters[r] + 1L
  custom_region_titles[i] <- paste0("Region ", r, ".", sub_counters[r])
}

# --- 4b. per-unit Universality values for the violin strip under the heatmap ------------------------------
gn <- readRDS(file.path(IN, "Gephi/Escherichia_coli_single_network_node_U15Gephi.RDS")) %>% select(Ec_clustid = id, Weight)
cols_used <- colnames(mat_plot_aligned)
gene_U  <- split((ul %>% filter(unit %in% cols_used) %>% inner_join(gn, by = "Ec_clustid"))$Weight,
                 factor((ul %>% filter(unit %in% cols_used) %>% inner_join(gn, by = "Ec_clustid"))$unit, levels = cols_used))
hyper_U <- split((hyper %>% filter(unit %in% cols_used))$Universality, factor((hyper %>% filter(unit %in% cols_used))$unit, levels = cols_used))
cm0 <- readRDS(file.path(IN, "Gephi/Module_color_mapping.RDS")) %>% filter(str_detect(Module, "^S1_M")) %>%
  transmute(parent = str_replace(Module, "^S1_M", "Module_"), color_mapping)
vcol <- (Module_info %>% select(Module, parent) %>% left_join(cm0, by = "parent"))$color_mapping[match(cols_used, Module_info$Module)]
vcol[is.na(vcol)] <- "grey20"; names(vcol) <- cols_used
U_LIM <- c(0, 106)
draw_violins <- function(vals, cols_slice, pts = FALSE) {      # one violin per column of the slice, y = Universality
  n <- length(cols_slice)
  pushViewport(viewport(xscale = c(0.5, n + 0.5), yscale = U_LIM, clip = "on"))
  for (j in seq_len(n)) {
    v <- vals[[cols_slice[j]]]; v <- v[!is.na(v)]; if (!length(v)) next
    f <- vcol[[cols_slice[j]]]
    if (length(unique(v)) > 1) {
      d <- density(v, cut = 3); w <- d$y / max(d$y) * 0.45          # width-scaled, like scale = "width", trim = FALSE
      grid.polygon(c(j - w, rev(j + w)), c(d$x, rev(d$x)), default.units = "native", gp = gpar(fill = f, col = NA))
    } else grid.points(j, v[1], pch = 16, size = unit(1.2, "mm"), default.units = "native", gp = gpar(col = f))
    if (pts) { set.seed(42); vv <- if (length(v) > 500) sample(v, 500) else v
      grid.points(j + runif(length(vv), -0.2, 0.2), vv, pch = 16, size = unit(0.35, "mm"), default.units = "native", gp = gpar(col = adjustcolor(f, 0.6))) }
  }
  popViewport()
  grid.rect(gp = gpar(col = "black", fill = NA, lwd = 0.3, lty = "dotdash"))
}
bottom_anno <- HeatmapAnnotation(Gene = anno_empty(border = FALSE, height = unit(2.4, "cm")),
  Hyperedge = anno_empty(border = FALSE, height = unit(2.4, "cm")),
  annotation_name_side = "left", annotation_name_rot = 90, gap = unit(3, "mm"), annotation_name_offset = unit(9, "mm"),
  annotation_name_gp = gpar(fontsize = 10, fontface = "bold"))

# --- 5. heatmap ------------------------------------------------------------------------------------
cm <- readRDS(file.path(IN, "Gephi/Module_color_mapping.RDS")) %>% filter(str_detect(Module, "^S1_M")) %>%
  transmute(parent = str_replace(Module, "^S1_M", "Module_"), color_mapping)
unit_color <- Module_info %>% select(Module, parent) %>% left_join(cm, by = "parent")          # submodules take the parent's colour
col_label_colors <- unit_color$color_mapping[match(colnames(mat_plot_aligned), unit_color$Module)] %>% replace_na("black")
ht <- Heatmap(mat_plot_aligned, name = "Norm Q_c", col = col_fun, na_col = "grey40",
  top_annotation = top_anno, bottom_annotation = bottom_anno, left_annotation = row_anno, cluster_rows = dend_rows, cluster_columns = dend_cols,
  row_split = 3, column_split = k_cols, column_title_rot = 45, row_title = row_titles,
  row_gap = unit(2, "mm"), column_gap = unit(2, "mm"), column_title = custom_region_titles,
  row_title_gp = gpar(fontsize = 8, fontface = "bold"), column_title_gp = gpar(fontsize = 8, fontface = "bold"),
  show_row_names = TRUE, row_names_gp = gpar(fontsize = 6), show_column_names = TRUE,
  column_labels = anno_col_df$Module_info, column_names_gp = gpar(fontsize = 6, col = col_label_colors, fontface = "bold"),
  border = TRUE, rect_gp = gpar(col = "white", lwd = 0.5))
draw_A <- function(newpage = TRUE) {
  ho <- draw(ht, merge_legend = TRUE, newpage = newpage)
  co <- column_order(ho)
  for (i in seq_along(co)) {
    cs <- colnames(mat_plot_aligned)[co[[i]]]
    decorate_annotation("Gene", slice = i, { draw_violins(gene_U, cs)
      if (i == 1) grid.yaxis(at = c(0, 50, 100), vp = viewport(yscale = U_LIM), gp = gpar(fontsize = 7)) })
    decorate_annotation("Hyperedge", slice = i, { draw_violins(hyper_U, cs, pts = TRUE)
      if (i == 1) grid.yaxis(at = c(0, 25, 50, 75, 100), vp = viewport(yscale = U_LIM), gp = gpar(fontsize = 7)) })
  }
  ho
}
pdf(file.path(OUT, "Figure6A_heatmap_scheme2.pdf"), width = 20, height = 15.5); ht_obj <- draw_A(); dev.off()
png(file.path(OUT, "Figure6A_heatmap_scheme2.png"), width = 20, height = 15.5, units = "in", res = 200); draw_A(); dev.off()

# --- 6. mappings (new file names) ------------------------------------------------------------------
r_order_list <- row_order(ht_obj); c_order_list <- column_order(ht_obj)
stopifnot(identical(as.integer(unlist(lapply(r_order_list, function(i) unique(row_cl[rownames(mat_plot_aligned)[i]])))), as.integer(row_slices)))
Dataset2clade <- map_dfr(seq_along(r_order_list), ~ data.frame(Dataset = rownames(mat_plot_aligned)[r_order_list[[.x]]],
  Clade = str_replace(row_titles[.x], " ", "_"), stringsAsFactors = FALSE))
Unit2region <- map_dfr(seq_along(c_order_list), ~ data.frame(Unit = colnames(mat_plot_aligned)[c_order_list[[.x]]],
  SubRegion = str_replace(custom_region_titles[.x], " ", "_"), stringsAsFactors = FALSE)) %>% mutate(Region = str_extract(SubRegion, "Region_\\d+"))
stopifnot(all(vapply(seq_along(c_order_list), function(i) identical(unique(unname(minor_groups_raw[colnames(mat_plot_aligned)[c_order_list[[i]]]])), unname(groups_in_order[i])), TRUE)))
write_tsv(Dataset2clade, file.path(OUT, "Dataset_Clade_Mapping_scheme2.txt"))
write_tsv(Unit2region %>% left_join(Module_info %>% select(Unit = Module, parent, Group, Module_size, Hyperedge_num, Core_ratio, K12_Ratio), by = "Unit"),
          file.path(OUT, "Unit_Region_Mapping_scheme2.txt"))
write_csv(as.data.frame(mat_plot_aligned[unlist(r_order_list), unlist(c_order_list)]) %>% tibble::rownames_to_column("Dataset"),
          file.path(OUT, "Figure6_Heatmap_Matrix_Ordered_scheme2.csv"))

# --- 8. module-level violin strip (gene U and hyperedge U) -------------------------------------------
gn <- readRDS(file.path(IN, "Gephi/Escherichia_coli_single_network_node_U15Gephi.RDS")) %>% select(Ec_clustid = id, Weight)
module_group_mapping <- map_dfr(seq_along(c_order_list), ~ data.frame(Module_info = colnames(mat_plot_aligned)[c_order_list[[.x]]], Split_Group = paste0("Group_", .x))) %>%
  mutate(Split_Group = factor(Split_Group, levels = paste0("Group_", seq_along(c_order_list))))
Universality_df <- bind_rows(
  ul %>% filter(unit %in% colnames(mat_plot_aligned)) %>% inner_join(gn, by = "Ec_clustid") %>% transmute(Module_info = unit, Universality = Weight, Type = "Gene"),
  hyper %>% filter(unit %in% colnames(mat_plot_aligned)) %>% transmute(Module_info = unit, Universality, Type = "Hyperedge")) %>%
  left_join(unit_color %>% select(Module_info = Module, color_mapping), by = "Module_info") %>%
  mutate(color_mapping = replace_na(color_mapping, "grey20")) %>% left_join(module_group_mapping, by = "Module_info") %>%
  mutate(Module_info = factor(Module_info, levels = colnames(mat_plot_aligned)[unlist(c_order_list)]))
set.seed(42)
Universality_df_sampled <- Universality_df %>% group_by(Module_info, Type) %>% sample_frac(1) %>% slice_head(n = 500) %>% ungroup()
p_final <- ggplot() +
  geom_violin(data = Universality_df, aes(x = Module_info, y = Universality, fill = color_mapping), color = NA, scale = "width", trim = FALSE) +
  geom_jitter(data = Universality_df_sampled, aes(x = Module_info, y = Universality, color = color_mapping), width = 0.2, size = 0.3, alpha = 0.6) +
  facet_grid(Type ~ Split_Group, scales = "free", space = "free_x", switch = "y") +
  scale_fill_identity() + scale_color_identity() + theme_minimal() + labs(x = NULL, y = "Universality") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank(), legend.position = "none",
        strip.placement = "outside", strip.text.y = element_text(size = 10, face = "bold", color = "black"), strip.text.x = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3, linetype = "dotdash"), panel.spacing = unit(0.2, "cm"))
ggsave(file.path(OUT, "Figure6A_violin_strip_scheme2.pdf"), p_final, width = 20, height = 3)
ggsave(file.path(OUT, "Figure6A_violin_strip_scheme2.png"), p_final, width = 20, height = 3, dpi = 200)

# --- 9. Figure 6B raincloud (unchanged code) ------------------------------------------------------------
ignore_colors <- c("grey", "gray", "black", "#000000", "#BEBEBE", "#808080", "#D3D3D3", "grey30", "grey20", "grey40")
region_colors <- c("Region_1" = "#7876B1", "Region_2" = "#E18727", "Region_3" = "#0072B5")
subregion_levels <- str_replace(custom_region_titles, " ", "_")
subregion_levels <- subregion_levels[order(as.integer(str_extract(subregion_levels, "(?<=Region_)\\d")), as.integer(str_extract(subregion_levels, "\\d+$")))]
process_plot_df <- function(df, is_point = FALSE) {
  df <- df %>% mutate(SubRegion = factor(SubRegion, levels = subregion_levels),
                      Region = factor(str_extract(as.character(SubRegion), "Region_\\d+"), levels = c("Region_1", "Region_2", "Region_3"))) %>% filter(!is.na(SubRegion))
  if (is_point) df <- df %>% mutate(Point_Alpha = if_else(color_mapping %in% ignore_colors | is.na(color_mapping), 0, 1))
  df
}
m2r <- Unit2region %>% rename(Module = Unit)
raw_modularity_df <- as.data.frame(mat_plot_aligned) %>% tibble::rownames_to_column("Dataset") %>%
  pivot_longer(cols = -Dataset, names_to = "Module", values_to = "Value") %>% mutate(Value = replace_na(Value, 0)) %>% left_join(m2r, by = "Module")
modularity_point_df <- process_plot_df(raw_modularity_df %>% group_by(Module, SubRegion) %>% summarise(Value = median(Value, na.rm = TRUE), .groups = "drop") %>%
  left_join(unit_color %>% select(Module, color_mapping), by = "Module") %>% mutate(color_mapping = replace_na(color_mapping, "grey20")), TRUE)
set.seed(42)
modularity_full_df <- process_plot_df(raw_modularity_df %>% filter(!is.na(SubRegion)) %>% group_by(SubRegion) %>% group_modify(~ {
  df_sub <- .x; active_vals <- df_sub$Value[df_sub$Value > 0]; X <- sum(df_sub$Value == 0)
  if (length(active_vals) > 5 && X > 0) {
    Y <- max(hist(active_vals, breaks = 20, plot = FALSE)$counts); if (Y == 0) Y <- 1
    n_real <- X / Y
    if (n_real > 1.5) return(bind_rows(df_sub %>% filter(Value == 0) %>% sample_n(min(X, round(Y * (n_real^(1/2))))), df_sub %>% filter(Value > 0)))
  }
  df_sub }) %>% ungroup(), FALSE)
raw_gene_univ_df <- Universality_df %>% filter(Type == "Gene") %>% rename(Value = Universality) %>% mutate(Module_info = as.character(Module_info)) %>%
  left_join(m2r, by = c("Module_info" = "Module"))
gene_univ_full_df <- process_plot_df(raw_gene_univ_df, FALSE)
gene_univ_point_df <- process_plot_df(raw_gene_univ_df %>% group_by(Module_info, SubRegion, color_mapping) %>% summarise(Value = mean(Value, na.rm = TRUE), .groups = "drop"), TRUE)
create_subregion_violin <- function(full_data, point_data, y_lab, title) {
  ggplot() +
    ggdist::stat_halfeye(data = full_data, aes(x = SubRegion, y = Value, fill = Region), adjust = 1, width = 1, .width = 0, justification = -0.2, point_colour = NA, alpha = 0.65, color = "black", linewidth = 0.4) +
    geom_boxplot(data = full_data, aes(x = SubRegion, y = Value), width = 0.1, outlier.shape = NA, alpha = 0.6, color = "black", fill = "white", linewidth = 0.5) +
    geom_jitter(data = point_data, aes(x = SubRegion, y = Value, color = color_mapping, alpha = Point_Alpha), width = 0.08, size = 2, stroke = 0.6) +
    scale_fill_manual(values = region_colors) + scale_color_identity() + scale_alpha_identity() + theme_minimal() +
    labs(x = NULL, y = y_lab, title = title) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10, color = "black"), axis.text.y = element_text(size = 10, color = "black"),
          axis.title.y = element_text(size = 11), plot.title = element_text(size = 14, face = "bold", hjust = 0.5), panel.grid.major.x = element_blank(),
          panel.grid.minor.x = element_blank(), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8), legend.position = "none")
}
p_mod  <- create_subregion_violin(modularity_full_df, modularity_point_df, "Scaled Modularity", "Modularity (Qc)") + coord_cartesian(ylim = c(0, 0.3))
p_gene <- create_subregion_violin(gene_univ_full_df, gene_univ_point_df, "Gene Universality", "Gene Universality")
ggsave(file.path(OUT, "Figure6B_raincloud_scheme2.pdf"), p_mod + p_gene + plot_layout(ncol = 2), width = 18, height = 6)
ggsave(file.path(OUT, "Figure6B_raincloud_scheme2.png"), p_mod + p_gene + plot_layout(ncol = 2), width = 18, height = 6, dpi = 200)
# --- 10. combined Figure 6 (A heatmap + violin strip, B rainclouds), as the earlier figure ----------------------
combo <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(15.5, 7), "null"))))
  pushViewport(viewport(layout.pos.row = 1)); draw_A(newpage = FALSE)
  grid.text("A", x = unit(0.01, "npc"), y = unit(0.99, "npc"), just = c("left", "top"), gp = gpar(fontsize = 22, fontface = "bold")); popViewport()
  pushViewport(viewport(layout.pos.row = 2))
  print(p_mod + p_gene + plot_layout(ncol = 2), newpage = FALSE)
  grid.text("B", x = unit(0.01, "npc"), y = unit(0.99, "npc"), just = c("left", "top"), gp = gpar(fontsize = 22, fontface = "bold")); popViewport()
}
pdf(file.path(OUT, "Figure6_combined_scheme2.pdf"), width = 20, height = 22.5); combo(); dev.off()
png(file.path(OUT, "Figure6_combined_scheme2.png"), width = 20, height = 22.5, units = "in", res = 200); combo(); dev.off()
message(">>> done: ", OUT)
