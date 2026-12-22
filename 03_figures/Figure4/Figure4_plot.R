# ==============================================================================
# Mapping overview: module, operon and regulon views as double-ring pie charts
# ==============================================================================

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(ggnewscale)
  library(ggrepel)
  library(patchwork) # panel assembly helper
})

# ==============================================================================
# 1. Global parameters and data
# ==============================================================================
base_dir <- Sys.getenv("BASE", "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli")
in_dir <- Sys.getenv("IN", ".")
out_dir <- Sys.getenv("OUT", ".")
NUDGE <- as.numeric(Sys.getenv("NUDGE", "1.2")); XMAX <- as.numeric(Sys.getenv("XMAX", "5.2"))  # label offset 1.7 -> 1.2 and radial limit 5.9 -> 5.2: same label angles, pies drawn larger
Perfect_F_Cut  <- 0.8  
minOverlapSize <- as.numeric(Sys.getenv("MIN_OVERLAP", "2"))  # Partial Overlap now needs >= 2 shared genes (was 1)

message(">>> Reading base data...")
# 1. Module-to-function mapping table
# pair table recomputed with the same P/R/F for the modules (Figure4_mapping.R)
Module2Function <- data.table::fread(file.path(in_dir, "Fig4_pairs_Unit_666.csv")) %>% rename(Module_size = Size)

# 2. Module information (for S7)
# all modules, mapped or not
Module_info <- data.table::fread(file.path(in_dir, "ids_Unit_666.csv")) %>% select(Id)

# 3. Background sets of all operons and regulons
All_Annotations <- readRDS(file.path(base_dir, "RegulonDB/The latest annotation of RegulonDB genes.RDS"))

# ==============================================================================
# Part 1: module view (formerly Figure S7)
# ==============================================================================
message(">>> Processing the module view (Figure S7)...")
Priority_mod <- c("Operon", "RC_strict", "RC_extended", "Regulon", "No_mapping")
Mapping_order_mod <- c("Perfect_Match", "Module_is_Subset", "Module_Contains_Term", "Partial Overlap", "No_mapping")

Module2Term <- Module2Function %>%
  select(Id, Module_size, Function_term, Type, Term_size, overlap_genes_count, Precision, Recall, F_score) %>%
  mutate(Type = case_when(Type == "RC_only" ~ "RC_strict", Type == "RC_muti" ~ "RC_extended", TRUE ~ Type)) %>%
  mutate(Mapping_state = case_when(
    F_score >= Perfect_F_Cut ~ "Perfect_Match",
    Precision >= Perfect_F_Cut ~ "Module_is_Subset",
    Recall >= Perfect_F_Cut ~ "Module_Contains_Term",
    overlap_genes_count >= minOverlapSize ~ "Partial Overlap",
    TRUE ~ "No_mapping"
  )) %>%
  filter(Mapping_state != "No_mapping") %>%
  mutate(Type = factor(Type, levels = Priority_mod), Mapping_state = factor(Mapping_state, levels = Mapping_order_mod)) %>%
  group_by(Id) %>% arrange(Mapping_state, desc(F_score), Type) %>% slice(1) %>% ungroup() %>%
  select(Id, Type, Mapping_state, F_score) %>% right_join(Module_info, by = "Id") %>%
  mutate(Mapping_state = replace_na(as.character(Mapping_state), "No_mapping"),
         Type = replace_na(as.character(Type), "No_mapping")) %>%
  mutate(Type = if_else(Mapping_state == "No_mapping", "No_mapping", Type),
         Type = factor(Type, levels = Priority_mod),
         Mapping_state = factor(Mapping_state, levels = Mapping_order_mod))

inner_mod <- Module2Term %>% count(Type) %>% mutate(fraction = n/sum(n), percentage = round(fraction*100,1), ymax = cumsum(fraction), ymin = lag(ymax, default=0), label_pos = (ymax+ymin)/2)
outer_mod <- Module2Term %>% count(Type, Mapping_state) %>% mutate(Mapping_state = factor(Mapping_state, levels = Mapping_order_mod)) %>% group_by(Type) %>% mutate(fraction = n/sum(n), percentage = round(fraction*100,1), ymax_rel = cumsum(fraction), ymin_rel = lag(ymax_rel, default=0)) %>% left_join(inner_mod %>% select(Type, ymin_type = ymin, ymax_type = ymax), by = "Type") %>% mutate(ymin = ymin_type + (ymax_type - ymin_type)*ymin_rel, ymax = ymin_type + (ymax_type - ymin_type)*ymax_rel, label_pos = (ymax+ymin)/2) %>% ungroup()

Color_Type_mod <- c("Operon"="lightsalmon3", "RC_strict"="lightblue", "RC_extended"="cornflowerblue", "Regulon"="dodgerblue4", "No_mapping"="grey50")
Color_Map_mod <- c("Perfect_Match"="firebrick4", "Module_is_Subset"="darkkhaki", "Module_Contains_Term"="cadetblue", "Partial Overlap"="cornsilk", "No_mapping"="grey50")

p_module <- ggplot() +
  geom_rect(data=outer_mod, aes(ymin=ymin, ymax=ymax, xmin=3.2, xmax=3.5, fill=Mapping_state), color="white", linewidth=0.3) + scale_fill_manual(values=Color_Map_mod, guide="none") +
  new_scale_fill() + geom_rect(data=inner_mod, aes(ymin=ymin, ymax=ymax, xmin=1, xmax=3, fill=Type), color="white", linewidth=0.4) + scale_fill_manual(values=Color_Type_mod, guide="none") +
  geom_text(data=inner_mod %>% filter(percentage >= 50), aes(x=2.45, y=label_pos, label=paste0(Type, "\n(n=", n, ", ", percentage, "%)")), size=3.5, family="Liberation Sans", fontface="bold") +
  geom_text_repel(data=bind_rows(outer_mod %>% ungroup() %>% filter(n>=45, Mapping_state != "No_mapping") %>% transmute(x=3.3, label_pos, lab=paste0(Mapping_state, "\n(n=", n, ")")), inner_mod %>% ungroup() %>% filter(percentage >= 8, percentage < 50) %>% transmute(x=2.6, label_pos, lab=paste0(Type, "\n(n=", n, ", ", percentage, "%)"))), aes(x=x, y=label_pos, label=lab), size=3.5, family="Liberation Sans", fontface="bold", min.segment.length=0, force=5, direction="y", segment.size=0.4, segment.color="grey50", nudge_x=NUDGE, max.overlaps=Inf) +
  coord_polar(theta="y") + xlim(1, XMAX) + theme_void() +
  labs(title = "A. Module Mapping State", subtitle = "What annotations do modules capture?") +
  theme(plot.title = element_text(hjust=0.5, face="bold", size=12), plot.subtitle = element_text(hjust=0.5, size=10, color="grey30", margin=margin(b=10)))

# ==============================================================================
# Part 2: operon view 
# ==============================================================================
message(">>> Processing the operon view...")
Mapping_order_op <- c("Perfect_Match", "Operon_is_Subset", "Operon_Contains_Module", "Partial Overlap", "No_mapping")

Operon_all <- All_Annotations %>% filter(Type == "Operon") %>% select(Function_term) %>% distinct()
Operon_Final <- Module2Function %>% filter(Type == "Operon") %>%
  select(Id, Function_term, Term_size, overlap_genes_count, Precision, Recall, F_score) %>%
  mutate(Mapping_state = case_when(F_score >= Perfect_F_Cut ~ "Perfect_Match", Recall >= Perfect_F_Cut ~ "Operon_is_Subset", Precision >= Perfect_F_Cut ~ "Operon_Contains_Module", overlap_genes_count >= minOverlapSize ~ "Partial Overlap", TRUE ~ "No_mapping")) %>%
  filter(Mapping_state != "No_mapping") %>% mutate(Mapping_state = factor(Mapping_state, levels = Mapping_order_op)) %>%
  group_by(Function_term) %>% arrange(Mapping_state, desc(F_score)) %>% slice(1) %>% ungroup() %>%
  right_join(Operon_all, by = "Function_term") %>%
  mutate(Type = "Operon", Mapping_state = replace_na(as.character(Mapping_state), "No_mapping"), Mapping_state = factor(Mapping_state, levels = Mapping_order_op))

inner_op <- Operon_Final %>% count(Type) %>% mutate(fraction = n/sum(n), percentage = round(fraction*100,1), ymax = cumsum(fraction), ymin = lag(ymax, default=0), label_pos = (ymax+ymin)/2)
outer_op <- Operon_Final %>% count(Type, Mapping_state) %>% mutate(Mapping_state = factor(Mapping_state, levels = Mapping_order_op)) %>% group_by(Type) %>% mutate(fraction = n/sum(n), percentage = round(fraction*100,1), ymax_rel = cumsum(fraction), ymin_rel = lag(ymax_rel, default=0)) %>% left_join(inner_op %>% select(Type, ymin_type = ymin, ymax_type = ymax), by = "Type") %>% mutate(ymin = ymin_type + (ymax_type - ymin_type)*ymin_rel, ymax = ymin_type + (ymax_type - ymin_type)*ymax_rel, label_pos = (ymax+ymin)/2) %>% ungroup()

Color_Map_op <- c("Perfect_Match"="firebrick4", "Operon_is_Subset"="darkkhaki", "Operon_Contains_Module"="cadetblue", "Partial Overlap"="cornsilk", "No_mapping"="grey50")

p_operon <- ggplot() +
  geom_rect(data=outer_op, aes(ymin=ymin, ymax=ymax, xmin=3.2, xmax=3.5, fill=Mapping_state), color="white", linewidth=0.3) + scale_fill_manual(values=Color_Map_op, guide="none") +
  new_scale_fill() + geom_rect(data=inner_op, aes(ymin=ymin, ymax=ymax, xmin=1, xmax=3, fill=Type), color="white", linewidth=0.4) + scale_fill_manual(values=c("Operon"="lightsalmon3"), guide="none") +
  geom_text(data=inner_op, aes(x=2, y=label_pos, label=paste0("Total ", Type, "s\n(n=", n, ")")), size=3.5, family="Liberation Sans", fontface="bold") +
  geom_text_repel(data=outer_op %>% filter(percentage >= 4), aes(x=3.3, y=label_pos, label=paste0(Mapping_state, "\n(n=", n, ", ", percentage, "%)")), size=3.5, family="Liberation Sans", fontface="bold", min.segment.length=0, force=5, direction="y", segment.size=0.4, segment.color="grey50", nudge_x=NUDGE, max.overlaps=Inf) +
  coord_polar(theta="y") + xlim(1, XMAX) + theme_void() +
  labs(title = "B. Operon-centric Mapping State", subtitle = "How completely are Operons captured?") +
  theme(plot.title = element_text(hjust=0.5, face="bold", size=12), plot.subtitle = element_text(hjust=0.5, size=10, color="grey30", margin=margin(b=10)))

# ==============================================================================
# Part 3: regulon view 
# ==============================================================================
message(">>> Processing the regulon view...")
Mapping_order_reg <- c("Perfect_Match", "Regulon_is_Subset", "Regulon_Contains_Module", "Partial Overlap", "No_mapping")

Regulon_all <- All_Annotations %>% filter(Type == "Regulon") %>% select(Function_term) %>% distinct()
Regulon_Final <- Module2Function %>% filter(Type == "Regulon") %>%
  select(Id, Function_term, Term_size, overlap_genes_count, Precision, Recall, F_score) %>%
  mutate(Mapping_state = case_when(F_score >= Perfect_F_Cut ~ "Perfect_Match", Recall >= Perfect_F_Cut ~ "Regulon_is_Subset", Precision >= Perfect_F_Cut ~ "Regulon_Contains_Module", overlap_genes_count >= minOverlapSize ~ "Partial Overlap", TRUE ~ "No_mapping")) %>%
  filter(Mapping_state != "No_mapping") %>% mutate(Mapping_state = factor(Mapping_state, levels = Mapping_order_reg)) %>%
  group_by(Function_term) %>% arrange(Mapping_state, desc(F_score)) %>% slice(1) %>% ungroup() %>%
  right_join(Regulon_all, by = "Function_term") %>%
  mutate(Type = "Regulon", Mapping_state = replace_na(as.character(Mapping_state), "No_mapping"), Mapping_state = factor(Mapping_state, levels = Mapping_order_reg))

inner_reg <- Regulon_Final %>% count(Type) %>% mutate(fraction = n/sum(n), percentage = round(fraction*100,1), ymax = cumsum(fraction), ymin = lag(ymax, default=0), label_pos = (ymax+ymin)/2)
outer_reg <- Regulon_Final %>% count(Type, Mapping_state) %>% mutate(Mapping_state = factor(Mapping_state, levels = Mapping_order_reg)) %>% group_by(Type) %>% mutate(fraction = n/sum(n), percentage = round(fraction*100,1), ymax_rel = cumsum(fraction), ymin_rel = lag(ymax_rel, default=0)) %>% left_join(inner_reg %>% select(Type, ymin_type = ymin, ymax_type = ymax), by = "Type") %>% mutate(ymin = ymin_type + (ymax_type - ymin_type)*ymin_rel, ymax = ymin_type + (ymax_type - ymin_type)*ymax_rel, label_pos = (ymax+ymin)/2) %>% ungroup()

Color_Map_reg <- c("Perfect_Match"="firebrick4", "Regulon_is_Subset"="darkkhaki", "Regulon_Contains_Module"="cadetblue", "Partial Overlap"="cornsilk", "No_mapping"="grey50")

p_regulon <- ggplot() +
  geom_rect(data=outer_reg, aes(ymin=ymin, ymax=ymax, xmin=3.2, xmax=3.5, fill=Mapping_state), color="white", linewidth=0.3) + scale_fill_manual(values=Color_Map_reg, guide="none") +
  new_scale_fill() + geom_rect(data=inner_reg, aes(ymin=ymin, ymax=ymax, xmin=1, xmax=3, fill=Type), color="white", linewidth=0.4) + scale_fill_manual(values=c("Regulon"="dodgerblue4"), guide="none") +
  geom_text(data=inner_reg, aes(x=2, y=label_pos, label=paste0("Total ", Type, "s\n(n=", n, ")")), size=3.5, family="Liberation Sans", fontface="bold") +
  geom_text_repel(data=outer_reg %>% filter(percentage >= 4), aes(x=3.3, y=label_pos, label=paste0(Mapping_state, "\n(n=", n, ", ", percentage, "%)")), size=3.5, family="Liberation Sans", fontface="bold", min.segment.length=0, force=5, direction="y", segment.size=0.4, segment.color="grey50", nudge_x=NUDGE, max.overlaps=Inf) +
  coord_polar(theta="y") + xlim(1, XMAX) + theme_void() +
  labs(title = "C. Regulon-centric Mapping State", subtitle = "How completely are Regulons captured?") +
  theme(plot.title = element_text(hjust=0.5, face="bold", size=12), plot.subtitle = element_text(hjust=0.5, size=10, color="grey30", margin=margin(b=10)))

# ==============================================================================
# Part 4: combine and export (patchwork)
# ==============================================================================
message(">>> Combining the three charts with patchwork...")

# arrange the three charts side by side with an overall title
combined_plot <- p_module + p_operon + p_regulon + 
  plot_layout(ncol = 3) +
  plot_annotation(
    title = "Comprehensive Mapping Evaluation of Core-Network Modules",
    theme = theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5, margin = margin(b = 6)))
  )

# save as a wide high-resolution PDF
W_IN <- as.numeric(Sys.getenv("W_IN", "10.3")); H_IN <- as.numeric(Sys.getenv("H_IN", "4.6"))  # 10.3 in wide (was 24 x 8): at 7.2 in print width the 10-pt labels stay >= 7 pt; titles 12 pt, subtitles 10 pt, inner labels for types >= 8 %
output_pdf <- file.path(out_dir, "Figure4.pdf")
ggsave(output_pdf, plot = combined_plot, width = W_IN, height = H_IN, device = cairo_pdf)
ggsave(file.path(out_dir, "Figure4.png"), plot = combined_plot, width = W_IN, height = H_IN, dpi = 300, device = ragg::agg_png)

message(">>> Done. Three-ring figure saved to: ", output_pdf)