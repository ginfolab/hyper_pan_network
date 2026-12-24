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
XMAX <- 5.2  # radial limit; the rings end at 3.5
PANEL_IN <- 10.3 / 3; IN2R <- (XMAX - 1) / (0.4 * PANEL_IN)  # radial data units per inch (coord_polar draws the limit at 0.4 of the panel side)
# Labels outside the rings: X, Y = centre of the label in inches from the centre of the pie; at = where the leader line starts (0-1, clockwise from the top); r = radius of that point
polar <- function(X, Y) data.frame(px = 1 + sqrt(X^2 + Y^2) * IN2R, py = (atan2(X, Y) / (2 * pi)) %% 1)
outside_labels <- function(lab, at, X, Y, r = 3.35) {
  p <- polar(X, Y); d <- data.frame(lab = lab, x = r, y = at, nx = p$px - r, ny = p$py - at)
  geom_text_repel(data = d, aes(x = x, y = y, label = lab), nudge_x = d$nx, nudge_y = d$ny, force = 0, force_pull = 0, max.iter = 0, box.padding = 0.08, point.padding = 0, min.segment.length = 0, segment.size = 0.4, segment.color = "grey30", size = 3.5, lineheight = 1, family = "Liberation Sans", fontface = "bold", max.overlaps = Inf, seed = 1)
}
radial <- function() list(coord_polar(theta = "y", clip = "off"), scale_x_continuous(limits = c(1, XMAX), oob = scales::oob_keep), scale_y_continuous(limits = c(0, 1), oob = scales::oob_keep, expand = c(0, 0)), theme_void())
mid <- function(d, state) d$label_pos[as.character(d$Mapping_state) == state]
lab_of <- function(d, state, pct = TRUE) { k <- d[as.character(d$Mapping_state) == state, ]; paste0(state, "\n(n=", k$n, if (pct) paste0(", ", k$percentage, "%"), ")") }
Perfect_F_Cut  <- 0.8  
minOverlapSize <- as.numeric(Sys.getenv("MIN_OVERLAP", "2"))  # every match needs at least two shared genes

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
    overlap_genes_count < minOverlapSize ~ "No_mapping",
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
  geom_text(data=cbind(inner_mod %>% ungroup() %>% filter(Type == "Operon"), polar(0.12, -0.285)), aes(x=px, y=py, label=paste0(Type, "\n(n=", n, ", ", percentage, "%)")), size=3.5, lineheight=1, family="Liberation Sans", fontface="bold") +
  outside_labels(lab = c(lab_of(filter(outer_mod, Type == "Operon"), "Perfect_Match", FALSE), lab_of(filter(outer_mod, Type == "Operon"), "Module_is_Subset", FALSE)),
                 at = c(0.10, mid(filter(outer_mod, Type == "Operon"), "Module_is_Subset")), X = c(1.05, 0.22), Y = c(1.12, -1.15)) +
  outside_labels(lab = with(filter(ungroup(inner_mod), Type %in% c("RC_strict", "No_mapping")), paste0(Type, "\n(n=", n, ", ", percentage, "%)")),
                 at = c(inner_mod$label_pos[inner_mod$Type == "RC_strict"], 0.92), X = c(-1.18, -0.95), Y = c(-0.95, 1.12), r = c(2.5, 3.35)) +
  radial() +
  labs(tag = "A") + theme(plot.tag = element_text(face="bold", size=15), plot.tag.position = c(0.03, 0.97))

# ==============================================================================
# Part 2: operon view 
# ==============================================================================
message(">>> Processing the operon view...")
Mapping_order_op <- c("Perfect_Match", "Operon_is_Subset", "Operon_Contains_Module", "Partial Overlap", "No_mapping")

Operon_all <- All_Annotations %>% filter(Type == "Operon") %>% select(Function_term) %>% distinct()
Operon_Final <- Module2Function %>% filter(Type == "Operon") %>%
  select(Id, Function_term, Term_size, overlap_genes_count, Precision, Recall, F_score) %>%
  mutate(Mapping_state = case_when(overlap_genes_count < minOverlapSize ~ "No_mapping", F_score >= Perfect_F_Cut ~ "Perfect_Match", Recall >= Perfect_F_Cut ~ "Operon_is_Subset", Precision >= Perfect_F_Cut ~ "Operon_Contains_Module", overlap_genes_count >= minOverlapSize ~ "Partial Overlap", TRUE ~ "No_mapping")) %>%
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
  geom_text(data=inner_op, aes(x=2, y=label_pos, label=paste0("Total ", Type, "s\n(n=", n, ")")), size=3.5, lineheight=1, family="Liberation Sans", fontface="bold", color="black") +
  outside_labels(lab = sapply(c("Perfect_Match", "Operon_is_Subset", "Operon_Contains_Module", "Partial Overlap", "No_mapping"), lab_of, d = outer_op), at = c(0.10, mid(outer_op, "Operon_is_Subset"), mid(outer_op, "Operon_Contains_Module"), mid(outer_op, "Partial Overlap"), 0.90), X = c(1.02, 1.0, 0.0, -0.95, -1.02), Y = c(1.12, -1.0, -1.45, -1.0, 1.12)) +
  radial() +
  labs(tag = "B") + theme(plot.tag = element_text(face="bold", size=15), plot.tag.position = c(0.03, 0.97))

# ==============================================================================
# Part 3: regulon view 
# ==============================================================================
message(">>> Processing the regulon view...")
Mapping_order_reg <- c("Perfect_Match", "Regulon_is_Subset", "Regulon_Contains_Module", "Partial Overlap", "No_mapping")

Regulon_all <- All_Annotations %>% filter(Type == "Regulon") %>% select(Function_term) %>% distinct()
Regulon_Final <- Module2Function %>% filter(Type == "Regulon") %>%
  select(Id, Function_term, Term_size, overlap_genes_count, Precision, Recall, F_score) %>%
  mutate(Mapping_state = case_when(overlap_genes_count < minOverlapSize ~ "No_mapping", F_score >= Perfect_F_Cut ~ "Perfect_Match", Recall >= Perfect_F_Cut ~ "Regulon_is_Subset", Precision >= Perfect_F_Cut ~ "Regulon_Contains_Module", overlap_genes_count >= minOverlapSize ~ "Partial Overlap", TRUE ~ "No_mapping")) %>%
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
  geom_text(data=inner_reg, aes(x=2, y=label_pos, label=paste0("Total ", Type, "s\n(n=", n, ")")), size=3.5, lineheight=1, family="Liberation Sans", fontface="bold", color="white") +
  outside_labels(lab = sapply(c("Perfect_Match", "Regulon_Contains_Module", "Partial Overlap", "No_mapping"), lab_of, d = outer_reg), at = c(mid(outer_reg, "Perfect_Match"), 0.44, mid(outer_reg, "Partial Overlap"), 0.90), X = c(0.88, 0.45, -1.15, -0.95), Y = c(1.15, -1.17, -0.95, 1.12)) +
  radial() +
  labs(tag = "C") + theme(plot.tag = element_text(face="bold", size=15), plot.tag.position = c(0.03, 0.97))

# ==============================================================================
# Part 4: combine and export (patchwork)
# ==============================================================================
message(">>> Combining the three charts with patchwork...")

# arrange the three charts side by side
combined_plot <- p_module + p_operon + p_regulon + plot_layout(ncol = 3)

# save as a wide high-resolution PDF
W_IN <- as.numeric(Sys.getenv("W_IN", "10.3")); H_IN <- as.numeric(Sys.getenv("H_IN", "3.5"))  # 10.3 in wide (was 24 x 8): at 7.2 in print width the 10-pt labels stay >= 7 pt; inner labels for types >= 8 %
output_pdf <- file.path(out_dir, "Figure4.pdf")
ggsave(output_pdf, plot = combined_plot, width = W_IN, height = H_IN, device = cairo_pdf)
ggsave(file.path(out_dir, "Figure4.png"), plot = combined_plot, width = W_IN, height = H_IN, dpi = 300, bg = "white", device = ragg::agg_png)

message(">>> Done. Three-ring figure saved to: ", output_pdf)
