# Figure S6: universality and hyperedge structure of the submodules
# A  universality of the genes of each submodule; the submodules of one parent module share a row and its colour;
#    row names give the parent, its gene count and its number of submodules, in the parent colour (the key for B and C)
# B  unit size vs number of within-unit (closed) hyperedges; submodules coloured by parent (no labels), other modules grey
# C  maximal vs closed within-unit hyperedges; same colouring; dashed line y = x
# Run: Rscript FigureS6.R   (writes FigureS6.png)
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(ggrepel); library(patchwork); library(readxl) })
base_path <- Sys.getenv("PAN_BASE", "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli")
units_xlsx <- Sys.getenv("UNITS_XLSX", file.path(base_path, "Modules_Submodules_Groups.xlsx"))
out_png <- Sys.getenv("OUT_PNG", "FigureS6.png")
gp <- function(f) file.path(base_path, "Gephi", f)
pt <- ggplot2::.pt

# ---- inputs -----------------------------------------------------------------------------
tg  <- readRDS(gp("target_gene_list_final.RDS"))                  # genes of the 11 largest modules with their universality (Weight)
mc  <- readRDS(gp("Module_Itemset_Counts_U15.RDS"))               # per module: within-module closed / maximal hyperedges (U >= 15)
cl  <- readRDS(gp("Closed_Itemset2MG_relation_U15.RDS"))
mx  <- readRDS(gp("Maximal_Itemset2MG_relation_U15.RDS"))
mn  <- readRDS(gp("Module_relation_node1.RDS"))
cols <- readRDS(gp("Module_color_mapping.RDS")) %>% filter(grepl("^S1_M", Module)) %>% select(Parent = Module, color = color_mapping)
units <- read_excel(units_xlsx, sheet = "Units_666")
su <- units %>% filter(is_submodule) %>% select(unit, Parent = Module, genes) %>% separate_rows(genes, sep = ";") %>% rename(Gene = genes)
split_parents <- unique(su$Parent)

# ---- within-submodule hyperedges: a parent's within-module hyperedge counts for a submodule when all its genes lie in it
g2s <- setNames(su$unit, su$Gene)
sub_count <- function(tab, name) {
  t <- tab %>% filter(Is_in_MG == "within_module", Id %in% split_parents)
  u <- vapply(strsplit(t$Itemsets, ","), function(v) { x <- unique(g2s[v]); if (length(x) == 1 && !is.na(x)) x else NA_character_ }, "")
  tibble(unit = u) %>% filter(!is.na(unit)) %>% count(unit, name = name)
}
subs <- su %>% count(unit, Parent, name = "size") %>%
  left_join(sub_count(cl, "Closed"), by = "unit") %>% left_join(sub_count(mx, "Maximal"), by = "unit") %>%
  mutate(across(c(Closed, Maximal), ~ coalesce(.x, 0L))) %>% left_join(cols, by = "Parent") %>%
  mutate(short = sub("^Module_", "", unit))                     # label, e.g. 5_S1
others <- mc %>% filter(!Id %in% split_parents) %>%
  left_join(mn %>% filter(Module_type == "S1") %>% distinct(Id, Module_size), by = "Id") %>%
  transmute(size = Module_size, Closed = Closed_Count, Maximal = Maximal_Count)
stopifnot(nrow(others) == 606, nrow(subs) == 60)

# ---- A: densities computed per submodule (R density, default bandwidth), drawn as ridgelines
par_order <- tg %>% distinct(Module, Module_s) %>% mutate(n = as.integer(sub(".*\\((\\d+)\\)", "\\1", Module_s))) %>% arrange(n)
n_sub <- su %>% distinct(Parent, unit) %>% count(Parent, name = "n_sub")
row_lab <- par_order %>% transmute(Parent = Module, name = sub("S1_M", "Module_", Module),
                                   counts = paste0(n, " genes, ", n_sub$n_sub[match(Module, n_sub$Parent)], " submodules"))
ga <- su %>% inner_join(tg %>% select(Gene = id, U = Weight), by = "Gene")
stopifnot(nrow(ga) == nrow(su))
xg <- seq(0, 100, length.out = 512)
dens <- ga %>% group_by(unit, Parent) %>% group_modify(function(d, k) {
  de <- density(d$U, from = 0, to = 100, n = 512); tibble(x = de$x, d = de$y) }) %>% ungroup()
row_y <- setNames(seq_along(par_order$Module), par_order$Module)
# each curve scaled to its own peak (0.85 row spacings), so a 3-gene submodule does not flatten the rest
dens <- dens %>% group_by(unit) %>% mutate(h = 0.85 * d / max(d)) %>% ungroup() %>%
  mutate(y0 = row_y[Parent]) %>% left_join(cols, by = "Parent")
peaks <- dens %>% group_by(unit) %>% slice_max(d, n = 1, with_ties = FALSE) %>% ungroup() %>%
  mutate(label = sub("^Module_\\d+_", "", unit))                 # S1, S2 ... (the row names the parent)
colmap <- setNames(cols$color, cols$Parent)
name_pt <- 8; count_pt <- name_pt - 3                             # count line 3 pt smaller than the name
dk <- function(col, f = 0.55) grDevices::rgb(t(grDevices::col2rgb(col) * f) / 255)   # darker shade of each colour, for text
labmap <- setNames(dk(cols$color), cols$Parent)

ttl  <- element_text(size = 10, face = "bold", hjust = 0.5)
base <- theme_bw(base_size = 9) + theme(plot.title = ttl, axis.title = element_text(size = 10), axis.text = element_text(size = 8),
                                       panel.grid.minor = element_blank())
pA <- ggplot() +
  geom_ribbon(data = dens, aes(x = x, ymin = y0, ymax = y0 + h, group = unit, fill = Parent), alpha = 0.35, colour = NA) +
  geom_line(data = dens, aes(x = x, y = y0 + h, group = unit, colour = Parent), linewidth = 0.35) +
  scale_fill_manual(values = colmap, guide = "none") + scale_colour_manual(values = colmap, guide = "none") +
  # row names: centred in the middle of each row band, left of the panel, in the parent colour (the key for B and C)
  geom_text(data = row_lab %>% mutate(y = row_y[Parent] + 0.42), aes(x = -4, y = y + 0.21, label = name, colour = I(labmap[Parent])),
            hjust = 1, size = name_pt / pt, fontface = "bold") +
  geom_text(data = row_lab %>% mutate(y = row_y[Parent] + 0.42), aes(x = -4, y = y - 0.21, label = counts, colour = I(labmap[Parent])),
            hjust = 1, size = count_pt / pt, fontface = "bold") +
  coord_cartesian(xlim = c(0, 100), clip = "off") +
  scale_y_continuous(breaks = row_y, labels = NULL, expand = expansion(add = c(0.15, 0.75))) +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  labs(title = "Universality", x = "Universality", y = NULL) +
  base + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.3),
               axis.ticks.y = element_blank(), plot.margin = margin(5.5, 5.5, 5.5, 78))

pB <- ggplot() +
  geom_point(data = others, aes(size, Closed), colour = "grey88", size = 1.2) +
  geom_point(data = subs, aes(size, Closed, colour = Parent), size = 1.2) +
  scale_colour_manual(values = colmap, guide = "none") +
  scale_y_log10(labels = scales::label_comma()) +
  labs(title = "Size vs hyperedges", x = "Unit size (genes)", y = "Closed hyperedges") + base

pC <- ggplot() +
  geom_abline(intercept = 0, slope = 1, colour = "grey40", linetype = "dashed", linewidth = 0.4) +
  geom_point(data = others, aes(Maximal, Closed), colour = "grey88", size = 1.2) +
  geom_point(data = subs, aes(Maximal, Closed, colour = Parent), size = 1.2) +
  scale_colour_manual(values = colmap, guide = "none") +
  scale_x_continuous(trans = "log1p", breaks = c(0, 10, 100, 1000), labels = scales::label_comma(), expand = expansion(mult = c(0.04, 0.12))) +
  scale_y_continuous(trans = "log1p", breaks = c(0, 10, 100, 1000, 10000, 100000), labels = scales::label_comma()) +
  labs(title = "Closed vs maximal", x = "Maximal hyperedges", y = "Closed hyperedges") + base

p <- (pA + pB + pC) + plot_layout(widths = c(0.78, 1, 1)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 11, face = "bold"))
W <- 7.2; H <- 7.2 * 538 / 941                                      # same aspect as the original figure
ggsave(out_png, p, width = W, height = H, dpi = 400, bg = "white")
cat("submodules:", nrow(subs), "| other modules:", nrow(others), "| closed max", max(subs$Closed), "| maximal max", max(subs$Maximal), "\n")
