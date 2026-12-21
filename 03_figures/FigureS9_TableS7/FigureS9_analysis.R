# Figure S9A/S9B and their statistics with the Figure 6 clades (36/43/27) and regions.
# Usage: Rscript FigureS9_analysis.R <New_Escherichia_coli folder> [output folder]
# Inputs (under the base folder):
#   FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv   (152 units x 106 datasets; edge strengths, Q_c)
#   FigureS9B_scheme2/S9B_growth_partial_unit_strengths.csv                       (same, growth-axis partial correlations)
#   FigureS9B_scheme2/TableS1_cladefix_sample_counts.csv                          (sample count, K-12 coverage)
#   Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt, Unit_Region_Mapping_scheme2.txt
#   Figure6_scheme2_2026-12-17/Bootstrap_2026-12-19/Figure6_clade_stability_per_dataset.csv
#   Dataset_features_curated.csv                                                   (column `mapping` = mapping rate, %)
#   PCC/Raw_Weighted_7State_Top5PCT_withModularity_PCC1.csv, Module_Gene_Region_Annotation.RDS  (Figure S9A, original modules)
suppressMessages({library(data.table); library(dplyr); library(tidyr); library(stringr); library(lme4); library(lmerTest)
  library(ggplot2); library(patchwork); library(ggrepel)})
args <- commandArgs(TRUE); B <- if (length(args)) args[1] else "."; OUT <- if (length(args) > 1) args[2] else "."
f <- function(...) file.path(B, ...)
raw  <- fread(f("FigureS9B_scheme2/Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv"))
cl2  <- fread(f("Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt"))
ur2  <- fread(f("Figure6_scheme2_2026-12-17/Unit_Region_Mapping_scheme2.txt"))
cov  <- fread(f("FigureS9B_scheme2/TableS1_cladefix_sample_counts.csv"))
feat <- fread(f("Dataset_features_curated.csv"))
stab <- fread(f("Figure6_scheme2_2026-12-17/Bootstrap_2026-12-19/Figure6_clade_stability_per_dataset.csv"))

per_gene <- function(d) d[, `:=`(IM = 2*(d_S_IM + d_U_IM)/Valid_Nodes, IG = 2*(d_S_IG + d_U_IG)/Valid_Nodes,
                                 CG = 2*(d_S_CG + d_U_CG)/Valid_Nodes, Acc = d_Acc/Valid_Nodes)][]
paired <- function(d) {        # descriptive effect sizes across units (units share datasets: p-values not independent)
  m <- d[, lapply(.SD, mean), by = .(Community, Clade), .SDcols = c("IM","IG","CG","Acc")]
  w <- dcast(m, Community ~ Clade, value.var = c("IM","IG","CG","Acc")); w <- w[complete.cases(w)]
  r <- rbindlist(lapply(c("IM","IG","CG","Acc"), function(e) {
    x1 <- w[[paste0(e, "_Clade_1")]]; x2 <- w[[paste0(e, "_Clade_2")]]; dd <- x2 - x1; nz <- dd[dd != 0]; rk <- rank(abs(nz))
    wt <- suppressWarnings(wilcox.test(x2, x1, paired = TRUE, conf.int = TRUE, exact = FALSE))
    data.table(edge = e, n_units = length(dd), above_yx = sum(dd > 0), median_C1 = median(x1), median_C2 = median(x2),
               HL_shift = unname(wt$estimate), CI_low = wt$conf.int[1], CI_high = wt$conf.int[2],
               r_rank_biserial = (sum(rk[nz > 0]) - sum(rk[nz < 0])) / sum(rk), p = wt$p.value)
  }))
  r[, p_BH := p.adjust(p, "BH")][]
}
new <- copy(raw)[, c("Clade","Region","SubRegion") := NULL]
new <- merge(new, cl2, by = "Dataset"); new <- merge(new, ur2[, .(Community = Unit, Region, SubRegion)], by = "Community")
dsinfo <- merge(merge(merge(cl2, cov[, .(Dataset, Sample_Count, K12_cov = K12_genome_coverage_Recall)], by = "Dataset"),
                      feat[, .(Dataset, mapping)], by = "Dataset"),
                stab[, .(Dataset, stab_boot = stability_bootstrap_units, stab_sub = stability_subsample_datasets)], by = "Dataset")
dsinfo[, `:=`(K12c = as.numeric(scale(K12_cov)), mapz = as.numeric(scale(mapping)), log_n = log(Sample_Count))]
per_gene(new)
fit <- function(d, e, covars = TRUE) {
  d <- copy(d)[, Clade2 := as.integer(Clade == "Clade_2")][, log_size := log(Valid_Nodes)]
  fo <- as.formula(paste0("log1p(", e, ") ~ Clade2", if (covars) " + log_size + log_n + K12c + mapz" else "", " + (1|Community) + (1|Dataset)"))
  m <- suppressMessages(lmer(fo, data = d, REML = TRUE)); s <- summary(m)$coefficients; ci <- confint(m, parm = "Clade2", method = "Wald")
  data.table(edge = e, model = if (covars) "adjusted" else "clade only", fold = exp(s["Clade2","Estimate"]),
             fold_lo = exp(ci[1]), fold_hi = exp(ci[2]), p = s["Clade2","Pr(>|t|)"], n_obs = nrow(d),
             n_units = uniqueN(d$Community), n_datasets = uniqueN(d$Dataset))
}
mm <- function(d, scope) rbindlist(lapply(c("IM","IG","CG","Acc"), function(e) fit(d, e)))[, p_BH := p.adjust(p, "BH")][, scope := scope][]
obs <- new[Ratio_Silenced == 0 & Clade %in% c("Clade_1","Clade_2")]           # Ratio_Silenced == 0 <=> Valid_Nodes >= 3 and Q_c >= 0
obs <- merge(obs, dsinfo[, .(Dataset, K12c, mapz, log_n)], by = "Dataset")
R12 <- obs[Region %in% c("Region_1","Region_2")]
stable_ds <- dsinfo[pmin(stab_boot, stab_sub) >= 0.8, Dataset]
wil <- rbind(paired(R12)[, scope := "Regions 1-2"], paired(R12[Region=="Region_1"])[, scope := "Region_1"],
             paired(R12[Region=="Region_2"])[, scope := "Region_2"], paired(obs[Region=="Region_3"])[, scope := "Region_3"],
             paired(R12[Dataset %in% stable_ds])[, scope := "Regions 1-2, stable datasets"])[, analysis := "Wilcoxon, observed"]
mix <- rbind(mm(R12, "Regions 1-2"), mm(R12[Region=="Region_1"], "Region_1"), mm(R12[Region=="Region_2"], "Region_2"),
             mm(obs[Region=="Region_3"], "Region_3"), mm(R12[Dataset %in% stable_ds], "Regions 1-2, stable datasets"),
             rbindlist(lapply(c("IM","IG","CG","Acc"), function(e) fit(R12, e, FALSE)))[, p_BH := p.adjust(p, "BH")][, scope := "Regions 1-2"])[, analysis := "Mixed model, observed"]
gp <- fread(f("FigureS9B_scheme2/S9B_growth_partial_unit_strengths.csv"))
gp <- gp[Valid_Nodes >= 3 & Qc >= 0][, `:=`(Community = unit, IM = 2*IM/Valid_Nodes, IG = 2*IG/Valid_Nodes, CG = 2*CG/Valid_Nodes, Acc = Acc/Valid_Nodes)]
gp <- merge(gp[, .(Dataset, Community, Valid_Nodes, IM, IG, CG, Acc)], dsinfo[, .(Dataset, Clade, K12c, mapz, log_n)], by = "Dataset")
gp <- merge(gp, ur2[, .(Community = Unit, Region)], by = "Community")[Clade %in% c("Clade_1","Clade_2") & Region %in% c("Region_1","Region_2")]
gwil <- rbind(paired(gp)[, scope := "Regions 1-2"], paired(gp[Region=="Region_2"])[, scope := "Region_2"])[, analysis := "Wilcoxon, growth-partial"]
gmix <- rbind(mm(gp, "Regions 1-2"), mm(gp[Region=="Region_1"], "Region_1"), mm(gp[Region=="Region_2"], "Region_2"))[, analysis := "Mixed model, growth-partial"]
stats <- rbind(wil, gwil, mix, gmix, fill = TRUE); setcolorder(stats, c("analysis","scope","edge","model"))
fwrite(stats, file.path(OUT, "S9B_statistics_new_clades.csv"))

# ---- Figure S9B ----
st <- as.data.frame(R12) %>% group_by(Community, Clade, Region) %>%
  summarise(across(c(IM, IG, CG, Acc), list(mean = mean, sd = sd)), .groups = "drop") %>% mutate(across(ends_with("_sd"), ~ if_else(is.na(.), 0, .)))
ax <- st %>% pivot_wider(id_cols = c(Community, Region), names_from = Clade, values_from = -c(Community, Clade, Region)) %>%
  filter(!is.na(IM_mean_Clade_1) & !is.na(IM_mean_Clade_2)) %>% left_join(distinct(as.data.frame(R12)[, c("Community","Group")]), by = "Community")
fwrite(ax, file.path(OUT, "FigureS9B_new_clades_data.csv"))
pal <- c(Region_1 = "#7876B1", Region_2 = "#E18727")
panel <- function(e, lab = FALSE) {
  p <- ax %>% transmute(Community, Region, Group, x = .data[[paste0(e, "_mean_Clade_1")]], xs = .data[[paste0(e, "_sd_Clade_1")]],
                        y = .data[[paste0(e, "_mean_Clade_2")]], ys = .data[[paste0(e, "_sd_Clade_2")]])
  mx <- max(c(p$x, p$y, 5)) * 1.15
  g <- ggplot(p, aes(x, y)) + geom_abline(linetype = "dashed", color = "grey50", linewidth = 0.6) +
    geom_errorbar(aes(ymin = pmax(0, y - ys), ymax = pmin(mx, y + ys)), color = "grey75", width = 0, linewidth = 0.4, alpha = 0.5) +
    geom_errorbar(aes(xmin = pmax(0, x - xs), xmax = pmin(mx, x + xs)), orientation = "y", color = "grey75", width = 0, linewidth = 0.4, alpha = 0.5) +
    geom_point(aes(fill = Region, shape = Region), color = "#2C3E50", size = 2.6, stroke = 0.5, alpha = 0.85)
  if (lab) g <- g + geom_text_repel(data = filter(p, Group %in% "G1"), aes(label = Community), size = 2.6, color = "#C0392B", fontface = "bold",
                                    max.overlaps = 100, box.padding = 0.6, point.padding = 0.4, segment.color = "grey30", segment.size = 0.4, min.segment.length = 0, seed = 2026)
  g + scale_fill_manual(name = "Region (Figure 6):", values = pal, labels = c("Region 1", "Region 2")) +
    scale_shape_manual(name = "Region (Figure 6):", values = c(Region_1 = 21, Region_2 = 24), labels = c("Region 1", "Region 2")) +
    coord_fixed(xlim = c(0, mx), ylim = c(0, mx)) + labs(title = e, x = "Clade 1 (mean strength per gene)", y = "Clade 2 (mean strength per gene)") +
    theme_minimal() + theme(panel.border = element_rect(color = "#2C3E50", fill = NA, linewidth = 0.8),
      panel.grid.major = element_line(color = "grey92", linetype = "dotted"), panel.grid.minor = element_blank(),
      plot.title = element_text(size = 11, face = "bold", color = "#2C3E50", hjust = 0.5, margin = margin(b = 4)),
      axis.title = element_text(size = 9, face = "bold", color = "#2C3E50"), axis.text = element_text(size = 8, color = "grey30"), plot.margin = margin(4, 4, 4, 4))
}
pb <- ((panel("IM") + panel("IG", TRUE)) / (panel("CG") + panel("Acc"))) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.title = element_text(size = 9, face = "bold"), legend.text = element_text(size = 9))
pb <- pb + plot_annotation(title = "B. Edge strength per unit, Clade 1 vs Clade 2 (Regions 1 and 2)",
  subtitle = sprintf("Points are units (%d); bars are SD over datasets; dashed line y = x. Labels: units of group G1.", nrow(ax)),
  theme = theme(plot.title = element_text(size = 12, face = "bold", color = "#2C3E50", hjust = 0.5, margin = margin(b = 3)),
                plot.subtitle = element_text(size = 9, face = "italic", color = "grey40", hjust = 0.5, margin = margin(b = 6))))
ggsave(file.path(OUT, "FigureS9B_new_clades.png"), pb, width = 7.2, height = 7.6, dpi = 300, bg = "white", device = ragg::agg_png)

# ---- Figure S9A (original 617 modules and their regions; Figure 6 clade labels) ----
A <- as.data.table(readRDS(f("Module_Gene_Region_Annotation.RDS"))); msize <- A[!is.na(Module), .(n = uniqueN(Ec_clustid)), by = Module]
raw0 <- fread(f("PCC/Raw_Weighted_7State_Top5PCT_withModularity_PCC1.csv"))[, Clade := NULL]; raw0 <- merge(raw0, cl2, by = "Dataset")
lv <- c("Not cohesive", "Low (0-25%)", "Medium-Low (25-50%)", "Medium-High (50-75%)", "High (75-100%)")
rc <- raw0 %>% distinct(Community, Region) %>% left_join(rename(as.data.frame(msize), Community = Module), by = "Community") %>%
  group_by(Region) %>% summarise(Gene_Count = sum(n), .groups = "drop") %>% mutate(Width_A = 0.2 + 0.7 * Gene_Count / max(Gene_Count))
dc <- as.data.frame(raw0) %>% filter(!is.na(Region), !is.na(Clade))
q <- quantile(dc %>% filter(Ratio_Silenced == 0, Modularity > 0) %>% pull(Modularity), c(0, .25, .5, .75, 1), na.rm = TRUE)
dg <- dc %>% mutate(Modularity_Group = factor(case_when(Ratio_Silenced == 1 | is.na(Modularity) | Modularity <= 0 ~ lv[1],
    Modularity <= q[2] ~ lv[2], Modularity <= q[3] ~ lv[3], Modularity <= q[4] ~ lv[4], TRUE ~ lv[5]), levels = lv)) %>%
  count(Clade, Region, Modularity_Group, name = "Module_Count") %>% group_by(Clade, Region) %>%
  mutate(Total_Modules = sum(Module_Count), Proportion = Module_Count / Total_Modules,
         Label_Text = ifelse(Proportion > 0.05, sprintf("%.1f", Proportion * 100), ""), Dummy_X = "") %>% ungroup() %>% left_join(rc, by = "Region")
fwrite(dg, file.path(OUT, "FigureS9A_new_clades_data.csv"))
nn <- table(cl2$Clade)
dg <- dg %>% mutate(Region = factor(Region, c("Region_1","Region_2","Region_3"), c("Region 1","Region 2","Region 3")),
                    Clade = factor(Clade, names(nn), sprintf("Clade %s (n = %d)", 1:3, as.integer(nn))))
pa <- ggplot(dg, aes(Dummy_X, Proportion, fill = Modularity_Group)) +
  geom_col(aes(width = Width_A), position = "stack", color = "#2C3E50", linewidth = 0.4) +
  geom_text(aes(label = Label_Text, color = Modularity_Group), position = position_stack(vjust = 0.5), fontface = "bold", size = 2.7) +
  scale_color_manual(values = setNames(c("black", "black", "black", "white", "white"), lv), guide = "none") +
  facet_grid(Clade ~ Region, switch = "y") +
  scale_fill_manual(name = "Modularity quantiles:", values = setNames(c("#BDC3C7", "#AED6F1", "#5DADE2", "#2874A6", "#154360"), lv), drop = FALSE,
                    guide = guide_legend(nrow = 2, byrow = TRUE)) +
  scale_y_continuous(labels = function(x) x * 100, expand = c(0, 0)) +
  labs(x = NULL, y = "Proportion of modules (%)", title = "A. Composition of modules by modularity") +
  theme_minimal() + theme(strip.text.x = element_text(size = 10, face = "bold", color = "#2C3E50", margin = margin(b = 4)),
    strip.text.y.left = element_text(size = 9, face = "bold", color = "#2C3E50", angle = 90, margin = margin(r = 4)),
    axis.title.y = element_text(size = 10, face = "bold", color = "#2C3E50", margin = margin(r = 6)), axis.text.y = element_text(size = 8, color = "grey30"),
    panel.grid = element_blank(), panel.border = element_rect(color = "#2C3E50", fill = NA, linewidth = 0.7),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5, margin = margin(b = 8), color = "#2C3E50"),
    legend.title = element_text(size = 9, face = "bold"), legend.text = element_text(size = 8), plot.margin = margin(8, 6, 8, 8),
    axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
ggsave(file.path(OUT, "FigureS9A_new_clades.png"), pa, width = 7.2, height = 6.2, dpi = 300, bg = "white", device = ragg::agg_png)
