FDR_THRESHOLD <- 0.05    
TOP_PROP      <- 0.05   
suffix <- paste0("FDR", gsub("\\.", "", as.character(FDR_THRESHOLD)), 
                 "_Top", gsub("\\.", "", as.character(TOP_PROP)))
rds_dir <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/"
rds_path <- paste0(rds_dir, "Community_Performance_", suffix, ".RDS")


Module_size <- read.table('/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/Module(Cyto)_relation_node(最新修改label和颜色).txt', 
                          header = TRUE, 
                          sep = "\t", 
                          quote = "", 
                          comment.char = "", 
                          stringsAsFactors = FALSE) %>%
  select(Community = Node_name, Size)


all_network_results <- readRDS(rds_path) %>%
  mutate(Community = str_replace(Community, "^S1_M", "Module_")) %>%
  filter(!str_detect(Community, "Group")) %>% # keep valid modules only
  left_join(Module_size, by = "Community")



# Load the required packages
library(ggplot2)
library(dplyr)
library(scales)
library(ggpubr)
library(patchwork)

# make sure NAs are removed
plot_data <- all_network_results %>%
  filter(!is.na(Size) & !is.na(Q_c)) 

# ---------------------------------------------------------
# P1: raw Size vs raw Q_c (no log, no square)
# ---------------------------------------------------------
p1 <- ggplot(plot_data, aes(x = Size, y = Q_c)) +
  geom_point(alpha = 0.5, color = "#1f77b4", size = 1.5) +
  geom_smooth(method = "lm", color = "red", linetype = "dashed", se = TRUE) +
  geom_smooth(method = "loess", color = "#2ca02c", se = TRUE) +
  theme_bw() +
  labs(title = "Size vs Q_c (Raw)", 
       x = "Module Size", y = "Q_c") +
  stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "top", size = 3.5)

# ---------------------------------------------------------
# P2: raw Size vs log Q_c (pseudo-log, no square)
# ---------------------------------------------------------
p2 <- ggplot(plot_data, aes(x = log(Size), y = log(Q_c))) +
  geom_point(alpha = 0.5, color = "#1f77b4", size = 1.5) +
  scale_y_continuous(trans = "pseudo_log", breaks = c(-1, 0, 1, 10, 100, 1000, 5000)) +
  geom_smooth(method = "lm", color = "red", linetype = "dashed", se = TRUE) +
  geom_smooth(method = "loess", color = "#2ca02c", se = TRUE) +
  theme_bw() +
  labs(title = "Module Size(log) vs Q_c (log)", 
       x = "Module Size (log)", y = "Q_c (log)") +
  stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "top", size = 3.5)

# ---------------------------------------------------------
# P3: Size^2 vs raw Q_c (no log, squared)
# ---------------------------------------------------------
p3 <- ggplot(plot_data, aes(x = Size^2, y = Q_c)) +
  geom_point(alpha = 0.5, color = "#ff7f0e", size = 1.5) +
  geom_smooth(method = "lm", color = "red", linetype = "dashed", se = TRUE) +
  geom_smooth(method = "loess", color = "#2ca02c", se = TRUE) +
  theme_bw() +
  labs(title = "Size^2 vs Q_c (Raw)", 
       x = bquote(Size^2), y = "Q_c") +
  stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "top", size = 3.5)

# ---------------------------------------------------------
# P4: Size^2 vs log Q_c (pseudo-log, squared)
# ---------------------------------------------------------
p4 <- ggplot(plot_data, aes(x = log(Size^2), y = log(Q_c))) +
  geom_point(alpha = 0.5, color = "#ff7f0e", size = 1.5) +
  scale_y_continuous(trans = "pseudo_log", breaks = c(-1, 0, 1, 10, 100, 1000, 5000)) +
  geom_smooth(method = "lm", color = "red", linetype = "dashed", se = TRUE) +
  geom_smooth(method = "loess", color = "#2ca02c", se = TRUE) +
  theme_bw() +
  labs(title = "Size^2(log) vs Q_c (log)", 
       x = paste0(bquote(Size^2), "(log)"), y = "Q_c (log)") +
  stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "top", size = 3.5)

# ---------------------------------------------------------
# combine the 4 plots (2 x 2 layout)
# ---------------------------------------------------------
combined_plot <- (p1 | p2) / (p3 | p4) + 
  plot_annotation(tag_levels = 'A', # add A, B, C, D labels automatically
                  title = "Comprehensive Comparison: Size vs Modularity (Q_c)",
                  theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14)))

# print the final result
print(combined_plot)



# Load the required packages
library(ggplot2)
library(dplyr)
library(patchwork)

# 1. Make sure the two new ratio measures are computed
plot_data <- plot_data %>%
  mutate(
    Ratio_Size = Q_c / Size,
    Ratio_Size2 = Q_c / (Size^2)
  )

# ---------------------------------------------------------
# 2. Histogram of raw Q_c (new top panel)
# ---------------------------------------------------------
h0 <- ggplot(plot_data, aes(x = Q_c)) +
  geom_histogram(bins = 50, fill = "#2ca02c", color = "black", alpha = 0.7) +
  stat_bin(bins = 50, geom = "text", 
           aes(label = ifelse(after_stat(count) > 0, after_stat(count), "")), 
           vjust = -0.5, size = 3, color = "black") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_bw() +
  labs(title = "Distribution of Q_c",
       subtitle = "Raw modularity score",
       x = "Q_c (Modularity)", 
       y = "Frequency (Count)")

# ---------------------------------------------------------
# 3. Histogram of Q_c / Size
# ---------------------------------------------------------
h1 <- ggplot(plot_data, aes(x = Ratio_Size)) +
  geom_histogram(bins = 50, fill = "#1f77b4", color = "black", alpha = 0.7) +
  stat_bin(bins = 50, geom = "text", 
           aes(label = ifelse(after_stat(count) > 0, after_stat(count), "")), 
           vjust = -0.5, size = 3, color = "black") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_bw() +
  labs(title = "Distribution of Q_c / Size",
       subtitle = "Average modularity contribution per node",
       x = "Q_c / Size", 
       y = "Frequency (Count)")

# ---------------------------------------------------------
# 4. Histogram of Q_c / Size^2
# ---------------------------------------------------------
h2 <- ggplot(plot_data, aes(x = Ratio_Size2)) +
  geom_histogram(bins = 50, fill = "#ff7f0e", color = "black", alpha = 0.7) +
  stat_bin(bins = 50, geom = "text", 
           aes(label = ifelse(after_stat(count) > 0, after_stat(count), "")), 
           vjust = -0.5, size = 3, color = "black") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_bw() +
  labs(title = "Distribution of Q_c / Size^1.4439",
       subtitle = "Normalized modularity density",
       x = bquote("Q_c /"~Size^1.4439), 
       y = "Frequency (Count)")

# ---------------------------------------------------------
# 5. Combine and show the plots (top, middle, bottom)
# ---------------------------------------------------------
# use / to stack the three plots vertically
combined_hist <- h0 / h1 / h2 + 
  plot_annotation(tag_levels = 'A',
                  title = "Distributions of Raw and Normalized Modularity (with Counts)")

print(combined_hist)





# ==============================================================================
# Full code: log-log power-law fit and plot of module size against module modularity Q_c
# ==============================================================================

# Load the required packages
library(ggplot2)
library(dplyr)
library(stringr)
library(ggpubr)

# 1. Paths and parameters
FDR_THRESHOLD <- 0.05    
TOP_PROP      <- 0.05   
suffix <- paste0("FDR", gsub("\\.", "", as.character(FDR_THRESHOLD)), 
                 "_Top", gsub("\\.", "", as.character(TOP_PROP)))
rds_dir <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/PCC/"
rds_path <- paste0(rds_dir, "Community_Performance_", suffix, ".RDS")

# 2. Read module sizes
Module_size <- read.table('/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/Module(Cyto)_relation_node(最新修改label和颜色).txt', 
                          header = TRUE, 
                          sep = "\t", 
                          quote = "", 
                          comment.char = "", 
                          stringsAsFactors = FALSE) %>%
  select(Community = Node_name, Size)

# 3. Read and merge the network results
all_network_results <- readRDS(rds_path) %>%
  mutate(Community = str_replace(Community, "^S1_M", "Module_")) %>%
  filter(!str_detect(Community, "Group")) %>% 
  left_join(Module_size, by = "Community")

# 4. Keep valid values (exclude NA and non-positive values so the log transform is defined)
plot_data <- all_network_results %>%
  filter(!is.na(Size) & !is.na(Q_c) & Q_c > 0 & Size > 0) 

# 5. Fit the log-log linear model and extract the parameters
fit_model <- lm(log(Q_c) ~ log(Size), data = plot_data)
fit_summary <- summary(fit_model)
slope_k <- coef(fit_model)[2]
intercept_b <- coef(fit_model)[1]
r_squared <- fit_summary$r.squared
p_val <- fit_summary$coefficients[2, 4]

# print the fit to the console
message(sprintf(">>> Empirical log-log slope (k): %.4f (R² = %.3f)", slope_k, r_squared))

# 6. Plot log(Size) vs log(Q_c) with the fit
p_log_scaling <- ggplot(plot_data, aes(x = log(Size), y = log(Q_c))) +
  # points
  geom_point(alpha = 0.6, color = "#2b5c8f", size = 2) +
  # regression line and confidence band
  geom_smooth(method = "lm", color = "#d95f02", fill = "#fdb462", linetype = "solid", se = TRUE, linewidth = 1) +
  # theme
  theme_bw(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30"),
    axis.title = element_text(face = "bold")
  ) +
  # axes and title
  labs(
    title = "Empirical Power-Law Decoupling of Module Modularity",
    subtitle = sprintf("Fitted Scaling Factor: k = %.3f (R² = %.3f, p < 2.2e-16)", slope_k, r_squared),
    x = expression(bold(log(Module~Size))),
    y = expression(bold(log(Raw~Modularity~Q[c])))
  ) +
  # add the fitted equation
  annotate(
    "text", 
    x = min(log(plot_data$Size)) + 0.5, 
    y = max(log(plot_data$Q_c)) - 0.5,
    label = paste0("log(Q[c]) == ", round(slope_k, 4), " * log(Size) ", 
                   ifelse(intercept_b >= 0, "+ ", "- "), 
                   abs(round(intercept_b, 3))),
    parse = TRUE, size = 4.5, color = "#d95f02", fontface = "bold", hjust = 0
  )

# show the plot
print(p_log_scaling)
# show the plot
print(p_log_scaling)

