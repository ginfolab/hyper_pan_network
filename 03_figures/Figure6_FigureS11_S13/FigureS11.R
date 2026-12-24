# Figure S11: log(Q_c) against log(unit size) for the 152 units with at least five genes in the 106 datasets, with the least-squares line.
# The slope k is the exponent used to size-normalise Q_c in Figure 6.
# Usage: Rscript FigureS11.R <Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv> <units_666_genes.csv> <out.png>
suppressMessages(library(ggplot2))
a <- commandArgs(TRUE)
q <- read.csv(a[1])[, c("Dataset", "Community", "Modularity")]; u <- read.csv(a[2]); q$Size <- u$n[match(q$Community, u$unit)]
q <- q[!is.na(q$Modularity) & q$Modularity > 0 & q$Size >= 5, ]
fit <- lm(log(Modularity) ~ log(Size), data = q); k <- coef(fit)[2]; b <- coef(fit)[1]
cat(sprintf("%d unit-dataset pairs, %d units; k = %.4f, intercept = %.3f, R2 = %.3f\n", nrow(q), length(unique(q$Community)), k, b, summary(fit)$r.squared))
p <- ggplot(q, aes(log(Size), log(Modularity))) + geom_point(alpha = 0.6, color = "#2b5c8f", size = 2) +
  geom_smooth(method = "lm", formula = y ~ x, color = "#d95f02", fill = "#fdb462", se = TRUE, linewidth = 1) +
  theme_bw(base_size = 14) + theme(panel.grid.minor = element_blank(), axis.title = element_text(face = "bold")) +
  labs(x = expression(bold(log(Unit~size))), y = expression(bold(log(Raw~modularity~Q[c])))) +
  annotate("text", x = min(log(q$Size)) + 0.5, y = max(log(q$Modularity)) + 0.55, parse = TRUE, size = 4.5, color = "#d95f02", hjust = 0,
           label = paste0("log(Q[c]) == ", sprintf("%.3f", k), " * log(Size) ", ifelse(b >= 0, "+ ", "- "), sprintf("%.3f", abs(b))))
ggsave(a[3], p, width = 7.2, height = 5.5, dpi = 400)
