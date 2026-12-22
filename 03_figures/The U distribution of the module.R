library(dplyr)
library(ggplot2)
library(dplyr)
library(ggrepel) # use ggrepel to avoid overlapping text
Gene2U_original <- read.table("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/Escherichia_coli_single_network_node_U15Gephi.txt",header=T,sep="\t")
Gene2U <- Gene2U_original %>% select(Gene = id, Universality =  Weight, Module = Step_1)

Module2Size_original <- read.table('/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/Module(Cyto)_relation_node(without labels).txt', header=T, sep="\t")
Module2Size <- Module2Size_original %>% select(Module = Node, Module_size = Size)

Module_region <- read.table("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/Module_region.txt", header=T, sep="\t")



Module2gene_table <- Module2Size %>% left_join(Gene2U, by = "Module")  %>% left_join(Module_region, by = "Module") %>%
  select(Gene, Universality, Module, Module_size, Region)

base_region_colors <- c("Region_1"="#CC6195", 
                        "Region_2"="#9EA433", 
                        "Region_3"="#6D5AC0", 
                        "Region_4"="#35A595")

library(ggplot2)
library(dplyr)

# function computing the mode
get_mode <- function(x) {
  # remove NA values
  x <- na.omit(x)
  # find all distinct values
  ux <- unique(x)
  # find the most frequent value
  ux[which.max(tabulate(match(x, ux)))]
}

# mean universality per module (one point per module in the scatter plot)
module_summary <- Module2gene_table %>%
  group_by(Module, Region, Module_size) %>%
  summarize(Mean_Universality = mean(Universality, na.rm = TRUE),
            Mode_Universality = get_mode(Universality)) %>%
  ungroup()  %>%
  mutate(Module = gsub("^S1_M", "Module_", Module)) 



# scatter plot
p <- ggplot(module_summary, aes(x = Module_size, y = Mean_Universality, color = Region)) +
  geom_point(alpha = 0.8, size = 3) +
  
  # key change: label only modules with Module_size > 10
  geom_text_repel(data = subset(module_summary, Module_size > 10), 
                  aes(label = Module), 
                  size = 3,            # label font size
                  max.overlaps = 20,   # maximum number of overlaps allowed (adjustable)
                  show.legend = FALSE) + # do not add labels to the legend
  
  scale_color_manual(values = base_region_colors) +
  scale_x_log10() + 
  theme_bw() +
  labs(title = "Module Size vs. Mean Universality",
       x = "Module Size (log scale)",
       y = "Mean Universality") +
  theme(panel.grid.minor = element_blank())

print(p)