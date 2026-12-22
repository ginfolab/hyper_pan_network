####4. Map RegulonDB to modules ################
#########preprocessing ############

# set the priority order of Type
#create Module2Function
type_priority <- c("Operon", "RC_only", "RC_muti", "Regulon")
Function_priority <- c("Best_mapping", "High_F_score", "Best_Precision", "High_Precision","Best_Recall","High_Recall")
library(dplyr)
library(purrr)
library(tidyr)
library(combinat)
library(tidyverse)
Module_relation_node1 <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Module_relation_node1.RDS")  # %>% # unused S3 modules are already removed, but modules that are regulons must also be removed 
 filter(Module_type %in% c("S1", "S3"))  #remove regulon modules
Module_num   <- nrow(Module_relation_node1)
Function_term_table <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/RegulonDB/The latest annotation of RegulonDB genes.RDS")
#assign each Function_term_num dynamically 
Function_term_num_df <- as.data.frame(table(Function_term_table$Type)) %>%
  rename(Function_term = Var1,
         Function_term_num = Freq)
for (i in seq_len(nrow(Function_term_num_df))) {
  var_name <- paste0(Function_term_num_df$Function_term[i],"_num")
  var_value <- Function_term_num_df$Function_term_num[i]
  assign(var_name, var_value)
}

#count all mappings
Module2Function  <-  expand_grid(Module_relation_node1,Function_term_table) %>%
  mutate(
    overlap_genes = map2(
      str_split(Clustid, ","),
      str_split(Term_clustid, ", "),
      ~ intersect(.x, .y) %>% paste(collapse = ",")
    )
  )%>%
  filter(overlap_genes != "") %>%  # remove rows without shared genes
  mutate(overlap_genes_count = str_count(overlap_genes, ",") + 1) %>%
  mutate(
    Precision = overlap_genes_count / Module_size,
    Recall = overlap_genes_count / Term_size,
    F_score = if_else(Precision + Recall == 0, 0, 2 * Precision * Recall / (Precision + Recall))
  ) 
saveRDS(Module2Function, "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Module2Function.RDS")
#########Before Low_cutoff is fixed: line plot of coverage across low cut-offs ############
Bar_statistics_df <- data.frame()
Final_statistics_df <- data.frame()
Pie_statistics_df <- data.frame()
Total_module_num <- nrow(Module_relation_node1)
High_cutoff = 0.8
for (Low_cutoff in seq(0.1, 1, by = 0.02)) {
  Module2Function_candidate <- Module2Function %>%
    filter(F_score >= Low_cutoff ) %>%
    rowwise() %>%
    mutate(
      Function_mapping = case_when(
        F_score == 1 ~ "Best_mapping",
        F_score >= High_cutoff & F_score < 1 ~ "High_F_score",
        F_score >= Low_cutoff  & F_score < High_cutoff & Precision == 1 ~ "Best_Precision",
        F_score >= Low_cutoff  & F_score < High_cutoff & Precision >= High_cutoff ~ "High_Precision",
        F_score >= Low_cutoff  & F_score < High_cutoff & Recall == 1 ~ "Best_Recall",
        F_score >= Low_cutoff  & F_score < High_cutoff & Recall >= High_cutoff ~ "High_Recall"
      ),
      Weight = max(c(F_score, Recall, Precision), na.rm = TRUE)
    ) %>%
    ungroup() %>% 
    rename(
      Function_term_clustid = Term_clustid,
      Module_clustid = Clustid,
      Module = Id,
      Function_term_type = Type
    )
  
  #table for plot 1 (line)
  current_F_table <- Module2Function_candidate %>%
    select(Function_term, Function_term_type,Module ) %>%
    distinct()
  
  Current_statistics_df <- as.data.frame(table(current_F_table$Function_term_type)) %>%
    rename(Function_term = Var1,
           Mapping_num = Freq) %>%
    left_join(Function_term_num_df, by = "Function_term") %>%
    mutate(Mapping_Ratio = Mapping_num / Function_term_num,
           Fscore_cut = Low_cutoff) #%>%
  #select(-Function_term_num)
  Final_statistics_df <- rbind(Final_statistics_df,Current_statistics_df)
  
  #table for plot 2 (pie)
  current_Pie_table <- Module2Function_candidate %>%
    group_by(Module) %>%
    arrange(desc(F_score)) %>%
    slice(1) %>%
    ungroup() %>%
    select(Module, Function_term_type ) %>%
    distinct()
  
  Current_pie_df <- as.data.frame(table(current_Pie_table$Function_term_type)) %>%
    rename(Function_term = Var1,
           Mapping_num = Freq) %>%
    right_join(Function_term_num_df, by = "Function_term") %>%
    mutate(Mapping_num = if_else(is.na(Mapping_num), 0, Mapping_num)
    ) %>%
    bind_rows(
      tibble(
        Function_term = "No_mapping",
        Mapping_num = Module_num - sum(.$Mapping_num)
      )
    )%>%
    mutate(Fscore_cut = Low_cutoff) %>%
    select(-Function_term_num)
  Pie_statistics_df <- rbind(Pie_statistics_df,Current_pie_df)
  
  #table for plot 3 (bar)
  current_bar_table <- Module2Function_candidate %>%
    count(Module) %>%
    mutate(Category = ifelse(n > 1, "Repeated", "Single")) %>%
    count(Category) %>%
    rename(Count = n) %>%
    mutate(Proportion = round(Count / Total_module_num, 3)) %>%
    { 
      bind_rows(
        .,
        tibble(
          Category = "No_mapping",
          Count = Total_module_num - sum(.$Count),
          Proportion = round(1 - sum(.$Proportion), 3)
        )
      )
    } %>%
    mutate(Fscore_cut = Low_cutoff)
 
  
  Bar_statistics_df <- rbind(Bar_statistics_df, current_bar_table)
  
}
saveRDS(Final_statistics_df, "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Final_statistics_df4Fscore.RDS")
Pie_statistics_df_final <- Pie_statistics_df %>%
  filter(sapply(Fscore_cut, function(x) any(near(x, seq(0.1, 1.0, by = 0.1)))))
saveRDS(Pie_statistics_df_final, "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Pie_statistics_df.RDS")
saveRDS(Bar_statistics_df, "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Bar_statistics_df.RDS")



################Plotting ################
#ridge plot of module and functional-term sizes
# read the data
Final_statistics_df <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Final_statistics_df4Fscore.RDS")
Pie_statistics_df_final <- readRDS( "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Pie_statistics_df.RDS")
Bar_statistics_df <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Bar_statistics_df.RDS")
library(ggplot2)
library(tidyr)
library(patchwork)
library(dplyr)
library(ggrepel)
library(ggridges) 
# set the colour mapping
fill_colors <- c(
  "Operon" = "#9467bd",
  "RC_muti" = "darkred",
  "RC_only" = "#ff7f0e",
  "Regulon" = "#2ca02c"
)

  Guides_line <- Bar_statistics_df %>%
  filter(Category %in% c("Single")) %>%
  group_by(Fscore_cut) %>%
  summarise(Count_sum = sum(Count), .groups = "drop") %>%
  arrange(desc(Count_sum)) %>%
  slice(1) %>%
  pull(Fscore_cut)


Module_data <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Module_relation_node1.RDS")   %>% 
  filter(Module_type == "S1") %>% #remove S3 modules
  select(Id,  Module_size) %>%
  mutate(Type = "Module") 

RegulonDB_data <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/RegulonDB/The latest annotation of RegulonDB genes.RDS") %>%
  select("Function_term","Term_size", "Type")%>%
  rename(Id = Function_term, Module_size = Term_size) 
Module_RegulonDB_data <- rbind(Module_data,RegulonDB_data) 


#plot 3: ridge plot
# count each Type
label_df <- Module_RegulonDB_data %>%
  count(Type) %>%
  mutate(label = paste0("n = ", n))

p3 <- ggplot(Module_RegulonDB_data, aes(x = Module_size, y = Type, fill = Type)) +
  geom_density_ridges(scale = 1, alpha = 0.6) +
  scale_x_log10() +
  geom_text(data = label_df, aes(x = 1, y = Type, label = label), 
            inherit.aes = FALSE, hjust = 1, vjust = -0.5, size =5) +
  scale_fill_manual(values = c(
    fill_colors,
    "Module" = "gray40"
  )) +
  theme_minimal() +
  labs(
    title = "Log-scaled Module & Function term Size Distribution",
    x = "log10(Module/Term Size)",
    y = "Type"
  ) +
  theme(legend.position = "none")



#plot 2: pie chart
# assumes Pie_statistics_df exists with Fscore_cut, Function_term, Mapping_num
# # plot data: keep Fscore_cut values of 0.X (numeric, between 0 and 1)
Pie_statistics_df_final  <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Pie_statistics_df.RDS")
plot_data <- Pie_statistics_df_final %>%
  mutate(Fscore_cut = as.numeric(Fscore_cut)) %>%
  arrange(Fscore_cut) %>%
  slice(which(Fscore_cut %in% sort(unique(Fscore_cut))[1:10])) %>%
  group_by(Fscore_cut) %>%
  mutate(
    percent = Mapping_num / sum(Mapping_num),
    label_pos = cumsum(Mapping_num) - Mapping_num / 2,
    percent_label = paste0(round(percent * 100), "%")
  )%>%
  mutate(percent_label2 = ifelse(percent >= 0.01, percent_label, NA)) %>%
 filter(!is.na(percent_label2)) %>%
  ungroup() 

library(patchwork)

# plot 1: mapping line plot of the functional terms
Final_statistics_df <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Final_statistics_df4Fscore.RDS")
p1 <- ggplot(Final_statistics_df, aes(x = Fscore_cut, y = Mapping_Ratio, color = Function_term)) +
  geom_line(size = 1.2) +
  geom_point(size = 2.5) +
  scale_color_manual(
    values = c(
      fill_colors
    )
  ) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.1)) +
  labs(
    title = "Distribution of Functional Terms Mapped to Modules(ManytoMany) Across F-score Cutoffs",
    x = "Fscore Cutoff",
    y = "Mapping Ratio",
    color = "Function Term"
  ) +
  theme_minimal() +
  theme(
    axis.title = element_text(size = 12),
    legend.position = "bottom"
  ) +
  geom_vline(xintercept = Guides_line, linetype = "dotted", color = "gray40", size = 0.9)

# pie chart
p2 <- ggplot(plot_data, aes(x = "", y = Mapping_num, fill = Function_term)) +
  geom_col(width = 1, color = "grey90") +
  coord_polar(theta = "y") +
  facet_wrap(~ Fscore_cut, ncol = 5) +
  scale_fill_manual(values = c(fill_colors,
                               "No_mapping" = "gray40")) +
  theme_void() +
  theme(
    strip.text = element_text(size = 10),
    legend.position = "bottom"
  ) +
  guides(fill = guide_legend(title = "Function Term")) +
  geom_label_repel(
    aes(label = percent_label2, y = label_pos),
    segment.color = "white",
    color = "black",
    size = 3,
    show.legend = FALSE
  )+
  labs(title = "Functional Term Mapping in Module(1to1) Across F-score Cutoffs")


#stacked line plot
# make sure Category is an ordered factor matching the manual fill order
Bar_statistics_df <- Bar_statistics_df %>%
  mutate(Category = factor(Category, levels = c("No_mapping", "Repeated", "Single")))

# take the annotation data at Fscore_cut = Guides_line and compute stacking positions
label_data1 <- Bar_statistics_df %>%
  filter(Fscore_cut == Guides_line) %>%
 arrange(desc(Category))%>%
  mutate(
    y_pos = cumsum(Proportion) - Proportion / 2,
    label = paste0(Category, ": ", Count)
  )

label_data2 <- Bar_statistics_df %>%
  filter(Fscore_cut == 0.8) %>%
  arrange(desc(Category))%>%
  mutate(
    y_pos = cumsum(Proportion) - Proportion / 2,
    label = paste0(Category, ": ", Count)
  )


p4 <- ggplot(Bar_statistics_df, aes(x = Fscore_cut, y = Proportion, fill = Category)) +
  geom_area(position = "stack") +
  geom_vline(xintercept = Guides_line, linetype = "dashed", color = "black") +
  geom_vline(xintercept = 0.8, linetype = "dashed", color = "black") +
  geom_text(
    data = label_data1,
    aes(x =Guides_line, y = y_pos, label = label),
    inherit.aes = FALSE,
    hjust = -0.1,
    size = 3.5
  )   +
  annotate("text", 
           x = Guides_line, 
           y = 1.02, 
           label = paste0("Cutoff = ", round(Guides_line, 2)), 
           angle = 90, 
           vjust = -0.5, 
           hjust = 2.5,
           size = 3.5, 
           color = "black")  +
  
  geom_text(
    data = label_data2,
    aes(x =0.8, y = y_pos, label = label),
    inherit.aes = FALSE,
    hjust = -0.1,
    size = 3.5
  )   +
  annotate("text", 
           x = 0.8, 
           y = 1.02, 
           label = paste0("Cutoff = ", round(0.8, 2)), 
           angle = 90, 
           vjust = -0.5, 
           hjust = 2.5,
           size = 3.5, 
           color = "black")  +
  scale_fill_manual(values = c("Single" = "#1f77b4", "Repeated" = "#ff7f0e", "No_mapping" = "gray40")) +
  labs(
    title = "Proportion of Modules mapping with Single / Repeated / None Functional Terms",
    x = "Fscore Cutoff",
    y = "Proportion",
    fill = "Category"
  ) +
  xlim(min(Bar_statistics_df$Fscore_cut), max(Bar_statistics_df$Fscore_cut) + 0.1) +  # leave some right margin for the text
  theme_minimal() +
  theme(
    axis.title = element_text(size = 12),
    legend.position = "bottom"
  )


# combine: p1 on top, p2 below
combined_plot <- (p1 | p4) / (p2 | p3) + plot_layout(heights = c(1, 1))
print(combined_plot)
################Plotting ################






############### Sankey diagram ######################
###once Low_cutoff is fixed
library(dplyr)

Module2Function <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Module2Function.RDS")  %>%
      filter(Module_type %in% c("S1", "S3")) #remove regulon modules
# read Module2Function # functional terms mapped to modules # then merged with the new RC terms
High_cutoff = 0.8        # high F-score cut-off  
Low_cutoff = 0.48         # low F-score cut-off (chosen from the dynamic line plot above)
# set the priority order of Type
Module2Function_candidate <- Module2Function %>%
  filter(F_score >= High_cutoff | (Precision >= High_cutoff & F_score >= Low_cutoff)| (Recall >= High_cutoff & F_score >= Low_cutoff) ) %>%
  rowwise() %>%
  mutate(
    Function_mapping = case_when(
      F_score == 1 ~ "Best_mapping",
      F_score >= High_cutoff & F_score < 1 ~ "High_F_score",
      #F_score >= Low_cutoff  & F_score < High_cutoff & Precision == 1 ~ "Best_Precision",
      F_score >= Low_cutoff  & F_score < High_cutoff & Precision >= High_cutoff ~ "High_Precision",
      # F_score >= Low_cutoff  & F_score < High_cutoff & Recall == 1 ~ "Best_Recall",
      F_score >= Low_cutoff  & F_score < High_cutoff & Recall >= High_cutoff ~ "High_Recall",
    ),
    Weight = max(c(F_score, Recall, Precision), na.rm = TRUE)
  ) %>%
  ungroup() %>% 
  rename(
    Function_term_clustid = Term_clustid,
    Module_clustid = Clustid,
    Module = Id,
    Function_term_type = Type
  )

Function_priority <- c("Best_mapping", "High_F_score", "High_Precision","High_Recall")

#kept for later annotation
saveRDS(Module2Function_candidate,paste0("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/RegulonDB/Module2Function_candidate4RegulonDB(F-score = H",High_cutoff,"_L",Low_cutoff,").RDS"))

#############Build the RegulonDB hierarchy: Regulon > RC_multi > RC_only > Operon ############
#########pan-network with functional terms as nodes
library(dplyr)
library(tidyr)
library(purrr)
library(stringr)
RegulonDB_file <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/RegulonDB/The latest annotation of RegulonDB genes.RDS")
Operon_file <- RegulonDB_file %>%   filter(Type == "Operon") %>% select(-Type) %>%  rename( Operon = Function_term,  Operon_size = Term_size,   Operon_clustid = Term_clustid)
RCmuti_file <- RegulonDB_file %>% filter(Type == "RC_muti")%>%  select(-Type) %>%  rename( RCmuti =  Function_term,  RCmuti_size = Term_size,   RCmuti_clustid = Term_clustid)
Regulon_file <- RegulonDB_file %>%   filter(Type == "Regulon")%>% select(-Type) %>% rename(Regulon = Function_term,  Regulon_size = Term_size,  Regulon_clustid = Term_clustid)
RConly_file <- RegulonDB_file %>%  filter(Type == "RC_only") %>% select(-Type) %>% rename( RConly =  Function_term,  RConly_size = Term_size,   RConly_clustid = Term_clustid)

Node_file <- data.frame()
###########link the files into edges ###############
Opero2RConly <-   expand_grid(Operon_file, RConly_file) %>%
  mutate(
    overlap_genes = map2(
      str_split(Operon_clustid, ", "),
      str_split(RConly_clustid, ", "),
      ~ intersect(.x, .y) %>% paste(collapse = ", ")
    ) %>%
      map_chr(~ ifelse(length(.x) > 0, .x, NA))  # use NA for results with no overlapping genes
  ) %>%
  filter(!is.na(overlap_genes) & overlap_genes != "") %>%  # remove rows with empty overlap_genes
  mutate(
    overlap_genes_count = str_count(overlap_genes, ",") + 1
  ) %>%
  mutate(Jaccard = overlap_genes_count / (RConly_size + Operon_size - overlap_genes_count),
         Edge_type = "Opero2RConly",
         Recall = overlap_genes_count / RConly_size) %>%
  select(-Operon_clustid, -RConly_clustid,-overlap_genes,Operon_size,RConly_size)  %>%
  mutate(O2RCo = paste0(Operon , " - ", RConly))
Opero2RConly_modi <- Opero2RConly %>% select(TAG = O2RCo, Jaccard,Edge_type )

RConly2RCmuti <-   expand_grid(RConly_file,RCmuti_file ) %>%
  mutate(
    overlap_genes = map2(
      str_split(RCmuti_clustid, ", "),
      str_split(RConly_clustid, ", "),
      ~ intersect(.x, .y) %>% paste(collapse = ", ")
    ) %>%
      map_chr(~ ifelse(length(.x) > 0, .x, NA))  # use NA for results with no overlapping genes
  ) %>%
 filter(!is.na(overlap_genes) & overlap_genes != "") %>%  # remove rows with empty overlap_genes
  mutate(
    overlap_genes_count = str_count(overlap_genes, ",") + 1
  ) %>%
  mutate(Jaccard = overlap_genes_count / (RConly_size + RCmuti_size - overlap_genes_count),
         Edge_type = "RConly2RC_muti",
         Recall = overlap_genes_count / RCmuti_size,
         RConly_TF = str_remove_all(RConly, "\\} RC_only|\\{"),# remove unused strings from RConly
         RConly_TF = str_split(RConly_TF, " & "),
         RCmuti_TF = str_remove_all(RCmuti, "\\} RC_muti|\\{"), # remove unused strings from RCmuti
         RCmuti_TF = str_split(RCmuti_TF, " & ")
  ) %>%
  filter(
    map2_lgl(RConly_TF, RCmuti_TF, ~ all(.y %in% .x))        #keep rows of RConly_TF that fully contain RCmuti_TF
  ) %>%
  select(-RCmuti_clustid, -RConly_clustid,-overlap_genes,-RConly_TF,-RCmuti_TF) %>%
  mutate(RCo2RCm = paste0(RConly, " - ", RCmuti))
RConly2RCmuti_modi <- RConly2RCmuti %>% select(TAG = RCo2RCm, Jaccard,Edge_type )

RCmuti2Regulon <- expand_grid(RCmuti_file,Regulon_file ) %>%
  mutate(
    overlap_genes = map2(
      str_split(Regulon_clustid, ", "),
      str_split(RCmuti_clustid, ", "),
      ~ intersect(.x, .y) %>% paste(collapse = ", ")
    ) %>%
      map_chr(~ ifelse(length(.x) > 0, .x, NA))  # use NA for results with no overlapping genes
  ) %>%
  filter(!is.na(overlap_genes) & overlap_genes != "") %>%  # remove rows with empty overlap_genes
  mutate(
    overlap_genes_count = str_count(overlap_genes, ",") + 1
  ) %>%
  mutate(Jaccard = overlap_genes_count / (RCmuti_size + Regulon_size - overlap_genes_count),
         Edge_type = "RCmuti2Regulon",
         RCmuti_TF = str_remove_all(RCmuti, "\\} RC_muti|\\{"), # remove unused strings from RCmuti
         RCmuti_TF = str_split(RCmuti_TF, " & "),
         Recall = overlap_genes_count / Regulon_size
  ) %>%
  
  filter(
    map2_lgl(RCmuti_TF, Regulon, ~ all(.y %in% .x))        #keep rows of RConly_TF that fully contain RCmuti_TF
  ) %>%
  select(-Regulon_clustid, -RCmuti_clustid,-overlap_genes, -RCmuti_TF)   %>%  
  mutate(RCm2R = paste0(RCmuti, " - ", Regulon))
RCmuti2Regulon_modi <- RCmuti2Regulon %>% select(TAG = RCm2R, Jaccard,Edge_type )

# merge all pairwise edge files and record Jaccard and Edge_type
allmodi <- bind_rows(Opero2RConly_modi, RConly2RCmuti_modi, RCmuti2Regulon_modi)
saveRDS(allmodi, "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/RegulonDB/RegulonDB_edge_modi.RDS")


############merge all edge files (skipped) ############
Opero2RConly_modi <- Opero2RConly %>%
  select(Operon, RConly, O2RCo)  
RConly2RCmuti_modi <- RConly2RCmuti %>%
  select(RConly, RCmuti, RCo2RCm) 
RCmuti2Regulon_modi <- RCmuti2Regulon %>%
  select(RCmuti, Regulon, RCm2R) 
library(dplyr)
ALL_join_file <- Opero2RConly_modi %>%
  full_join(RConly2RCmuti_modi, by = "RConly", relationship = "many-to-many") %>%
  full_join(RCmuti2Regulon_modi, by = "RCmuti", relationship = "many-to-many")  %>%
  mutate(overlap_genes_count = NA_real_,   Jaccard = NA_real_,   Edge_type = NA_character_,   Recall = NA_real_) %>% # initialise the new columns as NA (placeholders) 
  select("Operon","RConly","RCmuti", "Regulon" , "O2RCo","RCo2RCm","RCm2R",
         "overlap_genes_count", "Jaccard", "Edge_type", "Recall")

# step 1: build the key-to-information lookup tables
O2RCo_map <- Opero2RConly %>%
  select(O2RCo, overlap_genes_count, Jaccard, Edge_type, Recall)
RCo2RCm_map <- RConly2RCmuti %>%
  select(RCo2RCm, overlap_genes_count, Jaccard, Edge_type, Recall)
RCm2R_map <- RCmuti2Regulon %>%
  select(RCm2R, overlap_genes_count, Jaccard, Edge_type, Recall)

# step 2: O2RCo not empty 
ALL_join_file1 <- ALL_join_file %>%
  left_join(O2RCo_map, by = c("O2RCo")) %>%
  mutate(
    overlap_genes_count = coalesce(overlap_genes_count.x, overlap_genes_count.y),         #coalesce returns the first non-missing (non-NA) value across columns
    Jaccard = coalesce(Jaccard.x, Jaccard.y),   
    Edge_type = coalesce(Edge_type.x, Edge_type.y),
    Recall = coalesce(Recall.x, Recall.y)
  ) %>%
  select(-ends_with(".x"), -ends_with(".y"))

# step 3: O2RCo empty and RCo2RCm not empty
ALL_join_file2 <- ALL_join_file1 %>%
  left_join(
    RCo2RCm_map %>% rename_with(~ paste0(., "_rco2rcm"), -RCo2RCm),    #add the suffix _rcm2r to all columns of RCo2RCm_map except RCo2RCm
    by = c("RCo2RCm")
  ) %>%
  mutate(
    overlap_genes_count = if_else(is.na(overlap_genes_count), overlap_genes_count_rco2rcm, overlap_genes_count),
    Jaccard = if_else(is.na(Jaccard), Jaccard_rco2rcm, Jaccard),
    Edge_type = if_else(is.na(Edge_type), Edge_type_rco2rcm, Edge_type),
    Recall = if_else(is.na(Recall), Recall_rco2rcm, Recall)
  ) %>%
  select(-ends_with("_rco2rcm"))

# step 4: first two empty but RCm2R not empty
ALL_join_file3 <- ALL_join_file2 %>%
  left_join(
    RCm2R_map %>% rename_with(~ paste0(., "_rcm2r"), -RCm2R),  #add the suffix _rcm2r to all columns of RCm2R_map except RCm2R
    by = c("RCm2R")
  ) %>%
  mutate(
    overlap_genes_count = if_else(is.na(overlap_genes_count), overlap_genes_count_rcm2r, overlap_genes_count),
    Jaccard = if_else(is.na(Jaccard), Jaccard_rcm2r, Jaccard),
    Edge_type = if_else(is.na(Edge_type), Edge_type_rcm2r, Edge_type),
    Recall = if_else(is.na(Recall), Recall_rcm2r, Recall)
  ) %>%
  select(-ends_with("_rcm2r"))

saveRDS(ALL_join_file3, "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/RegulonDB/Regulondataframe4layer.RDS")
############merge all edge files (skipped) ############  
#############Build the RegulonDB hierarchy: Regulon > RC_multi > RC_only > Operon ############



###############1. Select and fill candidate paths ###############
library(dplyr)
High_cutoff = 0.8        # high F-score cut-off  
Low_cutoff = 0.48         # low F-score cut-off (chosen from the dynamic line plot above)
Function_priority <- c("Best_mapping", "High_F_score", "High_Precision","High_Recall")
Module2Function_candidate <- readRDS(paste0("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/RegulonDB/Module2Function_candidate4RegulonDB(F-score = H",High_cutoff,"_L",Low_cutoff,").RDS")) %>%
 # select(Module, Function_term) #%>%
 mutate(TAG = paste0(Function_term,"_(",Module,")")) # split the Function_term column into a list

#keep candidate term paths
candidate_terms <-  unique(Module2Function_candidate$Function_term)

candidate_map  <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/RegulonDB/Regulondataframe4layer.RDS") %>%      
rowwise() %>%
  mutate(
    match_vec = list(c_across(c(Operon, RConly, RCmuti, Regulon)) %in% candidate_terms),
    match_sum = sum(unlist(match_vec)),
    has_adjacent_match = any(diff(which(unlist(match_vec))) == 1)
  ) %>%
  ungroup() %>%
  #filter(match_sum >= 1) #%>% # keep rows with at least one match
filter(match_sum >= 2 & has_adjacent_match) #%>%      keep rows with at least 2 consecutive matches
  #select(-match_vec, -match_sum, -has_adjacent_match)

##read the combined candidate cascade file; it has many empty values, so replace them with pseudo IDs
# helper: replace NA with a unique pseudo ID
replace_na_with_pseudo <- function(vec, layer) {
  na_idx <- which(is.na(vec))
  vec[na_idx] <- paste0("pseudo_", layer, "_", seq_along(na_idx))
  return(vec)
}     # helper: replace NA with a unique pseudo ID
candidate_map <- candidate_map %>%
  mutate(
    Operon = replace_na_with_pseudo(Operon, "Operon"),
    RConly = replace_na_with_pseudo(RConly, "RConly"),
    RCmuti = replace_na_with_pseudo(RCmuti, "RCmuti"),
    Regulon = replace_na_with_pseudo(Regulon, "Regulon")
  )
###############select and fill candidate paths ###############




#####################2. Create the node file #########################
######read the RegulonDB annotation of modules and build the map #################
library(igraph)
library(tidygraph)
library(stringr)
library(dplyr)
library(tidyr)
library(purrr)  

# select Function_term and F_score, sort by F_score descending and keep the highest F_score of each Function_term (one row per term)
mapping_F <- Module2Function_candidate %>%
  select(Function_term, F_score,Function_mapping,Module,Module_type)  %>%
  group_by(Function_term) %>%
  arrange(desc(F_score)) %>%
  slice(1) 

#node file: add a flag for pseudo nodes
level_order <- c("all","Operon", "RConly", "RCmuti", "Regulon")
RegulonDB_file <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/RegulonDB/The latest annotation of RegulonDB genes.RDS")
nodes <- candidate_map %>%
  pivot_longer(cols = c(Operon, RConly, RCmuti, Regulon), 
               names_to = "Type", 
               values_to = "Function_term") %>%
  unique() %>%
 # mutate(pseudo = if_else(Function_term %in% candidate_terms, FALSE , TRUE )) %>%
  mutate(pseudo = if_else(str_detect(Function_term,"pseudo_"), TRUE , FALSE )) %>%
  left_join(RegulonDB_file %>% select(Function_term, Term_size), by = "Function_term")  %>%
  mutate(annotation = if_else(Function_term %in% Module2Function_candidate$Function_term, 
                              "Yes", 
                              "No"),
         Type = factor(Type, levels = level_order),
         node.short_name = if_else(
           str_length(Function_term) > 5,
           paste0(str_sub(Function_term, 1, 5), "..."),
           Function_term)) %>%   # create node.short_name here first
  select(node.name = Function_term, 
         node.branch = Type, 
         node.size = Term_size,
         node.short_name,
         color = annotation, 
         node.level = Type,
         pseudo)%>%
  add_row(node.name = "all",node.branch = "all", node.size = 1000,
          node.short_name = "RegulonDB", color = "No", node.level = "all", pseudo = TRUE)  %>%
  rowwise() %>%
  mutate(node.size = if_else(
    is.na(node.size) & node.branch == "Operon", runif(1, 1, 2),
    if_else(
      is.na(node.size) & node.branch == "RConly", runif(1, 2, 3),
      if_else(
        is.na(node.size) & node.branch == "RCmuti", runif(1, 3, 4),
        if_else(
          is.na(node.size) & node.branch == "Regulon", runif(1, 4, 5),
          node.size
        )
      )
    )
  )) %>%
  ungroup()  %>%
  mutate(node.anno = if_else(color == "Yes",1, 0.1))  %>%
  left_join(mapping_F, by = c("node.name" = "Function_term"))  %>%
  mutate(F_score = if_else(is.na(F_score), 0, F_score),
         Function_mapping = if_else(is.na(Function_mapping), "No_mapping", Function_mapping),
         Module = if_else(is.na(Module), "No_mapping", Module),
         Module_type = if_else(is.na(Module_type), "No_mapping", Module_type)) %>%
  unique()



# convert node.level to numbers
nodes$node.level <- match(nodes$node.level , level_order) 
nodes$color <- factor(nodes$color, levels = unique(nodes$color))


#edge file: rebuild edges and drop edges to pseudo nodes (filtered when plotting) 
Edge_file <- bind_rows(
  candidate_map %>%  select(from = Operon   , to = RConly) %>%  mutate(Edge_type = "Operon2RConly"),
  candidate_map %>%  select(from =RConly   , to = RCmuti) %>%  mutate(Edge_type = "RConly2RCmuti"),
  candidate_map %>%  select(from =RCmuti , to =  Regulon ) %>%  mutate(Edge_type = "RCmuti2Regulon")
) %>%
  unique()

Edge_file2 <- Edge_file %>%
 select(from, to) %>%
  mutate(from = as.character(from),
         to = as.character(to))

# innermost ring linked to the centre   # new tibble for links from "all" to operons
Operons <- nodes %>%
  filter(node.level == match("Operon", level_order)) %>%
  pull(node.name)

to_center <- tibble(
  from =  "all",
  to =  Operons
)

#pairwise edge file with Jaccard and Edge_type
Edge_modi <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/RegulonDB/RegulonDB_edge_modi.RDS")
edges <- bind_rows(Edge_file2, to_center) %>%
  #filter(!(from == "RegulonDB" & to == "RegulonDB")) %>%
  drop_na() %>%
  unique()  %>%
  mutate(TAG = paste(from, to, sep = " - ") ) %>%
  left_join(Edge_modi, by = "TAG")  %>%
  mutate(Jaccard = if_else(is.na(Jaccard), 0, Jaccard),
         Edge_type = if_else(is.na(Edge_type), "None", Edge_type),
         Edge_transpancy  = case_when(
           from %in% candidate_terms & to %in% candidate_terms ~ 1,
           from %in% candidate_terms | to %in% candidate_terms ~ 0.1,
           TRUE ~ 0.0001
         )
  )


graph <- tbl_graph(nodes, edges)%>%
  activate(edges) %>%
  mutate(Jaccard = edges$Jaccard,
         Edge_type = Edge_type,
         Edge_transpancy = Edge_transpancy
        )


#fill_colors <- c(
#  "Operon" = "#9467bd",
#  "RConly" = "#ff7f0e",   # same RConly name as in the earlier code
#  "RCmuti" = "darkred",
#  "Regulon" = "#2ca02c"
#)



fill_colors <- c(
  "Best_mapping" = "darkred",
  "High_F_score" = "brown1",   # same RConly name as in the earlier code
  #"Best_Recall" = "darkgreen",
  "High_Recall" = "greenyellow",
  #"Best_Precision" = "darkblue",
  "High_Precision" = "steelblue1"
)



library(ggraph)

nodes$Function_mapping <- factor(
  nodes$Function_mapping,
  levels = Function_priority
)

# create the level labels
layer_labels <- data.frame(
  x = c(0.9, 0.6,  0.35, 0),  # radius estimate
  y = 0,
  label = c("Regulon",  "RC_muti", "RC_only", "Operon")
)

library(ggforce)
ggraph(graph, layout = 'tree', circular = TRUE) +                                     #partition tree 
  geom_edge_diagonal(aes(color = Edge_type,
                         alpha = Edge_transpancy ,
                         edge_width = Jaccard,
                         filter = !node1.pseudo & !node2.pseudo & node1.node.name != "all" & node2.node.name != "all",
                         )
  ) + 
  geom_node_point(aes(size = node.size, 
                      fill = Function_mapping,   
                      alpha = F_score,
                      shape = Module_type, 
                      filter = !pseudo
                      ),
                        
                  color = "transparent") + 
  # add labels: only nodes with color == Yes
  geom_node_text(
    aes(label = Module, filter = color == "Yes"),                   #node.short_name  Module
    size = 1,
    repel = TRUE,
    check_overlap = TRUE,
    max.overlaps = 10 # no limit on overlapping labels
  ) + 

  scale_fill_manual(values = fill_colors) +  
  scale_shape_manual(values = c("S1" = 21, "S2" = 22, "S3" = 23, "No_mapping" = 24))+
  scale_size(range = c(1,10)) + 
  scale_edge_width(range = c(0.01, 0.5)) +  
  scale_edge_color_manual(values = c(
    "Opero2RConly" =  "#9467bd",
    "RConly2RC_muti" = "palegoldenrod",
    "RCmuti2Regulon" = "darkcyan",
    "None" = "grey100"
  )) + 
  theme_void() +  
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA)
  )+
# add an arc marking each level (node.branch)
  geom_text(data = layer_labels, 
            aes(x = x, y = y, label = label), 
            inherit.aes = FALSE,
            angle = 0, hjust = 0.5, 
            size = 5,
            color = "darkred",
            alpha = 0.4)  +
  
  # set the legend; always show size / fill / alpha
  guides(
    fill = guide_legend(override.aes = list(shape = 21, size = 5)),
    size = guide_legend(override.aes = list(shape = 21, fill = "grey")),
    alpha = guide_legend(override.aes = list(shape = 21, fill = "grey")),
    shape = guide_legend()  # keep the legend for shape too
  )


#note: the pathways only consider connected nodes; isolated nodes are ignored 


#finally create a mapping table of functional terms
library(dplyr)

High_cutoff = 0.8        # high F-score cut-off  
Low_cutoff = 0.48         # low F-score cut-off (chosen from the dynamic line plot above)
Function_priority <- c("Best_mapping", "High_F_score", "High_Precision","High_Recall")
Module2Function_candidate <- readRDS(paste0("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/RegulonDB/Module2Function_candidate4RegulonDB(F-score = H",High_cutoff,"_L",Low_cutoff,").RDS")) %>%
  # select(Module, Function_term) #%>%
  mutate(TAG = paste0(Function_term,"_(",Module,")")) # # split the Function_term column into a list
 

Candidate_relation <- Module2Function_candidate %>%
  mutate(Module_info = paste0(Module, " (", round(F_score,2), ")")) %>%
  select(Function_term,Module_info) %>%
  group_by(Function_term) %>%
  summarise(Module_list = paste0(Module_info, collapse = ","), .groups = "drop")


candidate_map  <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/RegulonDB/Regulondataframe4layer.RDS") %>%      
  rowwise() %>%
  mutate(
    match_vec = list(c_across(c(Operon, RConly, RCmuti, Regulon)) %in% candidate_terms),
    match_sum = sum(unlist(match_vec)),
    has_adjacent_match = any(diff(which(unlist(match_vec))) == 1)
  ) %>%
  ungroup() %>%
  #filter(match_sum >= 1) #%>% # keep rows with at least one match
  filter(match_sum >= 2 & has_adjacent_match) %>%
  select(Operon,RConly,RCmuti,Regulon) %>%
  left_join(Candidate_relation, by = c("Operon" = "Function_term")) %>%
  rename(Operon_mapping_Module = Module_list) %>%
  left_join(Candidate_relation, by = c("RConly" = "Function_term")) %>%
  rename(RConly_mapping_Module = Module_list) %>%
  left_join(Candidate_relation, by = c("RCmuti" = "Function_term")) %>%
  rename(RCmuti_mapping_Module = Module_list) %>%
  left_join(Candidate_relation, by = c("Regulon" = "Function_term")) %>%
  rename(Regulon_mapping_Module = Module_list) %>%
  mutate(
    Operon_mapping_Module = ifelse(is.na(Operon_mapping_Module), "No mapping", Operon_mapping_Module),
    RConly_mapping_Module = ifelse(is.na(RConly_mapping_Module), "No mapping", RConly_mapping_Module),
    RCmuti_mapping_Module = ifelse(is.na(RCmuti_mapping_Module), "No mapping", RCmuti_mapping_Module),
    Regulon_mapping_Module = ifelse(is.na(Regulon_mapping_Module), "No mapping", Regulon_mapping_Module)
  ) 
  
saveRDS(candidate_map,paste0("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/candidate_module_map.RDS"))


