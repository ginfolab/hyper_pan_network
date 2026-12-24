library(dplyr)
library(stringr)
library(clusterProfiler)
library(readr)
library(writexl)

# ==============================================================================
# 1. Environment and paths
# ==============================================================================
base_path  <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli"
gephi_path <- file.path(base_path, "Gephi")
annot_path <- file.path(base_path, "Annotation")

gene_list <- readRDS(file.path(gephi_path, "Escherichia_coli_single_network_node_U15Gephi.RDS"))
names(gene_list) <- c("id","Module","Weight")

cut_type        <- "qvalue"
cutoff      <- 0.05
ego_module_size <- 5   
min_mod_size    <- 1   
U               <- 15

# ==============================================================================
# 2. Prepare the background file (annotation)
# ==============================================================================
term2gene_original <- read.csv(file.path(annot_path, 'Ec_gene2go'), header = F, sep = "\t", quote = "", fill = TRUE)
term2gene <- term2gene_original[term2gene_original$V2 %in% gene_list$id, ]    
term2name <- read.csv(file.path(annot_path, 'Ec_go2term'), header=F, sep="\t", quote="", fill=T)
colnames(term2gene) <- c("term", "gene")
colnames(term2name) <- c("term", "name")

# ==============================================================================
# 3. Build the master list (labels set at the source to avoid mix-ups)
# ==============================================================================
all_genes_df <- data.frame()

# --- A. Louvain modules (igraph) ---
clusters <- readRDS(file.path(gephi_path, "Gephi_cluster_info.RDS"))
Final_step <- dim(clusters$memberships)[1]
module_stats <- readRDS(file.path(gephi_path, "Ec_module_modularities.RDS")) 

for (step in 1:Final_step) {
  if (step == 2) {
    cat(paste("Skipping Step", step, "as requested.\n"))
    next
  }
  
  g_file <- file.path(gephi_path, paste0("Escherichia_coli_single_network_node_U", U, "Gephi.RDS"))
  if(!file.exists(g_file)) next
  
  curr_genes <- readRDS(g_file)[, c("id", paste0("Step_", step))]
  colnames(curr_genes) <- c("Gene", "ID") 
  
  valid_ids <- module_stats %>% 
    filter(Step == paste0("S", step), Module_sizes >= min_mod_size) %>%
    pull(tag_final)
  
  curr_genes <- curr_genes %>% filter(ID %in% valid_ids)
  
  if(nrow(curr_genes) > 0) {
    # [fix]: assign Type and clean the ID directly from Step
    if(step == 1) {
      curr_genes$Type <- "Module"
      curr_genes$ID <- str_replace(curr_genes$ID, "^S1_M", "Module_")
    } else if(step == 3) {
      curr_genes$Type <- "Group"
      curr_genes$ID <- str_replace(curr_genes$ID, "^S3_M", "Group_")
    } else {
      # higher-level structures (S4, S5, ...) keep their own Type so they are not mixed with Region
      curr_genes$Type <- paste0("Gephi_Step_", step)
    }
    all_genes_df <- rbind(all_genes_df, curr_genes)
  }
}

# --- B. Regions ---
region_data <- readRDS(file.path(base_path, "Module_Gene_Region_Annotation.RDS")) %>%
  filter(!is.na(Region)) %>%
  dplyr::select(Gene = Ec_clustid, ID = SubRegion) %>% # note: use ID = Region for the main regions
  distinct() %>%
  mutate(Type = "Region") # [fix]: set the Region label directly

# --- C. Merge the final master list ---
master_input <- rbind(all_genes_df, region_data) %>% distinct()

# ==============================================================================
# 4. Enrichment analysis
# ==============================================================================
enrichment_results <- data.frame()
unique_ids <- unique(master_input$ID)

cat("Starting enrichment; number of IDs to process:", length(unique_ids), "\n")

for (uid in unique_ids) {
  target_genes <- master_input %>% filter(ID == uid) %>% pull(Gene)
  target_genes <- target_genes[target_genes %in% term2gene$gene] 
  
  if(length(target_genes) < 1) next 
  
  ego <- tryCatch({
    enricher(target_genes, 
             TERM2GENE = term2gene, 
             TERM2NAME = term2name, 
             pAdjustMethod = "BH", 
             pvalueCutoff = 1,      
             qvalueCutoff = 1,
             minGSSize = 1,         
             maxGSSize = 10000)
  }, error = function(e) NULL)
  
  if (!is.null(ego) && nrow(ego@result) > 0) {
    res <- ego@result %>% 
      filter(Count >= ego_module_size, .data[[cut_type]] < cutoff) %>%
      filter(!grepl("Unknown|Others|unknown|Other", Description))
    
    if(nrow(res) > 0) {
      # [naming]: res$Module renamed to the more general Node_ID
      res$Node_ID <- uid 
      enrichment_results <- rbind(enrichment_results, res)
    }
  }
}

# ==============================================================================
# 5. Merge metadata and final cleaning
# ==============================================================================
if (nrow(enrichment_results) > 0) {
  
  region_map <- readRDS(file.path(base_path, "Module_region_map.RDS")) %>%
    rename(Module_info = Module)
  region_map$Module_info <- str_replace(region_map$Module_info, "^S1_M", "Module_")
  
  mod2grp_map <- readRDS(file.path(gephi_path, "Module_relation_node1.RDS")) %>% 
    dplyr::select(Module = Id, Group) %>% 
    filter(Group != "Regulon") %>%
    mutate(
      Module = str_replace(Module, "^S1_M", "Module_"),
      Group = str_replace(Group, "^S3_M", "Group_"),
      Group = str_replace(Group, "^S1_M", "Module_")
    )
  
  final_output <- enrichment_results %>%
    left_join(unique(master_input[, c("ID", "Type")]), by = c("Node_ID" = "ID")) %>%
    # note: this mapping only applies to Type == "Module"
    left_join(region_map, by = c("Node_ID" = "Module_info")) %>%
    left_join(mod2grp_map, by = c("Node_ID" = "Module")) %>%
    mutate(
      Group  = ifelse(Type == "Module", Group, NA),
      Region = ifelse(Type == "Module", Region, NA)
    ) %>%
    mutate(Term_type = case_when(
      # [suggestion]: if the ID column of term2name has a database prefix, use grepl(..., ID) instead
      grepl("tigr", Description, ignore.case = TRUE)    ~ "TIGR",
      grepl("Regulon", Description, ignore.case = TRUE) ~ "Regulon",
      grepl("cog", Description, ignore.case = TRUE)     ~ "COG",
      grepl("kegg", Description, ignore.case = TRUE)    ~ "KEGG",
      grepl("mbgd", Description, ignore.case = TRUE)    ~ "MBGD",
      grepl("Operon", Description, ignore.case = TRUE)  ~ "Operon",
      grepl("Kmodule", Description, ignore.case = TRUE) ~ "Kmodule",
      TRUE ~ "GO"
    )) %>%
    # reorder columns
    dplyr::select(Node_ID, Type, Description, Term_type, qvalue, Count, Group, Region, geneID, everything()) %>%
    arrange(Type, Node_ID, qvalue)
  
  output_rds <- file.path(base_path, paste0("ALL_module_(Count_ge_", ego_module_size, "_",cut_type,"_lt_", cutoff, ")_S2_Removed.RDS"))
  saveRDS(final_output, output_rds)
  
  output_xlsx <- file.path(base_path, paste0("ALL_module_(Count_ge_", ego_module_size, "_",cut_type,"_lt_", cutoff, ")_S2_Removed.xlsx"))
  write_xlsx(final_output, output_xlsx)
  
  cat("Analysis done.\n")
  print(table(final_output$Type)) 
  
} else {
  cat("No enrichment results met the criteria.\n")
}




################################################################################
################################################################################
############################# Table 3 summarize ################################
################################################################################
################################################################################
library(dplyr)
library(stringr)
library(writexl)
library(readr)

# ==============================================================================
# 0. Load the external layout and order files
# ==============================================================================
base_path <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli"
module_order_file <- file.path(base_path, "Module_Region_Mapping.txt")

# convert to plain format and read
module_order_df <- read.table(module_order_file, header = TRUE, stringsAsFactors = FALSE) %>%
  mutate(Module = str_replace(Module, "^S1_M", "Module_"))

# extract the strict module order
exact_module_sequence <- module_order_df$Module

# ==============================================================================
# 1. Make sure final_output has Term_type and format Node_ID as Module_x
# ==============================================================================
table3_data <- final_output %>%
  mutate(
    # make sure Node_ID matches the external layout exactly
    Node_ID = str_replace(Node_ID, "^S1_M", "Module_"),
    Term_type = case_when(
      grepl("tigr", Description, ignore.case = TRUE)    ~ "TIGR",
      grepl("Regulon", Description, ignore.case = TRUE) ~ "Regulon",
      grepl("cog", Description, ignore.case = TRUE)     ~ "COG",
      grepl("kegg", Description, ignore.case = TRUE)    ~ "KEGG",
      grepl("mbgd", Description, ignore.case = TRUE)    ~ "MBGD",
      grepl("Operon", Description, ignore.case = TRUE)  ~ "Operon",
      grepl("Kmodule", Description, ignore.case = TRUE) ~ "Kmodule",
      TRUE ~ "Other" # mainly GO
    )
  )

# ==============================================================================
# 2. Core logic: sort, summarise and compute Representation
# ==============================================================================

# define the priority list
priority_1 <- c("KEGG", "Kmodule", "TIGR", "COG") # order from specific metabolism to broad categories, as noted
priority_2 <- c("Regulon", "Operon", "MBGD")

summary_table_raw <- table3_data %>%
  # --- step 1: sort by qvalue within each group ---
  arrange(Node_ID, qvalue) %>%
  
  # --- step 2: summarise by group ---
  group_by(Node_ID, Type, Group) %>% # Region left out for now; aligned later with the external file
  summarise(
    # 1. Keep the original per-category summaries (joined with semicolons)
    TIGR_Info    = paste(Description[Term_type == "TIGR"],    collapse = "; "),
    COG_Info     = paste(Description[Term_type == "COG"],     collapse = "; "),
    KEGG_Info    = paste(Description[Term_type == "KEGG"],    collapse = "; "),
    MBGD_Info    = paste(Description[Term_type == "MBGD"],    collapse = "; "),
    Regulon_Info = paste(Description[Term_type == "Regulon"], collapse = "; "),
    Operon_Info  = paste(Description[Term_type == "Operon"],  collapse = "; "),
    Kmodule_Info = paste(Description[Term_type == "Kmodule"], collapse = "; "),
    
    # 2. Keep the original Representation (main computation)
    Representation = {
      curr_type <- Term_type
      curr_desc <- Description
      idx_p1 <- which(curr_type %in% priority_1)
      
      if (length(idx_p1) > 0) {
        curr_desc[idx_p1[1]]
      } else {
        idx_p2 <- which(curr_type %in% priority_2)
        if (length(idx_p2) > 0) {
          curr_desc[idx_p2[1]]
        } else {
          NA_character_
        }
      }
    },
    
    Best_qvalue = min(qvalue),
    .groups = "drop" 
  ) %>%
  
  # --- step 3: clean empty strings ---
  mutate(across(ends_with("_Info"), ~ifelse(. == "", NA, .))) %>% 
  
  # ==============================================================================
# [extra step]: build Final_Summary (short sentence for readers)
# ==============================================================================
mutate(
  # extract the core function (remove numeric prefixes)
  Core_Function = case_when(
    !is.na(KEGG_Info)    ~ str_extract(KEGG_Info, "(?<=:)[^;]+"),
    !is.na(Kmodule_Info) ~ str_extract(Kmodule_Info, "(?<=:)[^;]+") %>% str_remove(", prokaryotes and chloroplasts"),
    !is.na(TIGR_Info)    ~ str_extract(TIGR_Info, "(?<=:)[^;]+"),
    !is.na(COG_Info)     ~ str_extract(COG_Info, "(?<=:)[^;]+"),
    TRUE ~ "Uncharacterized/Unknown Function"
  ),
  Core_Function = str_trim(Core_Function),
  
  # extract transcription factors
  Main_Regulator = if_else(
    !is.na(Regulon_Info), 
    str_extract(Regulon_Info, "(?<=Regulon:)[^;]+"), 
    NA_character_
  ),
  
  # build the short sentence
  Final_Summary = case_when(
    !is.na(Main_Regulator) & Core_Function != "Uncharacterized/Unknown Function" ~ 
      paste0(Core_Function, " (Regulated by ", Main_Regulator, ")"),
    
    !is.na(Main_Regulator) & Core_Function == "Uncharacterized/Unknown Function" ~ 
      paste0("Unknown Function (Regulated by ", Main_Regulator, ")"),
    
    TRUE ~ Core_Function
  )
)

# ==============================================================================
# 3. Align and sort strictly by the external layout (main change)
# ==============================================================================
summary_table <- module_order_df %>%
  # merge the external Module list with Node_ID of the summary table, adding SubRegion and Region
  left_join(summary_table_raw, by = c("Module" = "Node_ID")) %>%
  rename(Node_ID = Module) %>%
  
  # reorder by the row order of the layout file
  arrange(match(Node_ID, exact_module_sequence)) %>%
  
  # modules missing from the enrichment results are kept with NA in other columns; to drop them, uncomment the next line:
  # filter(!is.na(Type)) %>%
  
  # ==============================================================================
# --- step 5: final column order (SubRegion added) ---
# ==============================================================================
dplyr::select(
  Node_ID, Type, Group, Region, SubRegion,   # <-- first group of columns, SubRegion added
  Representation,                           # <-- representative function extracted earlier (kept)
  Final_Summary,                            # <-- new one-sentence summary
  Best_qvalue, 
  TIGR_Info, COG_Info, KEGG_Info, MBGD_Info,                 # <-- detailed categories (kept)
  Regulon_Info, Operon_Info, Kmodule_Info                  # <-- detailed categories (kept)
)

# ==============================================================================
# 4. Save the results
# ==============================================================================

# save as RDS
saveRDS(summary_table, file.path(base_path, "Table3_Module_Functional_Summary.RDS"))

# save as Excel
write_xlsx(summary_table, file.path(base_path, "Table3_Module_Functional_Summary.xlsx"))

cat("Table 3 generated, sorted by the external mapping order and with SubRegion added.\n")

# print the five most important columns to check the order and new columns
print(head(summary_table %>% dplyr::select(Node_ID, Region, SubRegion, Representation, Final_Summary)))







#####Add functional annotation to the Cytoscape node file used for colouring #####
####################################################################################
####################################################################################add functional annotation for Cytoscape
####################################################################################

# ==============================================================================
# . Build the final table
# ==============================================================================

MBGD_anno <- read.table("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/MBGD_anno.txt", 
                        header = T, sep = "\t", quote = "", fill = TRUE, stringsAsFactors = FALSE) %>%
  mutate(anno_short = ifelse(nchar(Descri) > 10, 
                             paste0(substr(Descri, 1, 10), "..."), 
                             Descri)) %>%
  filter(!is.na(color_name) & color_name != "") %>%
  # 3. New step: remove the trailing numbers of color_name
  mutate(color_name = gsub("[0-9]+", "", color_name))%>% 
  rename(Annotation = category) %>%
  select(-Descri) %>% 
  distinct(Annotation, .keep_all = TRUE) %>%
  ######## keep only the MBGD annotation
  filter(grepl("mbgd", Annotation, ignore.case = TRUE))
  
  
Ec_anno <- read.table("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Ec_gene_anno.txt", header = T, sep = "\t", quote = "", fill = TRUE)
Gene_Module <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Escherichia_coli_single_network_node_U15Gephi.RDS") %>%
  dplyr::select(Gene = id, Module = Step_1)
Module_Group <- read.table('/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/Module(Cyto)_relation_node(without labels).txt', header = TRUE, sep = "\t", check.names = FALSE, quote = "") %>%  dplyr::select(Module = Node, Group )
Module_region <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Module_region.rds")  %>% dplyr::select(Module = Module_Name , Region) %>% distinct()


Gene_Module_anno <- Gene_Module %>% left_join(Module_Group, by = c("Module")) %>% left_join(Module_region, by = c( "Module")) %>%
  left_join(Ec_anno, by = c("Gene" = "Ec_clustid")) %>%
  select(Gene, Module ,Group,Region, KEGG = kegg_anno, COG = cog_anno, TIGR = tigr_anno, MBGD = mbgd_anno)
saveRDS(Gene_Module_anno, "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Module_Gene_Region_Annotation.RDS")

#########Choose the main annotation of each module ##########
library(dplyr)
library(tidyr)
library(stringr)
# ==============================================================================
# create Module Summarize
# ==============================================================================

# 1. Reshape: merge the four annotation columns into one for counting
long_anno <- Gene_Module_anno %>%
  pivot_longer(
    cols = c(KEGG, COG, TIGR, MBGD), 
    names_to = "Source", 
    values_to = "Annotation"
  ) %>%
  # remove NA and empty strings
  filter(!is.na(Annotation) & Annotation != "") %>%
  left_join(MBGD_anno, by = "Annotation") %>%
  filter(!is.na(anno_short))  # keep only rows with an MBGD annotation)

# 2. Count each annotation within each module
module_anno_counts <- long_anno %>%
  count(Module, Group, Region, Annotation,anno_short,color_name, name = "Freq") %>%
  arrange(Module, desc(Freq)) %>%
  filter(!is.na(color_name))
# 3. Find the top candidates of each module (most frequent annotations)
# note: a module can keep several rows here (ties)
top_candidates <- module_anno_counts %>%
  group_by(Module) %>%
  filter(Freq == max(Freq)) %>%
  ungroup()

# 4. Compute group-level popularity (for tie-breaking)
# logic: count in how many modules of the group an annotation is a top candidate
group_popularity <- top_candidates %>%
  # make sure each module votes once per annotation (usually unique after filter, but to be safe)
  distinct(Group, Module, Annotation) %>% 
  count(Group, Annotation, name = "Group_Score")

# 5. Final selection: add the group score and choose one Summarize_anno
# 5. Final selection: add the group score and choose one Summarize_anno
Module_summarize <- top_candidates %>%
  # join the group score
  left_join(group_popularity, by = c("Group", "Annotation")) %>%
  group_by(Module) %>%
  # add a random column for the final random choice
  mutate(Random_Tie_Breaker = runif(n())) %>%
  # sort priority: Module(Cyto)_relation_node(latest label and colour version)
  # 1. Freq (count within the module, main criterion)
  # 2. Group_Score (popularity within the group, main tie-breaker)
  # 3. Random (last resort)
  arrange(desc(Freq), desc(Group_Score), Random_Tie_Breaker) %>%
  # take the first
  slice(1) %>%
  ungroup() %>%
  # select the final columns (Summarize_anno still the raw value with decimals)
  select(Module, Region, anno_short, Function_color = color_name)

# read first
Cyto_node <- read.table("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/Module(Cyto)_relation_node(without labels).txt", 
                              header = TRUE, 
                              sep = "\t", 
                              check.names = FALSE,
                              quote = "") # quote="" avoids read errors caused by quote characters

# rename the last column to Module_color_mapping
# (assumes it is the last column, per the earlier names output)
colnames(Cyto_node)[ncol(Cyto_node)] <- "Module_color_mapping"


##modules chosen by hand
manual_modules <- c("S1_M1", "S1_M307", "S1_M44", "S1_M179", "S1_M11")
# then merge
Cyto_node_final <- Cyto_node %>%
  left_join(Module_summarize, by = c("Node" = "Module")) %>%
 # rename(Function_color = color_name) %>%
  mutate(
    Region_color = case_when(
      Region == "Region_1" ~ "hotpink" ,  # purple
      Region == "Region_2" ~ "darkolivegreen",  # pink / magenta
      Region == "Region_3" ~ "mediumpurple" ,  # olive green
      Region == "Region_4" ~ "turquoise",  # cyan / teal
      TRUE ~ "white"                      # other regions grey by default
    ),
    # new rule: white if Module_color_mapping is grey, otherwise unchanged
    Module_color_mapping = if_else(Module_color_mapping == "grey", "white", Module_color_mapping),
    Module_color_mapping = if_else(Node %in% manual_modules, "lightgrey", Module_color_mapping),
    Function_color = if_else(is.na(Function_color), "white", Function_color), # Function_color also grey when there is no annotation
   # Function_color = if_else(Function_color == "gray", "white", Function_color),
    Node_Id = str_remove(Node_name, "Module_"),
    anno_short = if_else(is.na(anno_short), Node_Id, anno_short)
  )  

write.table(Cyto_node_final,'/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/Module(Cyto)_relation_node.txt', sep = "\t", row.names = F, quote = F)  
  


  
##### Plot the colour legend #####
library(ggplot2)
library(dplyr)
MBGD_color <- MBGD_anno %>% filter(!str_detect(Annotation, "\\.")) 
# Node_name,Module_color_mapping   
# Region,Region_color   
# anno_short,Function_color

# 1. Extract the unique regions and their colours
legend_data <- MBGD_color %>%
  #filter(!Region_color == "white") %>%    ## changed
  #select(color_name,anno_short) %>%   ## changed  
  distinct() %>% 
  arrange(Annotation)     ##changed 

# 2. Draw a legend-only plot
p_legend <- ggplot(legend_data, aes(x = 1, y = anno_short, fill = color_name)) +        #changed
  geom_tile(width = 0.5, height = 0.5) +  # draw the colour boxes
  scale_fill_identity() +                 # key: tell ggplot to use the colour names in the column directly, not assign them
  geom_text(aes(label = anno_short), x = 1.6, hjust = 0, size = 5) + # add text labels                     # changed
  theme_void() +                          # remove axes
  xlim(0.5, 3) +                          # adjust the canvas
  labs(title = "MBGD Annotation Color Legend" )

# 3. Show
print(p_legend)


  
  
  