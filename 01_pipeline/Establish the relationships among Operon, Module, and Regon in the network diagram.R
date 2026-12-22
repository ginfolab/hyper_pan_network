# ==============================================================================
# 0. Prepare the data (example data; use your own variables when running)
# ==============================================================================
# thresholds
Strict_Simp_Cut <- 0.8 
Perfect_F_Cut   <- 0.8 
#Overlap_F_Cut   <- 0.2 
minModuleSize <- 5  # minimum module size
minOverlapSize <- 2  # minimum number of shared genes

library(dplyr)
library(stringr) # needed for str_detect
library(tidyverse)
library(stringr)
Core_gene_module <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/clustid2Module2Step.RDS") %>%
  select(Ec_id = id, Module = Step_1) %>%
  mutate(Module = str_replace_all(Module, "S1_M", "Module_")) %>%
  group_by(Module) %>%
  summarize(Ec_id = paste(Ec_id, collapse = ",")) 

Core_gene_other_info <- read.table('/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/Module(Cyto)_relation_node(without labels).txt',header = T,sep = "\t") %>%
  select(Module = Node, Size, Group) %>%
  mutate(Module = str_replace_all(Module, "S1_M", "Module_")) 
Core_network_node_table <- Core_gene_module %>% left_join(Core_gene_other_info, by = "Module")


Function_term_table <- read.table("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/Regulon&Operon_Node.txt",header = T,sep = "\t") %>%
  filter(Type %in% c("Regulon","Operon")) %>%
  rename(Term = Node) 


Hyperedge <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Escherichia_coli_closed_U15.RDS")



# ==============================================================================
# 1. Expand the data and prepare global sizes
# ==============================================================================
message("Step 1: expanding and preprocessing the data...")

# expand the Module table
module_genes <- Core_network_node_table %>%
  filter(Size >= minModuleSize) %>%  # [change] filter here: keep only modules with size >= 5
  select(Module, Module_Size = Size, Ec_id) %>%
  separate_rows(Ec_id, sep = ",\\s*") %>% 
  mutate(Ec_id = str_trim(Ec_id))

# expand the Term table
term_genes <- Function_term_table %>%
  select(Term, Type, Term_Size = Size, members) %>%
  separate_rows(members, sep = ",\\s*") %>%
  rename(Ec_id = members) %>%
  mutate(Ec_id = str_trim(Ec_id))

# prepare the lookup table of global sizes
Global_Size_Map <- term_genes %>%
  distinct(Term, Type, Term_Size)

# expand the hyperedge data (for later use)
hyper_long <- Hyperedge %>%
  mutate(HID = row_number()) %>% 
  select(HID, Universality, Itemsets) %>%
  separate_rows(Itemsets, sep = ",\\s*") %>% 
  rename(Ec_id = Itemsets) %>%
  mutate(Ec_id = str_trim(Ec_id))

# ==============================================================================
# 2. Compute the filtering measures (Result_Mapping)
# ==============================================================================
message("Step 2: computing F-scores and filtering (valid operons)...")



# compute the initial mapping
Result_Mapping_Raw <- module_genes %>%
 
  inner_join(term_genes, by = "Ec_id") %>% 
  group_by(Module, Term, Type, Module_Size, Term_Size) %>%
  summarise(Overlap_Count = n(), .groups = "drop") %>% 
  #decides which terms qualify as separate nodes
  filter(Overlap_Count >= minOverlapSize) %>%      
  mutate(
    Precision = Overlap_Count / Module_Size,
    Recall = Overlap_Count / Term_Size,
    F_score = (2 * Precision * Recall) / (Precision + Recall)
  ) %>%
  mutate(Mapping_state = case_when(
    F_score >= Perfect_F_Cut ~ "Perfect_Match",
    Precision >= Strict_Simp_Cut ~ "Module_is_Subset",
    Recall >= Strict_Simp_Cut ~ "Module_Contains_Term",
    Overlap_Count >= minOverlapSize ~ "Partial Overlap",
    TRUE ~ "No_mapping"
  )) %>%
  filter(Mapping_state != "No_mapping") %>%
  select(Module, Term, Term_Size, Type, Overlap_Count, F_score, Precision, Recall, Mapping_state)

# ==============================================================================
# 3. [main change] Rebuild the target sets (valid operons vs Other_genes)
# ==============================================================================
message("Step 3: rebuilding the target sets (invalid operons go to Other_genes)...")

# 3.1 Extract the valid operons
# keep only operons that appear in Result_Mapping_Raw
Valid_Operons_List <- Result_Mapping_Raw %>%
  filter(Type == "Operon") %>%
  select(Module, Target_Name = Term) %>%
  distinct() %>%
  mutate(Target_Type = "Operon")

# get the genes of the valid operons
Set_Valid_Operons <- Valid_Operons_List %>%
  inner_join(term_genes, by = c("Target_Name" = "Term"),relationship = "many-to-many") %>%
  select(Module, Target_Name, Target_Type, Ec_id)

# 3.2 Define Other_genes (former No_Operon + discarded operons)
# logic: genes of a module that are not in Set_Valid_Operons go to Other_genes
Genes_In_Valid <- Set_Valid_Operons %>%
  select(Module, Ec_id) %>%
  distinct() %>%
  mutate(Is_Valid = TRUE)

Set_Other_Genes <- module_genes %>%
  left_join(Genes_In_Valid, by = c("Module", "Ec_id")) %>%
  filter(is.na(Is_Valid)) %>% # unmatched
  select(Module, Ec_id) %>%
  mutate(
    Target_Name = "Other_genes",  # [renamed] now Other_genes
    Target_Type = "Other_genes"
  )

# 3.3 Merge into the new All_Targets (the only basis for the plots below)
New_All_Targets <- bind_rows(Set_Valid_Operons, Set_Other_Genes)

# compute the new local overlap (for node ID and size)
New_Target_Local_Stats <- New_All_Targets %>%
  group_by(Module, Target_Name, Target_Type) %>%
  summarise(Local_Overlap_Count = n(), .groups = "drop")

# ==============================================================================
# 4. Prepare the Cytoscape node mapping (based on New_All_Targets)
# ==============================================================================
message("Step 4: preparing the Cytoscape ID mapping...")

# 4.1 ID rules
Generate_Node_ID <- function(name, type, module, overlap) {
  if_else(type == "Other_genes",
          paste0(module, "_", name), # Module_1_Other_genes
          paste0(module, "_", name, "(", overlap, ")")) # Module_1_lacZYA(3)
}

# 4.2 Build the node-gene dictionary
# A. Regulons (those appearing in Result_Mapping)
# note: Result_Mapping_Raw holds the regulon matches; extract them
Valid_Regulons <- Result_Mapping_Raw %>% filter(Type == "Regulon") %>% select(Regulon_Name = Term) %>% distinct()

Dict_Regulon <- Valid_Regulons %>%
  inner_join(term_genes, by = c("Regulon_Name" = "Term")) %>%
  select(Node_ID = Regulon_Name, Ec_id) %>%
  distinct()

# B. Targets (based on New_All_Targets)
Dict_Target <- New_All_Targets %>%
  left_join(New_Target_Local_Stats, by = c("Module", "Target_Name", "Target_Type")) %>%
  mutate(Node_ID = Generate_Node_ID(Target_Name, Target_Type, Module, Local_Overlap_Count)) %>%
  select(Node_ID, Ec_id) %>%
  distinct()

# merge the dictionaries
Dict_All_Nodes <- bind_rows(Dict_Regulon, Dict_Target) %>% distinct()

# 4.3 Map the hyperedges
Node_Hyper_Map <- Dict_All_Nodes %>%
  inner_join(hyper_long, by = "Ec_id") %>%
  select(Node_ID, HID, Universality) %>%
  distinct()

# ==============================================================================
# 5. Build the edge table
# ==============================================================================
message("Step 5: building the edge table (valid operons and Other_genes only)...")

# --- 5.1 Regulon regulation edges ---
# recompute the F-score between regulons and New_All_Targets
# because Result_Mapping covers all terms, it must now be mapped to the specific node IDs

# take the regulon part of Result_Mapping
Regulon_Edges_Base <- Result_Mapping_Raw %>%
  filter(Type == "Regulon") %>%
  select(Module, Regulon_Name = Term, F_score, Overlap_Count)

# key: which valid operon (or Other_genes) is each regulon linked to?
# Result_Mapping does not record regulon -> operon links directly
# each row of Result_Mapping is a (Module, Term) pair; for a regulon term this only says that the regulon overlaps the module
# it does not say which operon of the module the regulon regulates
# [the regulon -> New_All_Targets links must be recomputed]

# recompute the overlap of regulons with New_All_Targets
Edges_Regulon_Target <- Valid_Regulons %>%
  inner_join(term_genes, by = c("Regulon_Name" = "Term")) %>% # expand regulon genes
  select(Regulon_Name, Ec_id) %>%
  inner_join(New_All_Targets, by = "Ec_id",relationship = "many-to-many") %>% # match to the specific targets within the module
  group_by(Module, Regulon_Name, Target_Name, Target_Type) %>%
  summarise(Overlap_Count = n(), .groups = "drop") %>%
  # join sizes to compute the F-score
  left_join(Global_Size_Map %>% select(Regulon_Name = Term, R_Size = Term_Size), by = "Regulon_Name") %>%
  left_join(New_Target_Local_Stats, by = c("Module", "Target_Name", "Target_Type")) %>% # target size: local
  left_join(Global_Size_Map %>% select(Target_Name = Term, O_Size_Global = Term_Size), by = "Target_Name") %>%
  mutate(
    # denominator: global for regulons and operons, local for Other_genes
    Denom_Target = if_else(Target_Type == "Operon", as.numeric(O_Size_Global), as.numeric(Local_Overlap_Count)),
    Precision = Overlap_Count / as.numeric(R_Size),
    Recall = Overlap_Count / Denom_Target,
    F_score = (2 * Precision * Recall) / (Precision + Recall)
  ) %>%
  # filter again (edge quality); decides which links are drawn
  filter(
   # F_score >= Overlap_F_Cut, 
    Overlap_Count >= minOverlapSize) %>%           
  mutate(
    Source_Node = Regulon_Name,
    Target_Node = Generate_Node_ID(Target_Name, Target_Type, Module, Local_Overlap_Count),
    Interaction = "Regulates",
    Module_Context = Module
  ) %>%
  select(Source_Node, Target_Node, F_score, Overlap_Count, Module_Context, Interaction)

# compute the hyperedge weight of regulon edges
Regulon_Weights <- Edges_Regulon_Target %>%
  select(Source_Node, Target_Node) %>% distinct() %>%
  inner_join(Node_Hyper_Map, by = c("Source_Node" = "Node_ID"), relationship = "many-to-many") %>%
  rename(HID_S = HID, U_S = Universality) %>%
  inner_join(Node_Hyper_Map, by = c("Target_Node" = "Node_ID", "HID_S" = "HID")) %>%
  group_by(Source_Node, Target_Node) %>%
  summarise(Median_Universality = median(U_S), .groups = "drop")

Cyto_Edge_Regulon_Weighted <- Edges_Regulon_Target %>%
  left_join(Regulon_Weights, by = c("Source_Node", "Target_Node")) %>%
  mutate(Median_Universality = replace_na(Median_Universality, 0))

# --- 5.2 Links between targets within a module ---
Internal_Targets_Info <- New_All_Targets %>%
  left_join(New_Target_Local_Stats, by = c("Module", "Target_Name", "Target_Type")) %>%
  mutate(Node_ID = Generate_Node_ID(Target_Name, Target_Type, Module, Local_Overlap_Count)) %>%
  select(Node_ID, Parent_Module = Module) %>% distinct() %>%
  inner_join(Node_Hyper_Map, by = "Node_ID")

Internal_Edges_Calc <- Internal_Targets_Info %>%
  rename(Node_A = Node_ID, U_Val = Universality) %>%
  inner_join(Internal_Targets_Info %>% select(Node_B = Node_ID, Parent_Module, HID, U_Val = Universality), 
             by = c("Parent_Module", "HID", "U_Val"), relationship = "many-to-many") %>%
  filter(Node_A < Node_B) %>% 
  group_by(Node_A, Node_B, Parent_Module) %>%
  summarise(Median_Universality = median(U_Val), .groups = "drop")

Cyto_Edge_Internal <- Internal_Edges_Calc %>%
  mutate(
    Source_Node = Node_A, Target_Node = Node_B,
    F_score = 0, Overlap_Count = 0,
    Module_Context = Parent_Module, Interaction = "Hyperedge_Connection"
  ) %>%
  select(colnames(Cyto_Edge_Regulon_Weighted))

# merge all edges
Cyto_Edge_Combined <- bind_rows(Cyto_Edge_Regulon_Weighted, Cyto_Edge_Internal)

# ==============================================================================
# 6. Build the node table
# ==============================================================================
message("Step 6: building the node table (Target = local size, Regulon = global size)...")

# A. Target nodes (valid operons + Other_genes)
Nodes_Targets <- New_All_Targets %>%
  distinct(Module, Target_Name, Target_Type) %>%
  left_join(New_Target_Local_Stats, by = c("Module", "Target_Name", "Target_Type")) %>%
  mutate(
    Node_ID = Generate_Node_ID(Target_Name, Target_Type, Module, Local_Overlap_Count),
    Node_Type = Target_Type,
    Parent_Module = Module,
    Display_Label = if_else(Target_Type == "Other_genes", Target_Name, paste0(Target_Name, "(", Local_Overlap_Count, ")")),
    Size = Local_Overlap_Count # use the local size
  ) %>%
  select(Node_ID, Node_Type, Parent_Module, Display_Label, Size)

# B. Regulon nodes
Nodes_Regulons <- data.frame(Node_ID = unique(Cyto_Edge_Combined$Source_Node)) %>%
  filter(Node_ID %in% Cyto_Edge_Regulon_Weighted$Source_Node) %>% 
  mutate(Node_Type = "Regulon", Parent_Module = NA, Display_Label = Node_ID) %>%
  left_join(Global_Size_Map %>% select(Node_ID = Term, R_Size = Term_Size), by = "Node_ID") %>%
  mutate(Size = coalesce(as.numeric(R_Size), 5)) %>%
  select(Node_ID, Node_Type, Parent_Module, Display_Label, Size)

Color_Map <- c(
  "Regulon"     = "#377EB8", 
  "Operon"      = "#C62828", 
  "Other_genes" = "#B0BEC5"  
)

Cyto_Node_Final <- bind_rows(Nodes_Targets, Nodes_Regulons) %>% 
  distinct(Node_ID, .keep_all = TRUE) %>%
  # [key change] add a Color column
  mutate(
    Node_Color = case_when(
      Node_Type == "Regulon" ~ Color_Map["Regulon"],
      Node_Type == "Operon"  ~ Color_Map["Operon"],
      Node_Type == "Other_genes" ~ Color_Map["Other_genes"],
      TRUE ~ "#000000" # default black (safety)
    )
  )
# ==============================================================================
# 7. Handle isolated nodes and export
# ==============================================================================
message("Step 7: handling isolated nodes and exporting...")

Connected_Nodes <- unique(c(Cyto_Edge_Combined$Source_Node, Cyto_Edge_Combined$Target_Node))
Isolated_Nodes <- Cyto_Node_Final %>% filter(!Node_ID %in% Connected_Nodes)

if(nrow(Isolated_Nodes) > 0) {
  Dummy_Edges <- Isolated_Nodes %>%
    mutate(
      Source_Node = Node_ID, Target_Node = Node_ID,
      F_score = 0, Overlap_Count = 0, Median_Universality = 0,
      Module_Context = Parent_Module, Interaction = "Isolated"
    ) %>%
    select(colnames(Cyto_Edge_Combined))
  Cyto_Edge_Final_Export <- bind_rows(Cyto_Edge_Combined, Dummy_Edges)
} else {
  Cyto_Edge_Final_Export <- Cyto_Edge_Combined
}

Out_Path <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/"
if(!dir.exists(Out_Path)) dir.create(Out_Path, recursive = TRUE)

write.table(Cyto_Node_Final, paste0(Out_Path, "Cyto_Node_Table.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(Cyto_Edge_Final_Export, paste0(Out_Path, "Cyto_Edge_Table_Complete.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

message("Done. Network simplified: only operons passing the filter are kept; the rest go to Other_genes.")






# ==============================================================================
# 8. [added] Filter modules by color_mapping_df (top 11)
# ==============================================================================
message("Step 8: filtering the final network by color_mapping_df...")
color_mapping_df <- readRDS("/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Top_Module_color_S1.RDS") %>%
  select(Module_N,color_mapping)
  
# assumes color_mapping_df exists and has a Module_N column
# if there is no Module_N, run first: 
# color_mapping_df <- color_mapping_df %>% mutate(Module_N = str_replace_all(Module, "S1_M", "Module_"))

# 1. Get the list of target modules
Target_Modules <- unique(color_mapping_df$Module_N)
message(paste("Number of modules to keep:", length(Target_Modules)))

# 2. Filter target nodes (operons and Other_genes)
# logic: keep only nodes whose Parent_Module is in the target list
Filtered_Nodes_Targets <- Cyto_Node_Final %>%
  filter(Node_Type != "Regulon") %>%
  filter(Parent_Module %in% Target_Modules)

# 3. Filter regulon nodes
# logic: a regulon has no module, but is kept if it links to a kept target
# first get the IDs of the kept targets
Keep_Target_IDs <- Filtered_Nodes_Targets$Node_ID

# find the regulons linked to these targets in the edge table
Related_Regulons <- Cyto_Edge_Final_Export %>%
  filter(Target_Node %in% Keep_Target_IDs) %>%
  filter(Source_Node %in% Cyto_Node_Final$Node_ID[Cyto_Node_Final$Node_Type == "Regulon"]) %>%
  pull(Source_Node) %>%
  unique()

Filtered_Nodes_Regulons <- Cyto_Node_Final %>%
  filter(Node_ID %in% Related_Regulons)

# 4. Merge the final node table
Cyto_Node_Filtered <- bind_rows(Filtered_Nodes_Targets, Filtered_Nodes_Regulons)

# 5. Filter the edge table
# logic: both Source and Target must be in the filtered node table
Valid_Node_IDs <- Cyto_Node_Filtered$Node_ID

Cyto_Edge_Filtered <- Cyto_Edge_Final_Export %>%
  filter(Source_Node %in% Valid_Node_IDs & Target_Node %in% Valid_Node_IDs)





# ==============================================================================
# 9. Export the filtered files
# ==============================================================================
Out_Path <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/"
if(!dir.exists(Out_Path)) dir.create(Out_Path, recursive = TRUE)

# export the node table
write.table(Cyto_Node_Filtered, 
            paste0(Out_Path, "Cyto_Node_Table_Filtered.txt"), 
            sep = "\t", quote = FALSE, row.names = FALSE)

# export the edge table
write.table(Cyto_Edge_Filtered, 
            paste0(Out_Path, "Cyto_Edge_Table_Filtered.txt"), 
            sep = "\t", quote = FALSE, row.names = FALSE)

message(paste("Filtering done."))
message(paste("Nodes before:", nrow(Cyto_Node_Final), "-> nodes after:", nrow(Cyto_Node_Filtered)))
message(paste("Edges before:", nrow(Cyto_Edge_Final_Export), "-> edges after:", nrow(Cyto_Edge_Filtered)))

"#377EB8"
"#E41A1C"
"#B0BEC5"
"#2A9D8F"
"#E41A1C"
"#BDC3C7"
"#F1C40F"


library(tidyverse)
library(tidygraph)
library(ggraph)
# ==============================================================================
# 0. Data preparation (modified)
# ==============================================================================

# add colours to the node table and a new column for label colour
Node_With_Color <- Cyto_Node_Filtered %>%
  left_join(color_mapping_df %>% select(Module_N, Module_Color = color_mapping), 
            by = c("Parent_Module" = "Module_N")) %>%
  mutate(
    # 1. Node colour (unchanged)
    Final_Color = if_else(is.na(Module_Color), "#333", Module_Color),
    Size = as.numeric(Size),
    
    # 2. [added] Label colour (operons light grey, regulons black)
    # tip: 'gray60' is easier to read on white than 'lightgray'; use 'gray80' if too dark
    Node_Text_Color = if_else(Node_Type == "Regulon", "black", "gray60") 
  )

# edge colours (unchanged)
Edge_With_Color <- Cyto_Edge_Filtered %>%
  left_join(Node_With_Color %>% select(Node_ID, Target_Node_Color = Final_Color), 
            by = c("Target_Node" = "Node_ID"))

# ==============================================================================
# 1. Build the graph and compute the layout
# ==============================================================================

tbl_g <- tbl_graph(nodes = Node_With_Color, edges = Edge_With_Color) %>%
  mutate(degree = centrality_degree()) 

set.seed(123) 
Layout_Data <- create_layout(tbl_g, layout = "fr", weights = Median_Universality + 0.1)

# compute label positions and colours
Module_Labels <- Layout_Data %>%
  filter(Node_Type != "Regulon", !is.na(Parent_Module)) %>% 
  group_by(Parent_Module) %>%
  summarise(
    x = mean(x),             
    y = min(y) - 1,          
    # [key] use Final_Color so labels match node colours
    Label_Color = first(Final_Color) 
  )

# ==============================================================================
# 2. Plot (modified)
# ==============================================================================

p <-ggraph(Layout_Data) + 
  
  # --- 1. Edges (unchanged) ---
  geom_edge_link(
    aes(
      width = F_score,
      color = Target_Node_Color, 
      filter = Interaction == "Regulates" 
    ),
    alpha = 0.6,
    arrow = arrow(length = unit(2, 'mm'), type = "closed"), 
    end_cap = circle(2, 'mm') 
  ) +
  
  # --- 2. Nodes (unchanged) ---
  geom_node_point(
    aes(
      size = Size,            
      color = Final_Color,    
      filter = Node_Type != "Regulon" 
    ),
    alpha = 0.9
  ) +
  
  geom_node_point(
    aes(
      size = Size,
      filter = Node_Type == "Regulon"
    ),
    color = "#333333", 
    shape = 18,        
    alpha = 1
  ) +
  
  # --- 3. Module names (colour changed) ---
  geom_text(
    data = Module_Labels,      
    aes(
      x = x, 
      y = y, 
      label = Parent_Module,
      color = Label_Color  # colour taken from the data instead of fixed "black"
    ), 
    size = 5,                  
    fontface = "bold",         
    vjust = -0.2,                
    alpha = 0.8 # slightly higher opacity, because coloured text is harder to read than black
  ) +
  
  # --- 4. Node labels (colour changed) ---
  geom_node_text(
    aes(
      label = Display_Label,
      color = Node_Text_Color # use the new colour column
    ),
    size = 2,
    repel = TRUE, 
    bg.color = "white", 
    bg.r = 0.1
  ) +
  
  # --- 5. Appearance ---
  scale_edge_width(range = c(0.2, 1.5)) + 
  scale_size(range = c(2, 8)) +           
  
  # [important] colour strings are mapped in aes, so scale_color_identity is required
  # it makes ggplot use strings such as "red", "#333", "gray60" directly as colours
  scale_color_identity() +                 
  scale_edge_color_identity() +
  
  theme_graph() +                         
  theme(legend.position = "none")


p

ggsave(filename = "Operons and regulators of the ten largest modules.pdf", plot = p, width = 12, height = 10, device = "pdf")



