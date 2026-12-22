# Figure S9B prerequisite, per-dataset IM / IG / CG / Acc edge strength and Q_c for the 666 units.
# Port of "edge distribution of the modules in each dataset (script for the submitted Figures S10 and S11).R" (edge typing, counting and per-dataset network unchanged)
# plus the Q_c formula of "Calculate the Modularities of communities in each dataset (as stated in Figure 5).R".
# Check: with the original 617-module partition it reproduces the original d_* columns, Valid_Nodes and Q_c of GSE102381 exactly.
# Changes for the 666-unit partition:
#   - communities = units (inputs/units_666_genes.csv) with >= 5 genes and a Region (inherited from the parent module)
#   - groups = groups (inputs/groups_65_units.csv); an isolated unit gets a group of its own, so its edges to other units are CG
#   - Q_c recomputed for the units in each dataset's top-5% network (same formula as the original Q_c)
#   - clades from Dataset_Clade_Mapping.txt (the file whose labels the original S9 used)
suppressMessages({library(dplyr); library(tidyr); library(stringr); library(readr); library(purrr); library(parallel)})
B   <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/"
OUT <- paste0(B, "FigureS9B_scheme2/")
FDR_THRESHOLD <- 0.05; TOP_PROP <- 0.05; PCC_power <- 1; MIN_NODES <- 3

Module_anno <- readRDS(paste0(B, "Module_Gene_Region_Annotation.RDS")) %>% mutate(Raw_Gene_ID = str_remove(Ec_clustid, "^Ec_"))
pairwise_Edge <- readRDS(paste0(B, "Escherichia_coli_2items_AP0.5PCC_Uall.RDS")) %>% filter(Universality >= 15)
clade_df <- read.delim(paste0(B, "Dataset_Clade_Mapping.txt")) %>% distinct(Dataset, Clade)

U <- read_csv(paste0(OUT, "inputs/units_666_genes.csv"), show_col_types = FALSE)
G <- read_csv(paste0(OUT, "inputs/groups_65_units.csv"), show_col_types = FALSE)
ug <- U %>% select(unit, parent) %>% left_join(G %>% select(group, unit), by = "unit") %>%
  mutate(Group2 = if_else(is.na(group), paste0("Iso_", unit), group))
ul <- U %>% select(unit, genes) %>% separate_rows(genes, sep = ";") %>% rename(Gene = genes)
modreg <- Module_anno %>% filter(!is.na(Region)) %>% distinct(Module, Region, SubRegion)
anno2 <- ul %>% left_join(ug, by = "unit") %>% transmute(Raw_Gene_ID = str_remove(Gene, "^Ec_"), Module = unit, Group = Group2)
reg2 <- ug %>% inner_join(modreg, by = c("parent" = "Module")) %>% select(Community = unit, Region, SubRegion)
mm2 <- ul %>% filter(unit %in% reg2$Community)
dict2_all <- split(mm2$Gene, mm2$unit); dict2 <- dict2_all[lengths(dict2_all) >= 5]

hash2 <- pairwise_Edge %>% separate(Itemsets, into = c("Gene1","Gene2"), sep = ",", remove = FALSE) %>%
  mutate(Gene1_clean = str_remove(Gene1,"^Ec_"), Gene2_clean = str_remove(Gene2,"^Ec_")) %>%
  left_join(anno2, by = c("Gene1_clean" = "Raw_Gene_ID")) %>% rename(Module1 = Module, Group1 = Group) %>%
  left_join(anno2, by = c("Gene2_clean" = "Raw_Gene_ID")) %>% rename(Module2 = Module, Group2 = Group) %>%
  mutate(Edge_type = case_when(is.na(Module1) | is.na(Module2) ~ NA_character_,
                               Module1 == Module2 ~ "IM", Group1 == Group2 ~ "IG", TRUE ~ "CG")) %>%
  filter(!is.na(Edge_type)) %>%
  mutate(Ordered_Pair = if_else(Gene1_clean < Gene2_clean, paste0(Gene1_clean,"_",Gene2_clean), paste0(Gene2_clean,"_",Gene1_clean))) %>%
  select(Ordered_Pair, Dict_Edge = Edge_type) %>% distinct(Ordered_Pair, .keep_all = TRUE)

top_edges <- function(rds_file) {
  net_df <- readRDS(rds_file)
  sig <- net_df %>% filter(FDR < FDR_THRESHOLD); rm(net_df)
  if (nrow(sig) < 10) return(NULL)
  sig %>% arrange(desc(abs(Correlation))) %>% slice_head(prop = TOP_PROP) %>%
    separate(Genepair, into = c("Gene1","Gene2"), sep = ",") %>%
    mutate(G1_pure = str_remove(Gene1,"^Ec_"), G2_pure = str_remove(Gene2,"^Ec_"),
           Ordered_Pair = if_else(G1_pure < G2_pure, paste0(G1_pure,"_",G2_pure), paste0(G2_pure,"_",G1_pure)),
           Gene1_full = paste0("Ec_",G1_pure), Gene2_full = paste0("Ec_",G2_pure),
           edge_weight = abs(Correlation)^PCC_power, dataset = dataset[1])
}
eval_scheme <- function(ve, anno, hash, dict) {
  ve <- ve %>%
    left_join(anno, by = c("G1_pure" = "Raw_Gene_ID")) %>% rename(Module1 = Module, Group1 = Group) %>%
    left_join(anno, by = c("G2_pure" = "Raw_Gene_ID")) %>% rename(Module2 = Module, Group2 = Group) %>%
    left_join(hash, by = "Ordered_Pair") %>%
    mutate(Final_Edge_Type = case_when(!is.na(Dict_Edge) ~ paste0("Signed_", Dict_Edge),
                                       is.na(Module1) | is.na(Module2) ~ "Acc",
                                       Module1 == Module2 ~ "Unsigned_IM", Group1 == Group2 ~ "Unsigned_IG",
                                       TRUE ~ "Unsigned_CG"))
  nodes <- unique(c(ve$Gene1_full, ve$Gene2_full))
  total_m <- sum(abs(ve$Correlation))
  strength <- tapply(c(abs(ve$Correlation), abs(ve$Correlation)), c(ve$Gene1_full, ve$Gene2_full), sum)
  res <- map_dfr(names(dict), function(mod_name) {
    v <- intersect(dict[[mod_name]], nodes); n <- length(v)
    if (n < MIN_NODES) return(data.frame(Community = mod_name, Valid_Nodes = n, Possible_IM_Edges = 0, Modularity = NA,
      d_S_IM = 0, d_U_IM = 0, d_S_IG = 0, d_U_IG = 0, d_S_CG = 0, d_U_CG = 0, d_Acc = 0))
    me <- ve[ve$Gene1_full %in% v | ve$Gene2_full %in% v, ]
    inside <- me$Gene1_full %in% v & me$Gene2_full %in% v
    E_c <- sum(abs(me$Correlation[inside])); K_c <- sum(strength[v])
    w <- function(t) sum(me$edge_weight[me$Final_Edge_Type == t], na.rm = TRUE)
    data.frame(Community = mod_name, Valid_Nodes = n, Possible_IM_Edges = n*(n-1)/2,
      Modularity = E_c/total_m - (K_c/(2*total_m))^2,
      d_S_IM = w("Signed_IM"), d_U_IM = w("Unsigned_IM"), d_S_IG = w("Signed_IG")*0.5, d_U_IG = w("Unsigned_IG")*0.5,
      d_S_CG = w("Signed_CG")*0.5, d_U_CG = w("Unsigned_CG")*0.5, d_Acc = w("Acc"))
  })
  res$Dataset <- ve$dataset[1]; res
}

rds_files <- list.files(paste0(B, "PCC/correlation"), pattern = "\\.RDS$", full.names = TRUE)
dir.create(paste0(OUT, "per_dataset"), showWarnings = FALSE, recursive = TRUE)
one <- function(f) {
  dst <- paste0(OUT, "per_dataset/", sub("_all_gene_pairs.RDS", ".csv", basename(f)))
  if (file.exists(dst)) return(read_csv(dst, show_col_types = FALSE))
  ve <- top_edges(f); if (is.null(ve)) return(NULL)
  r <- eval_scheme(ve, anno2, hash2, dict2); write_csv(r, dst); r
}
res <- mclapply(rds_files, one, mc.cores = 4, mc.preschedule = FALSE)
raw <- bind_rows(res)
df <- raw %>% left_join(reg2, by = "Community") %>%
  left_join(ug %>% select(Community = unit, Parent_Module = parent, Group = Group2), by = "Community") %>%
  left_join(clade_df, by = "Dataset") %>% filter(!is.na(Region), !is.na(Clade)) %>%
  mutate(Ratio_Silenced = if_else(Valid_Nodes < MIN_NODES | Modularity < 0, 1, 0))
write_csv(df, paste0(OUT, "Raw_Weighted_Top5PCT_withModularity_PCC1_scheme2_units.csv"))
