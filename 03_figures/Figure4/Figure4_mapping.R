# Figure4_mapping.R - map old modules (617), units (666) and groups (65)
# to RegulonDB with the Figure 4 method, unchanged.
# Method = the earlier script "double-ring pie charts of the modules and RegulonDB (script for the submitted Figure 4).R":
#   overlap = shared genes; Precision = overlap / (K-12 genes of the entity, i.e. genes with a B number,
#   = Size_only_K12); Recall = overlap / Term_size; F = 2PR/(P+R); Perfect_F_Cut 0.8; minOverlapSize 1.
#   A (entity view): best term per entity, ordered by state (Perfect > Subset > Contains > Partial), then F,
#     then type priority Operon > RC_strict > RC_extended > Regulon.  B/C: best entity per operon / regulon.
# The original script read a precomputed table (Gephi/Module2Function(Remove_noK12).RDS). Here the same
# numbers are computed from gene sets; for the 617 modules this reproduces every count of Figure 4.
# Inputs (~/Desktop/Rwork/test/New_Escherichia_coli/): RegulonDB/The latest annotation of RegulonDB genes.RDS,
#   Module_Gene_Region_Annotation.RDS (B_name -> K-12 flag), Gephi/Module_relation_node1.RDS (S1 modules),
#   grp2_units_hyper.csv and group2_byNumber_hyper_c8_u9_g4.csv (outputs of 02_units_groups_Figure5).
suppressMessages({library(dplyr); library(tidyr); library(data.table)})
base_dir <- Sys.getenv("BASE", "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli"); S <- Sys.getenv("SCHEME2", ".")
A <- readRDS(file.path(base_dir, "RegulonDB/The latest annotation of RegulonDB genes.RDS")) %>% as.data.frame()
G <- readRDS(file.path(base_dir, "Module_Gene_Region_Annotation.RDS")) %>% as.data.frame()
mods <- readRDS(file.path(base_dir, "Gephi/Module_relation_node1.RDS")) %>% filter(Module_type == "S1") %>% as.data.frame()
u <- fread(file.path(S, "grp2_units_hyper.csv")); g2 <- fread(file.path(S, "group2_byNumber_hyper_c8_u9_g4.csv"))
sp <- function(s, sep = ",") unique(trimws(unlist(strsplit(s, sep))))
k12 <- setNames(!(is.na(G$B_name) | G$B_name == ""), G$Ec_clustid)
Perfect_F_Cut <- 0.8; minOverlapSize <- 1
terms <- rbindlist(lapply(seq_len(nrow(A)), function(i) data.table(Function_term = A$Function_term[i], gene = sp(A$Term_clustid[i]))))
tinfo <- data.table(Function_term = A$Function_term, Type = A$Type, Term_size = A$Term_size)
map_entities <- function(ids, gene_lists) {
  ent <- rbindlist(lapply(seq_along(ids), function(i) data.table(Id = ids[i], gene = gene_lists[[i]])))
  sz <- ent[, .(Size = .N, Size_only_K12 = sum(k12[gene], na.rm = TRUE)), by = Id]
  ov <- merge(ent, terms, by = "gene", allow.cartesian = TRUE)[, .(overlap_genes_count = .N), by = .(Id, Function_term)]
  ov <- merge(merge(ov, sz, by = "Id"), tinfo, by = "Function_term")
  ov[, `:=`(Precision = overlap_genes_count / Size_only_K12, Recall = overlap_genes_count / Term_size)]
  ov[, F_score := 2 * Precision * Recall / (Precision + Recall)]
  ov[]
}
panelA <- function(pairs, ids) {
  Priority <- c("Operon", "RC_strict", "RC_extended", "Regulon", "No_mapping")
  ord <- c("Perfect_Match", "Module_is_Subset", "Module_Contains_Term", "Partial Overlap", "No_mapping")
  as.data.frame(pairs) %>% mutate(Type = case_when(Type == "RC_only" ~ "RC_strict", Type == "RC_muti" ~ "RC_extended", TRUE ~ Type)) %>%
    mutate(Mapping_state = case_when(F_score >= Perfect_F_Cut ~ "Perfect_Match", Precision >= Perfect_F_Cut ~ "Module_is_Subset",
      Recall >= Perfect_F_Cut ~ "Module_Contains_Term", overlap_genes_count >= minOverlapSize ~ "Partial Overlap", TRUE ~ "No_mapping")) %>%
    filter(Mapping_state != "No_mapping") %>% mutate(Type = factor(Type, levels = Priority), Mapping_state = factor(Mapping_state, levels = ord)) %>%
    group_by(Id) %>% arrange(Mapping_state, desc(F_score), Type) %>% slice(1) %>% ungroup() %>%
    select(Id, Type, Function_term, Mapping_state, F_score, Precision, Recall) %>% right_join(data.frame(Id = ids), by = "Id") %>%
    mutate(Mapping_state = replace_na(as.character(Mapping_state), "No_mapping"), Type = if_else(Mapping_state == "No_mapping", "No_mapping", as.character(Type)))
}
panelSide <- function(pairs, tp, lab) {
  all <- A %>% filter(Type == tp) %>% select(Function_term)
  as.data.frame(pairs) %>% filter(Type == tp) %>%
    mutate(Mapping_state = case_when(F_score >= Perfect_F_Cut ~ "Perfect_Match", Recall >= Perfect_F_Cut ~ paste0(lab, "_is_Subset"),
      Precision >= Perfect_F_Cut ~ paste0(lab, "_Contains_Module"), overlap_genes_count >= minOverlapSize ~ "Partial Overlap", TRUE ~ "No_mapping")) %>%
    filter(Mapping_state != "No_mapping") %>%
    mutate(Mapping_state = factor(Mapping_state, levels = c("Perfect_Match", paste0(lab, "_is_Subset"), paste0(lab, "_Contains_Module"), "Partial Overlap"))) %>%
    group_by(Function_term) %>% arrange(Mapping_state, desc(F_score)) %>% slice(1) %>% ungroup() %>%
    select(Function_term, Id, Mapping_state, F_score) %>% right_join(all, by = "Function_term") %>%
    mutate(Mapping_state = replace_na(as.character(Mapping_state), "No_mapping"))
}
sets <- list(
  Module_617 = list(ids = mods$Id, genes = lapply(mods$Clustid, sp)),
  Unit_666   = list(ids = u$unit, genes = lapply(u$genes, sp, sep = ";")),
  Group2_65  = list(ids = unique(g2$group), genes = lapply(split(g2$genes, g2$group)[unique(g2$group)], function(v) sp(paste(v, collapse = ";"), sep = ";"))))
allA <- list(); allB <- list(); allC <- list()
for (nm in names(sets)) {
  p <- map_entities(sets[[nm]]$ids, sets[[nm]]$genes); fwrite(p, paste0("Fig4_pairs_", nm, ".csv.gz"))
  allA[[nm]] <- cbind(Set = nm, panelA(p, sets[[nm]]$ids))
  allB[[nm]] <- cbind(Set = nm, panelSide(p, "Operon", "Operon")); allC[[nm]] <- cbind(Set = nm, panelSide(p, "Regulon", "Regulon"))
}
fwrite(rbindlist(allA, fill = TRUE), "Fig4_panelA_entity_states.csv")
fwrite(rbindlist(allB, fill = TRUE), "Fig4_panelB_operon_states.csv")
fwrite(rbindlist(allC, fill = TRUE), "Fig4_panelC_regulon_states.csv")
