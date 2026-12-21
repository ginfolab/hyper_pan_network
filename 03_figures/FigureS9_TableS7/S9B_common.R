# Shared setup for the S9B analyses (666 units, 65 groups; Figure 6 clades and regions).
suppressMessages({library(data.table); library(dplyr); library(stringr)})
B   <- Sys.getenv("S9B_BASE", "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/")
OUT <- paste0(B, "FigureS9B_scheme2/")
FDR_THRESHOLD <- 0.05; TOP_PROP <- 0.05; MIN_NODES <- 3

A  <- as.data.table(readRDS(paste0(B, "Module_Gene_Region_Annotation.RDS")))
U  <- fread(paste0(OUT, "inputs/units_666_genes.csv"))
G  <- fread(paste0(OUT, "inputs/groups_65_units.csv"))
ug <- merge(U[, .(unit, parent)], G[, .(group, unit)], by = "unit", all.x = TRUE)
ug[, Group2 := fifelse(is.na(group), paste0("Iso_", unit), group)]
ul <- U[, .(gene = unlist(strsplit(genes, ";"))), by = unit]
modreg <- unique(A[!is.na(Region), .(Module, Region)])
reg2 <- fread(paste0(B, "Figure6_scheme2_2026-12-17/Unit_Region_Mapping_scheme2.txt"))[, .(unit = Unit, Region)]   # Figure 6 regions
usize <- ul[unit %in% reg2$unit, .N, by = unit]
eval_units <- usize[N >= 5, unit]                         # 152 units, as in Figure S9B
clade <- fread(paste0(B, "Figure6_scheme2_2026-12-17/Dataset_Clade_Mapping_scheme2.txt"))   # Figure 6 clades (36/43/27)

# gene id as integer (the Genepair column holds the numeric part of Ec_ ids)
gid <- function(x) as.integer(sub("^Ec_", "", x))
unit_ids  <- sort(unique(ul$unit)); grp_of_unit <- ug$Group2[match(unit_ids, ug$unit)]
unit_gene_list <- split(gid(ul$gene), match(ul$unit, unit_ids))

# Per-dataset, per-unit edge strengths, exactly as the S9 prerequisite script:
# IM counted once; IG and CG edges give 0.5 w to each of the two units; Acc gives w to the unit side.
# gene_unit: integer vector indexed by gene id -> unit index (NA outside units)
unit_strengths <- function(e, gene_unit) {   # e: data.table(a, b, w)
  ua <- gene_unit[e$a]; ub <- gene_unit[e$b]
  ga <- grp_of_unit[ua]; gb <- grp_of_unit[ub]
  type <- fifelse(is.na(ua) & is.na(ub), NA_character_,
          fifelse(is.na(ua) | is.na(ub), "Acc",
          fifelse(ua == ub, "IM", fifelse(ga == gb, "IG", "CG"))))
  x <- data.table(ua, ub, w = e$w, type)[!is.na(type)]
  side <- rbind(x[!is.na(ua), .(u = ua, w, type, self = !is.na(ub) & ua == ub)],
                x[!is.na(ub) & (is.na(ua) | ua != ub), .(u = ub, w, type, self = FALSE)])
  s <- side[, .(IM = sum(w[type == "IM"]), IG = 0.5 * sum(w[type == "IG"]), CG = 0.5 * sum(w[type == "CG"]),
                Acc = sum(w[type == "Acc"])), by = u]
  # nodes present and modularity Q_c (weights |r|)
  nodes <- unique(c(e$a, e$b)); total_m <- sum(e$w)
  strength <- tapply(c(e$w, e$w), c(e$a, e$b), sum)
  nu <- data.table(node = nodes, u = gene_unit[nodes], k = as.numeric(strength[as.character(nodes)]))[!is.na(u)]
  nk <- nu[, .(Valid_Nodes = .N, K = sum(k)), by = u]
  s <- merge(nk, s, by = "u", all.x = TRUE); for (v in c("IM","IG","CG","Acc")) set(s, which(is.na(s[[v]])), v, 0)
  s[, Qc := IM / total_m - (K / (2 * total_m))^2]
  s[, unit := unit_ids[u]][unit %in% eval_units]
}

# Clade 2 - Clade 1 per unit: mean per-gene strength over non-silenced datasets, units seen in both clades
clade_shift <- function(res, region = c("Region_1", "Region_2")) {
  d <- merge(res[Valid_Nodes >= MIN_NODES & Qc >= 0], clade, by = "Dataset")[Clade %in% c("Clade_1", "Clade_2")]
  d <- merge(d, reg2, by = "unit")[Region %in% region]
  d[, `:=`(IM_pg = 2 * IM / Valid_Nodes, IG_pg = 2 * IG / Valid_Nodes, CG_pg = 2 * CG / Valid_Nodes, Acc_pg = Acc / Valid_Nodes)]
  m <- d[, lapply(.SD, mean), by = .(unit, Clade), .SDcols = c("IM_pg","IG_pg","CG_pg","Acc_pg")]
  w <- dcast(m, unit ~ Clade, value.var = c("IM_pg","IG_pg","CG_pg","Acc_pg"))
  w <- w[complete.cases(w)]
  rbindlist(lapply(c("IM","IG","CG","Acc"), function(e) {
    dd <- w[[paste0(e, "_pg_Clade_2")]] - w[[paste0(e, "_pg_Clade_1")]]; nz <- dd[dd != 0]; rk <- rank(abs(nz))
    data.table(edge = e, n_units = length(dd), median_diff = median(dd),
               r_rb = if (length(nz)) (sum(rk[nz > 0]) - sum(rk[nz < 0])) / sum(rk) else 0)
  }))
}
