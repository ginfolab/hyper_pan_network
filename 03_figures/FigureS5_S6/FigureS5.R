# Figure S5: functional connectivity network of the submodules
# Nodes: the submodules of the 11 modules with > 20 genes that have >= 1 significant term,
#        linked to their 10 most significant terms (original term table + GO). No manually added modules.
# Run: Rscript FigureS5.R   (writes FigureS5.png next to this script)
suppressPackageStartupMessages({
  library(dplyr); library(stringr); library(qvalue); library(igraph); library(ggraph)
  library(tidygraph); library(ggplot2); library(ggrepel); library(grid); library(readxl)
})
base_path <- Sys.getenv("PAN_BASE", "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli")
units_xlsx <- Sys.getenv("UNITS_XLSX", file.path(base_path, "Modules_Submodules_Groups.xlsx"))
out_png <- Sys.getenv("OUT_PNG", "FigureS5.png")
pt <- ggplot2::.pt

# ---- 1. term table used for the original Figure S5 -----------------------------------------
# The original S5 annotation (Gephi/ALL_module_(Count >= 5 & qvalue < 0.05)_annotation.RDS)
# was made with a term table that is no longer in Annotation/Ec_gene2go; it is kept in the Gephi
# workspace (Gephi/.RData, objects term2gene and term2name).
ws <- new.env(); load(file.path(base_path, "Gephi/.RData"), envir = ws)
t2g <- ws$term2gene[, 1:2]; colnames(t2g) <- c("term", "gene")
t2n <- ws$term2name[, 1:2]; colnames(t2n) <- c("term", "name"); rm(ws)

# ---- 2. enrichment, re-implemented exactly as clusterProfiler::enricher with its defaults ---
# (minGSSize 10, maxGSSize 500, BH, qvalue bootstrap); kept p < 0.05, q < 0.05, Count >= 5.
# This reproduces all 480 Step-1 rows of the original S5 annotation file (q to 3e-14).
t2g_u <- unique(t2g); all_sets <- split(t2g_u$gene, t2g_u$term)
UNIV <- unique(t2g_u$gene); N <- length(UNIV)
gs <- lengths(lapply(all_sets, unique)); term_sets <- all_sets[gs >= 10 & gs <= 500]
name_map <- t2n[!duplicated(t2n$term), ]; name_map <- setNames(name_map$name, name_map$term)
enrich <- function(genes) {
  genes <- unique(as.character(genes)); genes <- genes[genes %in% UNIV]; if (!length(genes)) return(NULL)
  hit <- lapply(term_sets, function(s) intersect(genes, s)); k <- lengths(hit); keep <- k > 0
  if (!any(keep)) return(NULL)
  n <- length(genes); M <- unname(lengths(term_sets)[keep]); kk <- unname(k[keep])
  p <- phyper(kk - 1, M, N - M, n, lower.tail = FALSE)
  qv <- tryCatch(qvalue(p = p, lambda = 0.05, pi0.method = "bootstrap")$qvalues, error = function(e) rep(NA_real_, length(p)))
  ids <- names(term_sets)[keep]; nm <- unname(name_map[ids])
  r <- data.frame(Description = ifelse(is.na(nm), ids, nm), pvalue = p, p.adjust = p.adjust(p, "BH"),
                  qvalue = unname(qv), Count = kk, stringsAsFactors = FALSE)
  r[order(r$pvalue), ]
}
# GO: a separate test with its own background (the 2,175 core genes with a GO annotation; annotations
# propagated to all parent terms with the GO.db 3.22 hierarchy, as enrichGO does), the
# same enricher defaults and filters; its terms then join the pool from which each submodule's
# 10 most significant terms are taken. GO table: RegulonDB Gene2GO mapped to the core genes;
# names from GO.db 3.22 (go-basic.obo of 2025-07-22).
go_t2g <- read.csv(Sys.getenv("GO_T2G", file.path(base_path, "Annotation/Ec_core_gene2GO_propagated.csv")), stringsAsFactors = FALSE)
go_nm <- read.delim(Sys.getenv("GO_NAMES", file.path(base_path, "Annotation/GO_term_names_used.tsv")),
                    header = FALSE, col.names = c("GO", "Ont", "Name"), quote = "")
go_sets_all <- split(go_t2g$Ec_clustid, go_t2g$GO); GO_UNIV <- unique(go_t2g$Ec_clustid)
go_gs <- lengths(lapply(go_sets_all, unique)); go_sets <- go_sets_all[go_gs >= 10 & go_gs <= 500]
go_name <- setNames(paste0(go_nm$GO, ":", go_nm$Name), go_nm$GO)
enrich_go <- function(genes) {
  genes <- unique(as.character(genes)); genes <- genes[genes %in% GO_UNIV]; if (!length(genes)) return(NULL)
  k <- vapply(go_sets, function(s) sum(genes %in% s), 0L); keep <- k > 0; if (!any(keep)) return(NULL)
  n <- length(genes); M <- unname(lengths(go_sets)[keep]); kk <- unname(k[keep]); Ng <- length(GO_UNIV)
  p <- phyper(kk - 1, M, Ng - M, n, lower.tail = FALSE)
  qv <- tryCatch(qvalue(p = p, lambda = 0.05, pi0.method = "bootstrap")$qvalues, error = function(e) rep(NA_real_, length(p)))
  ids <- names(go_sets)[keep]; nm <- unname(go_name[ids])
  r <- data.frame(Description = ifelse(is.na(nm), ids, nm), pvalue = p, p.adjust = p.adjust(p, "BH"),
                  qvalue = unname(qv), Count = kk, stringsAsFactors = FALSE)
  r[order(r$pvalue), ]
}
units <- read_excel(units_xlsx, sheet = "Units_666")
su <- units %>% filter(is_submodule) %>% select(unit, Module, genes) %>%
  tidyr::separate_rows(genes, sep = ";") %>% rename(Gene = genes)
res <- list()
for (x in unique(su$unit)) {
  r <- bind_rows(enrich(su$Gene[su$unit == x]), enrich_go(su$Gene[su$unit == x]))
  if (!nrow(r)) next
  r <- r %>% filter(pvalue < 0.05, qvalue < 0.05, Count >= 5) %>% filter(!grepl("Unknown|Others|unknown|Other", Description))
  if (nrow(r)) { r$Module <- x; r$Parent <- su$Module[su$unit == x][1]; res[[x]] <- r }
}
# same filters and top-10 rule as the original Figure S5 script
fig <- bind_rows(res) %>% filter(!grepl("RC_only|RC_muti", Description)) %>%
  filter(!grepl("Unknown|Others|unknown|Other|General|Hypothetical", Description)) %>%
  group_by(Module) %>% arrange(qvalue, .by_group = TRUE) %>% slice_head(n = 10) %>% ungroup()

# ---- 3. network ---------------------------------------------------------------------------
cols <- readRDS(file.path(base_path, "Gephi/Module_color_mapping.RDS")) %>% filter(grepl("^S1_M", Module)) %>%
  select(Parent = Module, color_mapping)
sizes <- su %>% count(unit, name = "size")
go_fig <- unique(str_trunc(str_remove(fig$Description[grepl("^GO:", fig$Description)], "^.*[:~] *"), 20))
f <- fig %>% mutate(Description = str_remove(Description, "^.*[:~] *"), Description = str_trunc(Description, 20),
                    Significance = -log10(qvalue))
sub_meta <- f %>% group_by(Module) %>% arrange(qvalue) %>% slice(1) %>% ungroup() %>%
  transmute(Module, Parent, Label_Sub = paste0("(", Description, ")")) %>%
  left_join(sizes, by = c("Module" = "unit")) %>% left_join(cols, by = "Parent")
nodes_mod <- sub_meta %>% transmute(name = Module, size, type = "Module", Label_Sub, col = color_mapping)
nodes_term <- f %>% group_by(Description) %>% summarise(size = sum(Count)) %>%
  transmute(name = Description, size, type = "Term", Label_Sub = NA, col = "grey80")
edges <- f %>% transmute(from = Module, to = Description, visual_width = Significance, weight = pmin(Significance, 7), Source = Module)
g <- as_tbl_graph(graph_from_data_frame(edges, vertices = bind_rows(nodes_mod, nodes_term), directed = FALSE))
colmap <- setNames(nodes_mod$col, nodes_mod$name)

# layout: FR on the real edges plus a hidden hub per parent module (weight 10), so submodules
# of the same parent sit together; the hubs are used for the layout only and are not drawn
par_n <- sub_meta %>% count(Parent) %>% filter(n >= 2)
hub_e <- sub_meta %>% filter(Parent %in% par_n$Parent) %>% transmute(from = Module, to = paste0("hub_", Parent), weight = 10)
gl <- graph_from_data_frame(bind_rows(edges %>% select(from, to, weight), hub_e), directed = FALSE)
set.seed(2026); xy <- layout_with_fr(gl, niter = 5000, weights = E(gl)$weight)
rownames(xy) <- V(gl)$name; vn <- V(g)$name
lay <- create_layout(g, layout = "manual", x = xy[vn, 1], y = xy[vn, 2])

# ---- 4. labels: submodule name 5-9 pt by size, function label 2 pt smaller, terms 5 pt (= smallest name) ---
rng <- range(lay$size); psz <- function(s) 1 + 7 * sqrt((s - rng[1]) / (rng[2] - rng[1]))
im <- lay$type == "Module"; ms <- lay$size[im]; mr <- range(ms)
name_pt <- 5 + 4 * sqrt((ms - mr[1]) / (mr[2] - mr[1]))
TERM_PT <- min(name_pt)                                       # term labels = smallest submodule name (5 pt)
W <- 7.2; H <- 7.2 * 12 / 14                                  # same 14:12 aspect as the original
lab0 <- rbind(
  data.frame(x = lay$x[!im], y = lay$y[!im], label = lay$name[!im], sz = TERM_PT / pt, ff = "plain", ps = psz(lay$size[!im]),
             kind = "term", nm = lay$name[!im], sub = NA, npt = TERM_PT),
  data.frame(x = lay$x[im], y = lay$y[im], label = paste0(lay$name[im], "\n", lay$Label_Sub[im]), sz = name_pt / pt,
             ff = "bold", ps = psz(ms), kind = "mod", nm = lay$name[im], sub = lay$Label_Sub[im], npt = name_pt))
base <- ggraph(lay) +
  geom_edge_link(aes(width = visual_width, color = Source), alpha = 0.5) +
  scale_edge_width(range = c(0.25, 1.4), guide = "none") + scale_edge_color_manual(values = colmap, guide = "none") +
  geom_node_point(aes(size = size, filter = type == "Term"), color = "grey80", alpha = 0.8) +
  geom_node_point(aes(size = size, filter = type == "Module", color = name)) +
  scale_color_manual(values = colmap, guide = "none") + scale_size(range = c(1, 8), guide = "none") +
  scale_x_continuous(expand = expansion(mult = 0.06)) + scale_y_continuous(expand = expansion(mult = 0.04)) +
  theme_void() + theme(plot.margin = margin(4, 4, 4, 4))
# one repel pass places every label (each submodule's two lines as one block) ...
p0 <- base + geom_text_repel(data = lab0, aes(x, y, label = label, size = I(sz), fontface = ff, point.size = ps),
        lineheight = 0.9, max.overlaps = Inf, box.padding = as.numeric(Sys.getenv("REPEL_BOX", "0.3")), point.padding = 0.05, force = as.numeric(Sys.getenv("REPEL_FORCE", "8")), force_pull = 0.4,
        min.segment.length = 0.25, seed = as.integer(Sys.getenv("REPEL_SEED", "3")), max.iter = 100000, max.time = 600)   # iteration-bound, so reruns are identical
getpos <- function(pat, fun) {
  hits <- grid.grep(pat, grep = TRUE, global = TRUE, viewports = TRUE)
  do.call(rbind, lapply(hits, function(h) { downViewport(attr(h, "vpPath")); gg <- grid.get(h)
    r <- fun(gg, as.character(h)); upViewport(0); r }))
}
png(file.path(tempdir(), "probe.png"), width = W, height = H, units = "in", res = 400); print(p0); grid.force()
pos <- getpos("^textrepelgrob[0-9]+$", function(gg, n) data.frame(i = as.integer(sub(".*textrepelgrob", "", n)),
         xn = convertX(gg$x, "npc", TRUE), yn = convertY(gg$y, "npc", TRUE)))
dev.off()
# ... then the two lines are drawn at their own sizes around the placed block
pp <- ggplot_build(p0)$layout$panel_params[[1]]; xr <- pp$x.range; yr <- pp$y.range
tox <- function(v) xr[1] + v * diff(xr); toy <- function(v) yr[1] + v * diff(yr)
panel_h_mm <- (H * 72 - 8) / 72 * 25.4; panel_w_mm <- (W * 72 - 8) / 72 * 25.4; pt_mm <- 25.4 / 72
mm2y <- function(mm) mm / panel_h_mm * diff(yr); lh <- function(p) p * pt_mm
P <- cbind(lab0[pos$i, ], lx = tox(pos$xn), ly = toy(pos$yn))
P$w_mm <- ifelse(P$kind == "mod", pmax(nchar(P$nm) * P$npt, nchar(P$sub) * (P$npt - 2)) * 0.62 * pt_mm, nchar(P$label) * TERM_PT * 0.55 * pt_mm)
P$h_mm <- ifelse(P$kind == "mod", (2 * P$npt - 2) * pt_mm, TERM_PT * 1.1 * pt_mm)
dx <- (P$x - P$lx) / diff(xr) * panel_w_mm; dy <- (P$y - P$ly) / diff(yr) * panel_h_mm; L <- sqrt(dx^2 + dy^2)
t_box <- pmin(ifelse(dx == 0, Inf, (P$w_mm / 2 + 0.4) / abs(dx)), ifelse(dy == 0, Inf, (P$h_mm / 2 + 0.4) / abs(dy)))
t_node <- 1 - (P$ps / 2 + 0.3) / L; keep <- t_node - t_box > 1.0 / L & t_box < 1     # leader from label edge to node edge
segd <- data.frame(x = P$lx + t_box * (P$x - P$lx), y = P$ly + t_box * (P$y - P$ly),
                   xend = P$lx + t_node * (P$x - P$lx), yend = P$ly + t_node * (P$y - P$ly))[keep, ]
Pm <- P[P$kind == "mod", ]; Pt <- P[P$kind == "term", ]
Pm$name_y <- Pm$ly + mm2y(lh(Pm$npt - 2)) / 2; Pm$sub_y <- Pm$ly - mm2y(lh(Pm$npt)) / 2
fixed_txt <- function(...) geom_text_repel(..., inherit.aes = FALSE, force = 0, force_pull = 0, max.iter = 0,
  min.segment.length = Inf, box.padding = 0, point.padding = 0, max.overlaps = Inf, bg.color = "white", bg.r = 0.1, seed = 1)
p <- base +
  geom_segment(data = segd, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE, linewidth = 0.2, colour = "grey60") +
  fixed_txt(data = Pt, aes(lx, ly, label = label, fontface = ifelse(label %in% go_fig, "italic", "plain")),
            size = TERM_PT / pt, colour = "grey30") +                     # GO terms in italics
  fixed_txt(data = Pm, aes(lx, name_y, label = nm, size = I(npt / pt)), fontface = "bold", colour = "black") +
  fixed_txt(data = Pm, aes(lx, sub_y, label = sub, size = I((npt - 2) / pt)), fontface = "bold", colour = "black")
ggsave(out_png, p, width = W, height = H, dpi = 400, bg = "white")
cat("submodules drawn:", nrow(nodes_mod), "of", length(unique(su$unit)), "| terms:", nrow(nodes_term),
    "(GO:", sum(nodes_term$name %in% go_fig), ") | links:", nrow(edges), "(GO:", sum(edges$to %in% go_fig), ")\n")
