## =====================================================================================
## 36_fig5_build_cytoscape.R  -  Figure 5, step F6. Run in R while Cytoscape is open.
##   It is NOT part of the automatic pipeline .
## Builds the new Figure 5 network inside the authors' existing Cytoscape session, reusing its ModuLand style.
## Alternative without R: Cytoscape > File > Import > Network from File > <FIG56_OUT>/Figure5_new.xgmml
## Requirements: Cytoscape 3.9+ running; R package RCy3 (BiocManager::install("RCy3")).
## Inputs : the Cytoscape session Module_network_shared_hyperedges.cys (opened, not modified);
##          <FIG56_OUT>/Fig5_new_nodes.txt, <FIG56_OUT>/Fig5_new_edges.txt (from 31_-33_)
## Output : <FIG56_OUT>/Figure5_new.cys
## The three input paths below must point to your files,
## an existence check is added, and a comment names the COG colour columns.
## =====================================================================================
## Figure 5 (new; edges = u = 9 maximal hyperedges with >= 3 genes, same u as the grouping (8, 9, 4)): build the module/submodule network inside the existing Cytoscape session
## Requirements: Cytoscape (3.9+) open; R package RCy3 (BiocManager::install("RCy3"))
## Paths below are the real ones; FIG56_OUT may be set to another output folder.
library(RCy3)
cys_in   <- "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/Module_network_shared_hyperedges.cys"  # original session (kept unchanged)
data_dir <- Sys.getenv("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")                        # folder with the two tables
cys_out  <- file.path(data_dir, "Figure5_new.cys")                                                                    # new session to write
stopifnot(file.exists(cys_in), file.exists(file.path(data_dir, "Fig5_new_nodes.txt")), file.exists(file.path(data_dir, "Fig5_new_edges.txt")))

cytoscapePing()
openSession(cys_in)

nodes <- read.delim(file.path(data_dir, "Fig5_new_nodes.txt"), check.names = FALSE,
                    stringsAsFactors = FALSE, colClasses = c(Node_Id = "character"))
edges <- read.delim(file.path(data_dir, "Fig5_new_edges.txt"), check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(nodes) == 302, nrow(edges) == 740)
nodes$id <- nodes$Node
edges$source <- edges$Node1; edges$target <- edges$Node2
edges$interaction <- edges$Edge_type          # ModuLand colours edges by 'interaction'

net <- createNetworkFromDataFrames(nodes, edges, title = "Figure5_new", collection = "Figure5_new")

## Style: copy ModuLand so the old network keeps its own style
copyVisualStyle("ModuLand", "ModuLand_v2")
setVisualStyle("ModuLand_v2", network = net)
## Node colour as in the original Figure 5A: 11 large modules coloured (submodules inherit the parent colour),
## lightgrey for Module_1/11/307, all other modules white  (column Module_color_hex)
## (COG panel: map Function_color instead; group COG colour: Group_Function_color)
updateStyleMapping("ModuLand_v2", mapVisualProperty("NODE_FILL_COLOR", "Module_color_hex", "p"))
updateStyleMapping("ModuLand_v2", mapVisualProperty("EDGE_WIDTH", "Edge_weight", "c", c(18, 308), c(1, 12)))
setEdgeLineStyleMapping("interaction", c("Within_group", "Between_group"), c("SOLID", "EQUAL_DASH"),
                        style.name = "ModuLand_v2")
## two edge colours only (same as ModuLand): within group brown, between group green
setEdgeColorMapping("interaction", c("Within_group", "Between_group"), c("#8C2D04", "#005824"),
                    mapping.type = "d", style.name = "ModuLand_v2")

## Node positions (set as values, not locked bypasses, so nodes can still be dragged)
suid <- getTableColumns("node", c("SUID", "name"), network = net)
xy   <- merge(suid, nodes[, c("id", "x", "y")], by.x = "name", by.y = "id")
view <- getNetworkViewSuid(net)
body <- lapply(seq_len(nrow(xy)), function(i) list(SUID = xy$SUID[i], view = list(
  list(visualProperty = "NODE_X_LOCATION", value = xy$x[i]),
  list(visualProperty = "NODE_Y_LOCATION", value = xy$y[i]))))
cyrestPUT(paste("networks", net, "views", view, "nodes", sep = "/"), body = body)

## Groups (65 multi-unit groups) as Cytoscape groups, styled like the original boxes
grp <- split(nodes$id, nodes$Group)
grp <- grp[grepl("^Group_", names(grp))]
stopifnot(length(grp) == 65)
for (g in names(grp)) createGroup(g, nodes = grp[[g]], nodes.by.col = "name", network = net)
gn <- names(grp)
setNodeShapeBypass(gn, "ROUND_RECTANGLE", network = net)
setNodePropertyBypass(gn, 50, "NODE_TRANSPARENCY", network = net)
setNodePropertyBypass(gn, -100, "NODE_Z_LOCATION", network = net)

fitContent(network = net)
saveSession(cys_out)
