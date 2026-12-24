# Units, groups and the Figure 5 network (`02_units_groups_Figure5`)

Builds the 666 units (606 modules + 60 submodules) and the 65 multi-unit groups from the core network, then the Figure 5 network.

## Run

```bash
bash run_all.sh        # steps 10–16, then 30–35
```

Set the output folder with `FIG56_OUT` and the interpreters with `RS` and `PY`; steps 10–16 and 31 read `05_data/` of this repository; the other input paths are set at the top of each script. Needs R (data.table, Matrix, igraph) and Python (pandas, numpy, networkx, matplotlib, pyfim).

## Steps

| Script | Step |
|---|---|
| `10_module_gene_map.R` | Gene → module map of the 617 Louvain modules (`05_data/core_network_louvain_modules.csv`) |
| `11_submodule_inputs.py` | Inputs for splitting the 11 modules with more than 20 genes |
| `12_submodule_merge.R` | Hypergraph-modularity merge of seed units into submodules |
| `13_unit_table.py` | Final unit table (666 units) |
| `14_group_input.py` | Hyperedges for the group layer (c = 8, u = 9) |
| `15_group_run.R` | Group layer: hypergraph modularity (weight U², γ = 4) |
| `16_group_table.py` | Multi-unit groups (≥ 2 units) named G1…G65 by size; groups of equal size take the order of the paper (`05_data/units_and_groups.csv`) |
| `lib_grouping.R` | Hypergraph-modularity optimiser used by steps 12 and 15 |
| `30_fig5_gene_annotation.R` | Gene annotation table (RDS → CSV) for step 33 |
| `31_fig5_edges.py` | Unit-pair edges from maximal hyperedges |
| `32_fig5_layout.py` | Node table and layout coordinates |
| `33_fig5_cog.py` | COG annotation and node colours |
| `34_fig5_xgmml.py` | Cytoscape XGMML file (`File > Import > Network from File`) |
| `35_fig5_preview.py` | PNG preview of the network |
| `36_fig5_build_cytoscape.R` | Optional: builds the network in a running Cytoscape session through RCy3 |
| `Figure5_from_cys.py` | **Final Figure 5 (A–C)**, drawn from the Cytoscape session `06_Cyto/Figure5_new_Fig6regions.cys` |
| `update_cys_fig6_regions.py` | Writes the Figure 6 regions and the styles of panels B and C into the Cytoscape session |
| `GO_enrichment_propagated.R` | GO enrichment of modules, submodules, groups and subregions (Table S2) |
| `add_GO_to_tables.py` | Adds the GO results to Tables S2 and S3 |

## Inputs

`05_data/AP_info_all_0.5.txt`, `05_data/core_network_louvain_modules.csv`, the gene annotation table (step 30), `07_Annotation/Ec_gene2go`, `07_Annotation/Ec_go2term`, and the Cytoscape node table in `06_Cyto/`.
