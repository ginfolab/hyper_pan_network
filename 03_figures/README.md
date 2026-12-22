# Figures and tables (`03_figures`)

Scripts that draw the figures and tables of the paper. Most `.R` scripts compute the plotted data and the `_plot.py` scripts draw them. Each script states its inputs and usage in its header.

## Folders

### `Figure1/`

`Figure1_redraw.py` draws Figure 1. Every U value of panel A is counted from the toy example in the script. The network drawings of panel B come from BioRender artwork (`Figure1B_original_artwork.png`), which is not included because it is not covered by the MIT license.

### `Figure2_FigureS2_S3/` — network types across the support threshold U

| Script | Output |
|---|---|
| `Figure2.R` | Modularity, clustering coefficient and operon mapping of five networks (hyperedge-based, two correlation-threshold networks, WGCNA, ICA) across the support threshold U |
| `Figure2_plot.py` | Figure 2 |
| `FigureS2_metrics.R`, `FigureS2_plot.py` | Figure S2: density, scale-free R² and modularity vs density |
| `FigureS3.R`, `FigureS3_plot.py` | Figure S3: precision and recall of the module–operon mapping |
| `ica_votes_base300.py` | ICA network: per-dataset iModulons → gene-pair support |
| `ica_production/` | ICA runs on a PBS cluster (`prod.sh`, `job_ica3.sh`, `votes.sh`) |

### `Figure4/` — mapping to RegulonDB

| Script | Output |
|---|---|
| `Figure4_mapping.R` | Precision, recall and F of modules (617), units (666) and groups (65) against operons, RC_strict, RC_extended and regulons; a Partial Overlap needs ≥ 2 shared genes |
| `Figure4_plot.R` | Figure 4: double-ring pie charts of the mapping |

### `FigureS4/`

`FigureS4_plot.py` draws Figure S4: size distributions of RegulonDB operons, RC_strict, RC_extended and regulons, and of the units and groups.

### `FigureS5_S6/`

`FigureS5.R` (functional connectivity network of the submodules) and `FigureS6.R` (universality and hyperedge structure of the submodules).

### `Figure6_FigureS11_S13/` — modularity profiles of the units across datasets

| Script | Output |
|---|---|
| `Figure6.R` | Figure 6: Q_c heatmap of the 152 units with ≥ 5 genes across 106 datasets, dataset clades and unit regions, violin and raincloud panels |
| `branch_subregion_blocks.py` | Statistics of the dataset-branch × subregion blocks of the heatmap |
| `block_four_step_check.py` | Checks of these blocks against expression level, growth medium and other dataset features |
| `clade_subregion_tests.py` | Regulator enrichment of the ten subregions (Table S8) and enrichment of design features in clades and branches |
| `density_QSR/` | Blocks for modularity, within-unit edge density, between-unit edge ratio and same-subregion link density, with robustness and specificity controls |

### `FigureS7/`

`FigureS7.py` draws Figure S7: the regulons most enriched in each subregion of Figure 6 and its KEGG functions (Sankey diagram). Input: Additional file 2 (Table S2).

### `FigureS8/`

`FigureS8.py` draws Figure S8: within-unit density of the 152 units in the 106 datasets, in the order, clades and subregions of Figure 6. It reads the output of `FigureS9_TableS7/FigureS9B_edge_counts.R` and of `Figure6.R`; the arguments are listed in its header.

### `TableS2_S3_S5/` — regions of Figure 6 in the supplementary tables

| Script | Output |
|---|---|
| `region_enrichment.R` | Enrichment of the ten subregions (region rows of Tables S2 and S3) |
| `update_tables_fig6_regions.py` | Tables S2, S3 and S5 with the Figure 6 regions and the new region rows |

### `FigureS9_TableS7/` — edge types by clade

| Script | Output |
|---|---|
| `FigureS9B_edge_counts.R` | Per-dataset IM / IG / CG / Acc edge strength and Q_c for the 666 units (run first) |
| `S9B_common.R` | Shared setup (sourced by the scripts below) |
| `S9B_growth_partial.R` | Edge strengths after removing a shared growth axis |
| `S9B_permutation_null.R` | Label-permutation null for the clade differences |
| `FigureS9_analysis.R` | Figure S9A/S9B and their statistics (mixed models, Wilcoxon tests) |
| `make_tableS7.py` | Table S7 |

### Scripts at this level

| Script | Output |
|---|---|
| `Figure S1.R` | Figure S1 |
| `The U distribution of the module.R` | Distribution of U within modules |
| `Table1 and Table3 and annotation Module Group Region.R` | Tables 1 and 3; module, group and region annotation |
| `Table 2 Processing of the latest GSE sort file.R` | Table 2 |
| `The production process of Table 5.R` | Table 5 |
