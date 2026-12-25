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
| `matched_network_size.R` | The five networks at the same number of genes (matched operons, modularity, clustering coefficient) and the modularity of degree-preserving random networks |
| `data/Figure2_new_data.csv` | Data of Figure 2 (output of `Figure2.R`): size, modularity, clustering coefficient, density and matched operons of each network at every U |
| `ica_votes_base300.py` | ICA network: per-dataset iModulons → gene-pair support |
| `settings_grids/` | Choice of the WGCNA setting (60 settings: `wgcna_edges.py`, `wgcna_settings_grid.R`) and of the ICA setting (72 settings: `ica_settings_grid.R`) |
| `ica_production/` | ICA runs on a PBS cluster (`prod.sh`, `job_ica3.sh`, `votes.sh`) |

In Figures 2D and S3, modules and operons are matched one to one: pairs with an F-score ≥ 0.5 and at least two shared genes are accepted in order of decreasing F-score, and each module and each operon is used at most once.

### `Figure4/` — mapping to RegulonDB

| Script | Output |
|---|---|
| `Figure4_mapping.R` | Precision, recall and F of modules (617), units (666) and groups (65) against operons, RC_strict, RC_extended and regulons; every match needs ≥ 2 shared genes |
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
| `clade_resampling.py` | Stability of the clades, subregions and regions under resampling (tables of Figure S12), number of clusters (PAC), and clades with undetected units treated as missing |
| `clades_K12_datasets_only.py` | Clades recomputed from the K-12 datasets only and from random subsets of the same size; input: Additional file 2 (Tables S1 and S6) |
| `cluster_stability_checks.py` | How often two to six clades are reproduced under resampling, stability of the subclades and subregions as clusters, and the growth-medium test with units chosen by gene function; input: Additional file 2 (Tables S1 and S5) |
| `clades_split_half.R` | Edge strengths of Clades 1 and 2 (mixed model of Figure S9B) with the clades defined on the other half of the modules |
| `density_QSR/` | Figure S13 (`block_modularity_density_Q_figure.py`): blocks for modularity, within-unit edge density and same-subregion link density, with robustness and specificity controls |

Two scripts in the same folder draw Figure S11 and Figure S12: `FigureS11.R` (log Q_c against log unit size, with the exponent used in Figure 6) and `FigureS12.py` (stability of the clade of each dataset; drawn from `FigureS12_datasets.csv` and `FigureS12_subclades.csv`, the output of `clade_resampling.py`).

### `FigureS16_S19/` — gene pairs and hyperedges

| Script | Output |
|---|---|
| `01_submodules_vs_parent_modules.py` | RegulonDB matches of the 60 submodules, of their 11 parent modules and of random divisions of these modules (run first) |
| `02_draw_figures.py` | Figures S16–S19: maximal cliques of gene pairs, coverage of modules from gene pairs and from hyperedges, submodules against parent modules, groups from hyperedges and from gene pairs |
| `03_phantom_cliques.py` | Maximal cliques of gene pairs and closed itemsets at U ≥ 15, and the support of each clique (tables of Figure S16) |
| `04_group_coregulation.py` | Co-regulated pairs in the groups from hyperedges and from gene pairs, against permuted group labels (table of Figure S19) |
| `05_unit_links_pairs_vs_hyperedges.py` | Links between the units from gene pairs and from hyperedges at the same U, and the share of co-regulated links (numbers in the Results) |
| `coverage/` | Modules of the four methods of Figure S17 at 16 values of U and the number of genes that matching RegulonDB terms cover (a match needs F-score ≥ 0.5 and at least two shared genes); see `coverage/README.md` |

The input and output tables are stored in `data/`, so `02_draw_figures.py` can be run on its own.

### `FigureS7/`

`FigureS7.py` draws Figure S7: the regulons most enriched in each subregion of Figure 6 and its KEGG functions (Sankey diagram). Input: Additional file 2 (Table S2).

### `FigureS8/`

`FigureS8.py` draws Figure S8: within-unit density of the 152 units in the 106 datasets, in the order, clades and subregions of Figure 6. It reads the output of `FigureS9_TableS7/FigureS9B_edge_counts.R` and of `Figure6.R`; the arguments are listed in its header.

### `TableS2_S3_S5/` — functional enrichment and regions in the supplementary tables

| Script | Output |
|---|---|
| `enrichment_nodes.py` | Gene lists of the modules, submodules, groups and subregions, from the tables in `05_data/` |
| `region_enrichment.R` | Enrichment of these gene lists (all rows of Table S2; hypergeometric test, BH, q < 0.05, ≥ 5 genes) |
| `update_tables_fig6_regions.py` | Tables S2, S3 and S5 with the regions of Figure 6 |

```bash
python enrichment_nodes.py nodes.csv core_genes.txt
Rscript region_enrichment.R nodes.csv core_genes.txt ../../07_Annotation/Ec_gene2go ../../07_Annotation/Ec_go2term ../../07_Annotation/Ec_core_gene2GO_propagated.csv enrichment.csv
```

### `FigureS9_TableS7/` — edge types by clade

| Script | Output |
|---|---|
| `FigureS9B_edge_counts.R` | Per-dataset IM / IG / CG / Acc edge strength and Q_c for the 666 units (run first) |
| `S9B_common.R` | Shared setup (sourced by the scripts below) |
| `S9B_growth_partial.R` | Edge strengths after removing a shared growth axis (ribosomal-protein genes; with `PROXY=PC1` the first principal component) |
| `growth_proxy_models.R` | Mixed models of the edge types in the original networks and without either growth proxy |
| `S9B_permutation_null.R` | Label-permutation null for the clade differences |
| `S9B_degree_preserving_null.c`, `S9B_degree_preserving_null.py` | Degree-preserving null of the dataset networks, label-permutation null for every region |
| `S9B_modularity_split.py` | Split of the modularity difference between clades into within-unit, network-size and expectation parts; size of each dataset network |
| `S9B_modularity_split_no_growth_phase.py` | The same difference without the growth-phase series; input: Additional file 2 (Table S1) |
| `FigureS9A_units.py` | Figure S9A: composition of the 152 units by modularity in each clade and region of Figure 6 |
| `FigureS9_analysis.R` | Figure S9B and its statistics (mixed models, Wilcoxon tests) |
| `make_tableS7.py` | Table S7 |

### Scripts at this level

| Script | Output |
|---|---|
| `FigureS1.py` | Figure S1 |
| `Table1 and Table3 and annotation Module Group Region.R` | First version of Tables S2 and S3 (enrichment and summary of the modules) and the gene annotation table; submodules, the 65 groups, GO terms and the regions of Figure 6 are added by `TableS2_S3_S5/` and `../02_units_groups_Figure5/add_GO_to_tables.py` |
| `Table 2 Processing of the latest GSE sort file.R` | Table S1: samples, sequencing platform and clade of the 106 datasets |
| `The production process of Table 5.R` | Table S5: gene annotation (units and regions are added by `TableS2_S3_S5/`) |
