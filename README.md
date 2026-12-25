# A Hypergraph-Based Pan-Network Framework for Exploring the Organizational Principles of the *Escherichia coli* Transcriptome

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Language: R](https://img.shields.io/badge/Language-R-blue.svg)](https://www.r-project.org/)
[![Language: Python](https://img.shields.io/badge/Language-Python-blue.svg)](https://www.python.org/)
[![Language: Bash](https://img.shields.io/badge/Language-Bash-green.svg)](https://www.gnu.org/software/bash/)

Code and data for a hypergraph-based pan-network of 106 *E. coli* RNA-seq datasets. In each dataset, genes are grouped by affinity propagation (AP) clustering of their correlation profiles. Frequent itemset mining across the 106 clusterings then gives multi-gene hyperedges, and gene pairs that share an AP cluster in at least 15 datasets (U ≥ 15) form the core network. The core network is split into modules, submodules (666 units in total) and 65 groups, compared with RegulonDB operons and regulons, and profiled for modularity in every dataset.

---

## Repository structure

| Folder | Contents | Figures and tables |
|---|---|---|
| [`01_pipeline/`](./01_pipeline) | Pan-genome index, SRA download and Salmon quantification, TPM integration, correlation, AP clustering, itemset mining, core network, RegulonDB benchmarks | Core network and its 617 modules |
| [`02_units_groups_Figure5/`](./02_units_groups_Figure5) | Submodules, the 666-unit table and the 65 groups; Figure 5 network (edges, layout, COG colours, Cytoscape file); GO enrichment of the tables | Figure 5, Tables S2, S3 |
| [`03_figures/`](./03_figures) | Scripts that draw the figures and tables | Figures 1, 2, 4, 6, S1–S9, S11–S13 and S16–S19; Tables S1–S3, S5, S7, S8 |
| [`04_analyses/`](./04_analyses) | Benchmarks and robustness analyses | Operon and protein-complex benchmarks (Figures S14, S15), U-threshold sensitivity, dataset covariates (Table S1), modularity of each unit in each dataset (Table S6), repeated sequencing runs, laboratory sensitivity and runtime (Table S9) |
| [`05_data/`](./05_data) | AP clustering of all datasets, the 617 Louvain modules, the 666 units with their groups and regions, RegulonDB annotation, gene list | Inputs |
| [`06_Cyto/`](./06_Cyto) | Module node and edge tables for Cytoscape; Cytoscape session of Figure 5 | Network views |
| [`07_Annotation/`](./07_Annotation) | Functional annotation (COG, KEGG, TIGR, MBGD, operon, regulon, GO), gene names and mobile elements | Inputs |

Each folder has its own `README.md` with the run order.

## Method summary

1. **Quantification.** Reads of 106 GEO series were quantified with Salmon (k = 31, no decoys) against an *E. coli* pan-genome index built from MBGD (`01_pipeline/Ecoli_index`).
2. **Per-dataset clustering.** For each dataset, Pearson correlations between genes are computed; correlations with BH-adjusted p ≥ 0.05 are set to 0, and the signed matrix is clustered by AP (`apcluster`, q = 0.5).
3. **Hyperedges and core network.** AP clusters are the transactions for Eclat/Apriori itemset mining (`arules`). The support U of a gene pair is the number of datasets in which the two genes share an AP cluster; pairs with U ≥ 15 form the core network (9,764 pairs, 2,604 genes).
4. **Modules, units and groups.** Louvain modules of the core network (617; edge weight U², `01_pipeline/Core network and Louvain modules.R`), with the 11 modules of more than 20 genes split into submodules by hypergraph modularity, give 666 units (606 modules + 60 submodules). A second hypergraph layer groups units into 65 multi-unit groups.
5. **Modularity profile.** For each dataset, the modularity contribution Q_c of each unit with ≥ 5 genes is computed on the top 5% of |r| edges; clustering of these profiles gives the Figure 6 dataset clades and unit regions.

## Where each figure and table is made

| Figure or table | Script |
|---|---|
| Figure 1 | `03_figures/Figure1/` |
| Figure 2, S2, S3 | `03_figures/Figure2_FigureS2_S3/` |
| Figure 3 | Drawn in Cytoscape (CoSE layout) from the edge table of `01_pipeline/Core network and Louvain modules.R` and `05_data/core_network_louvain_modules.csv` |
| Figure 4 | `03_figures/Figure4/` |
| Figure 5 | `02_units_groups_Figure5/Figure5_from_cys.py` |
| Figure 6, S11, S12 | `03_figures/Figure6_FigureS11_S13/` |
| Figure S1 | `03_figures/FigureS1.py` |
| Figure S4 | `03_figures/FigureS4/` |
| Figure S5, S6 | `03_figures/FigureS5_S6/` |
| Figure S7 | `03_figures/FigureS7/` |
| Figure S8 | `03_figures/FigureS8/` |
| Figure S9 | `03_figures/FigureS9_TableS7/` |
| Figure S10 | Schematic drawing (no script) |
| Figure S13 | `03_figures/Figure6_FigureS11_S13/density_QSR/block_modularity_density_Q_figure.py` |
| Figure S14 | `04_analyses/operon_complex_benchmarks/operon_aware_benchmark_plot.py` |
| Figure S15 | `04_analyses/operon_complex_benchmarks/complex_benchmark_plot.py` |
| Figure S16–S19 | `03_figures/FigureS16_S19/` |
| Table S1 | `03_figures/Table 2 Processing of the latest GSE sort file.R`, `04_analyses/dataset_covariates/` |
| Tables S2, S3 | `03_figures/TableS2_S3_S5/`, `02_units_groups_Figure5/add_GO_to_tables.py` |
| Table S5 | `03_figures/The production process of Table 5.R`, `03_figures/TableS2_S3_S5/` |
| Table S6 | `04_analyses/dataset_covariates/TableS6.py` |
| Table S7 | `03_figures/FigureS9_TableS7/make_tableS7.py` |
| Table S8 | `03_figures/Figure6_FigureS11_S13/clade_subregion_tests.py` |
| Table S9 | `04_analyses/laboratory_sensitivity_and_runtime/` |

Table S4 (colours of the MBGD functional categories) is a list, not a result of a script.

## Prerequisites

**R** (used: 4.2.1, and 4.5.3 for the networks of Figure 2)

```r
install.packages(c("data.table", "dplyr", "tidyr", "stringr", "purrr", "readr", "readxl", "tibble",
                   "tidyverse", "stringi", "Matrix",
                   "openxlsx", "writexl", "igraph", "tidygraph", "ggraph", "arules", "apcluster",
                   "ggplot2", "patchwork", "ggrepel", "ggpubr", "ggridges", "ggalluvial", "ggforce",
                   "ggdist", "ggnewscale", "scales", "RColorBrewer", "circlize", "eulerr", "cluster",
                   "fastcluster", "dynamicTreeCut", "dendextend", "lme4", "lmerTest", "Hmisc",
                   "future", "furrr", "foreach", "doParallel", "ragg", "magick", "combinat"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("ComplexHeatmap", "clusterProfiler", "GEOquery", "qvalue", "WGCNA", "RCy3"))
```

**Python (≥ 3.9)**: `numpy`, `pandas`, `scipy`, `matplotlib`, `statsmodels`, `scikit-learn`, `openpyxl`, `joblib`, `networkx`, `igraph` (≥ 1.0), `python-calamine`, `pyreadr`, `shapely`, `Pillow` and `pyfim` (`fim`).

**Command-line tools**: Salmon, SRA Toolkit (`prefetch`, `fasterq-dump`), conda and a C compiler (`gcc`).

## Paths

Most scripts read an input folder given on the command line or in an environment variable (`B`, `BASE`, `IN`, …). Where a default is set, it is an absolute path on the authors' machines (`/Users/jiangzhenbo/...` or `/lustre/home/users/exr/...`); change it to your own folder before running. The folder `Gephi/` in these paths holds the Louvain results of igraph. The names of intermediate folders (for example `Figure6_scheme2_2026-12-17/`) are the output folder names that the scripts write and read.

## Data availability

- Raw reads: the 106 GEO series listed in Table S1 of the paper (SRA accessions per series).
- `05_data/AP_info_all_0.5.txt`: AP clustering of all 106 datasets; together with `core_network_louvain_modules.csv` it reproduces the core network, units and groups, and the laboratory and U-threshold analyses.
- `05_data/core_network_louvain_modules.csv` and `05_data/units_and_groups.csv`: the modules, submodules, groups and regions of the paper.
- The per-dataset correlation matrices (about 21 GB) are not included; `01_pipeline` regenerates them.

## Citation

If you use this code, please cite the paper (citation to be added on publication).

## License

MIT License.
