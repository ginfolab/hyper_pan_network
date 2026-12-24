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
| [`01_pipeline/`](./01_pipeline) | Pan-genome index, SRA download and Salmon quantification, TPM integration, correlation, AP clustering, itemset mining, core network, RegulonDB benchmarks | Core network, Tables 1–3 inputs |
| [`02_units_groups_Figure5/`](./02_units_groups_Figure5) | Submodules, the 666-unit table and the 65 groups; Figure 5 network (edges, layout, COG colours, Cytoscape file); GO enrichment of the tables | Figure 5, Tables S2, S3 |
| [`03_figures/`](./03_figures) | Scripts that draw the figures and tables | Figures 1, 2, 4, 6 and supplementary figures; Tables 1–3, 5, S2, S3, S5, S7 |
| [`04_analyses/`](./04_analyses) | Benchmarks and robustness analyses | Operon and protein-complex benchmarks, U-threshold sensitivity, dataset covariates (Table S1), modularity of each unit in each dataset (Table S6), laboratory sensitivity and runtime |
| [`05_data/`](./05_data) | AP clustering of all datasets, RegulonDB annotation, gene list | Inputs |
| [`06_Cyto/`](./06_Cyto) | Module node and edge tables for Cytoscape; Cytoscape session of Figure 5 | Network views |
| [`07_Annotation/`](./07_Annotation) | GO, KEGG module, gene name and mobile-element annotation | Inputs |

Each folder has its own `README.md` with the run order.

## Method summary

1. **Quantification.** Reads of 106 GEO series were quantified with Salmon (k = 31, no decoys) against an *E. coli* pan-genome index built from MBGD (`01_pipeline/Ecoli_index`).
2. **Per-dataset clustering.** For each dataset, Pearson correlations between genes are computed; correlations with BH-adjusted p ≥ 0.05 are set to 0, and the signed matrix is clustered by AP (`apcluster`, q = 0.5).
3. **Hyperedges and core network.** AP clusters are the transactions for Eclat/Apriori itemset mining (`arules`). The support U of a gene pair is the number of datasets in which the two genes share an AP cluster; pairs with U ≥ 15 form the core network (9,764 pairs, 2,604 genes).
4. **Modules, units and groups.** Louvain modules of the core network (617), with the 11 modules of more than 20 genes split into submodules by hypergraph modularity, give 666 units (606 modules + 60 submodules). A second hypergraph layer groups units into 65 multi-unit groups.
5. **Modularity profile.** For each dataset, the modularity contribution Q_c of each unit with ≥ 5 genes is computed on the top 5% of |r| edges; clustering of these profiles gives the Figure 6 dataset clades and unit regions.

## Prerequisites

**R (≥ 4.3)**

```r
install.packages(c("data.table", "dplyr", "tidyr", "stringr", "purrr", "readr", "readxl", "tibble",
                   "openxlsx", "writexl", "igraph", "tidygraph", "ggraph", "arules", "apcluster",
                   "ggplot2", "patchwork", "ggrepel", "ggpubr", "ggridges", "ggalluvial", "ggforce",
                   "ggdist", "ggnewscale", "scales", "RColorBrewer", "circlize", "eulerr", "cluster",
                   "fastcluster", "dynamicTreeCut", "dendextend", "lme4", "lmerTest", "Hmisc",
                   "future", "furrr", "foreach", "doParallel", "ragg", "magick", "combinat"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("ComplexHeatmap", "clusterProfiler", "GEOquery", "qvalue", "WGCNA", "RCy3"))
```

**Python (≥ 3.9)**: `numpy`, `pandas`, `scipy`, `matplotlib`, `statsmodels`, `scikit-learn`, `openpyxl`, `joblib`, `networkx`, `igraph` (≥ 1.0), `python-calamine` and `pyfim` (`fim`).

**Command-line tools**: Salmon, SRA Toolkit (`prefetch`, `fasterq-dump`), conda and a C compiler (`gcc`).

## Paths

Most scripts read an input folder given on the command line or in an environment variable (`B`, `BASE`, `IN`, …). Where a default is set, it is an absolute path on the authors' machines (`/Users/jiangzhenbo/...` or `/lustre/home/users/exr/...`); change it to your own folder before running. The names of intermediate folders (for example `Figure6_scheme2_2026-12-17/`) are the output folder names that the scripts write and read.

## Data availability

- Raw reads: the 106 GEO series listed in Table S1 of the paper (SRA accessions per series).
- `05_data/AP_info_all_0.5.txt`: AP clustering of all 106 datasets; this file alone reproduces the core network, units, groups and the laboratory and U-threshold analyses.
- The per-dataset correlation matrices (about 21 GB) are not included; `01_pipeline` regenerates them.

## Citation

If you use this code, please cite the paper (citation to be added on publication).

## License

MIT License.
