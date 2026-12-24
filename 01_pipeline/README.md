# Pan-Network Analytical Pipeline: Chronological Tutorial

This directory contains the core analytical engine of the *E. coli* hypergraph pan-network project. The scripts provided here form a complete, end-to-end pipeline—from raw data acquisition to hypergraph construction and biological benchmarking.

## ⚠️ Global Precautions & Setup
1. **Hardcoded Paths**: The scripts currently contain environment-specific absolute paths (e.g., `/Users/jiangzhenbo/...` or `/lustre/home/...`). **You must modify `setwd()` and index paths** in the scripts to match your local or server directory structure before execution.
2. **Conda Environments**: The Shell scripts assume the presence of a Conda environment named `salmon`. Ensure you have Conda installed and the environment properly configured (`source ~/anaconda3/bin/activate salmon`).
3. **Hardware Requirements**: The pipeline utilizes heavy parallel computing (`mclapply`, `furrr`). A machine with **>= 32GB RAM** and a multi-core CPU is strongly recommended.

---

## Phase 1: Data Acquisition & Preprocessing

### Step 1: Pan-genome Reference & Indexing
Extracts the *E. coli* pan-genome sequences from the MBGD database, formats them into a standard FASTA file, and builds the mapping index using Salmon.
> 💡 **Precaution:** Ensure MySQL is accessible for querying the MBGD database.

```bash
bash Ecoli_pangenome_new.sh
```

The index in [`Ecoli_index/`](./Ecoli_index) was built with Salmon (k = 31, no decoy sequences; 74 duplicate sequences removed). Reads were quantified with `salmon quant -i Ecoli_index/ -l A -p 8`.

### Step 2: GEO Metadata Retrieval
Batch-downloads and parses experimental metadata (strain, genotype, growth conditions) for all 106 GSE datasets using the GEOquery package, building a robust metadata registry.

```bash
Rscript "Backup and download the description information of the GEO data.R"
```

### Step 3: Automated Transcript Quantification (Single-end & Paired-end)
Executes the core quantification process (prefetching SRA, converting to FASTQ, and Salmon quantification).
> 💡 Crucial Operational Guide:
> 1. For each target GSE directory (e.g., GSE12345/), you must ensure a corresponding SRR_Acc_List.txt file (containing all target SRR accession IDs) is pre-placed inside.
> 2. You must distribute the respective core script (single_Ecoli.sh or paired_Ecoli.sh) into each GSE subfolder before running the batch wrappers.
> 3. The wrapper scripts feature a fail-safe size-check mechanism (re-running if TPM.txt is missing or < 1MB). To conserve disk space, intermediate .sra and .fastq files are automatically deleted after successful quantification.

```bash
# 1. Ensure core scripts (single_Ecoli.sh / paired_Ecoli.sh) and SRR_Acc_List.txt are placed inside each GSE subfolder, then run:
# Run for single-end datasets
bash New_Run_single_TPM_size.sh

# Run for paired-end datasets
bash New_Run_paired_TPM_size.sh
```

### Step 4: TPM Integration & Quality Control
The first part of the step 5 script reads the `TPM.txt` file of every dataset and writes one Excel sheet per dataset. It keeps genes with TPM >= 5 in at least one sample, samples with more than 1,000 of these genes detected (TPM > 0), and datasets with at least 15 samples. All samples that pass are used; the number of samples per dataset is not limited.

---

## Phase 2: Hypergraph Construction Engine

### Step 5: Network Inference & Hyperedge Mining
*This is the most computationally intensive step.* It calculates Pearson correlations (signed; correlations with BH-adjusted p >= 0.05 are set to 0), partitions each dataset with Affinity Propagation (AP) clustering (`apcluster`, q = 0.5), and employs frequent itemset mining (Eclat/Apriori) to discover multi-gene hyperedges. It utilizes `data.table` and multi-core `mclapply` for extreme memory optimization.

> 💡 Precaution: The script utilizes data.table for in-memory operations and mclapply for parallel string concatenation. Monitor your memory usage closely during the closed itemsets and maximal itemsets mining phases.

```bash
Rscript "From integrating the TPM files to Apriori (histogram-based statistical network features).R"
```

### Step 6: Core Network and Modules
Counts the datasets in which each gene pair shares an AP cluster (U), keeps the pairs with U >= 15 (9,764 pairs, 2,604 genes) and runs Louvain clustering (igraph, edge weight U^2, resolution 1). Level 1 of the hierarchy gives the modules.

> 💡 Precaution: The Louvain partition of the paper was computed once without a fixed random seed. It is stored in [`../05_data/core_network_louvain_modules.csv`](../05_data/core_network_louvain_modules.csv) and used by all later steps. A new run gives a similar, not an identical, partition (608–632 modules in 60 runs, median adjusted Rand index 0.92); the script prints the agreement.

```bash
Rscript "Core network and Louvain modules.R"
```

---

## Phase 3: Benchmarking & Biological Optimization

### Step 7: Internal Topological Benchmarking
Calculates network topological properties (Modularity, Clustering Coefficient, Density) across varying Universality ($U$) cutoffs. The modularity of the hypergraph-based network reaches a plateau at $U=15$, the cutoff of the core network. Figure 2 and Figures S2–S3 are drawn by the scripts in [`../03_figures/Figure2_FigureS2_S3`](../03_figures/Figure2_FigureS2_S3).

> 💡 Precaution: This script dynamically detects available CPU cores and allocates availableCores() - 3 to the furrr backend. If running on a constrained environment or a personal laptop, manually adjust num_cores inside the script to avoid system freezing.

```bash
Rscript "Internal index compares differences in network types (such as modularity, etc.).R"
```

### Step 8: Regulatory Ground Truth Preparation
Parses standard transcriptional regulation definitions from RegulonDB (v12.0). It constructs hierarchical reference dictionaries for Operons, `RC_only` (RC_strict in the paper), `RC_muti` (RC_extended in the paper), and Regulons to serve as biological ground truth for downstream validation.

```bash
Rscript "Create the Regulon and Regulon_combination files.R"
```

### Step 9: External Biological Benchmarking
Benchmarks the derived core modules against the RegulonDB Operon reference. It computes Precision, Recall, and Mapped Counts across $U$ cutoffs and counts every module–operon pair with F-score >= 0.5. Figure 2D and Figure S3 use a stricter rule: modules and operons are matched one to one and share at least two genes. They are computed by the scripts in [`../03_figures/Figure2_FigureS2_S3`](../03_figures/Figure2_FigureS2_S3).

```bash
Rscript "External index module mapping of Operon's statistical graph.R"
```

### Step 10: Core Module Mapping & Threshold Optimization
Maps the modules of step 6 against the full hierarchical RegulonDB tiers. It dynamically scans F-score thresholds (0.1 to 1.0) to optimize boundaries and outputs comprehensive statistical visuals (ridge plots, stacked bar charts) and regulatory tree graphs via `ggraph`. The mapping of Figure 4 (best match of each unit, operon and regulon; every match needs at least two shared genes) is computed by the scripts in [`../03_figures/Figure4`](../03_figures/Figure4).

```bash
Rscript "Query_pan_network(Creating the Core Network Module).R"
```
