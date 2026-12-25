# Benchmarks and robustness analyses (`04_analyses`)

Each script states its inputs and usage in its header.

## `operon_complex_benchmarks/`

| Script | Analysis |
|---|---|
| `operon_aware_benchmark.R`, `operon_aware_benchmark_plot.py` | Units compared with RegulonDB operons, RC_strict, RC_extended and regulons, against random gene sets and genome-order baselines (Figure S14) |
| `complex_benchmark.R`, `complex_benchmark_plot.py` | Units compared with *E. coli* protein complexes (Complex Portal; Figure S15) |
| `strand_blocks.R` | Strand-aware genome-order baselines (blocks of adjacent genes), sourced by the two benchmarks |
| `unit_locus_span.R` | Number of genome loci spanned by each unit |
| `AP_coclustering_equivalence_check.R` | Compares U with a plain count of AP co-clustering per gene pair, for all pairs and for the clique expansion of the closed itemsets at U ≥ 15 |

In both benchmarks a term or complex is matched only by a unit or gene-order block that shares at least two genes with it (`MIN_SHARED` in the scripts); F-score thresholds are 0.8 and 0.5.

## `AP_cluster_checks/`

| Script | Analysis |
|---|---|
| `correlation_sign_within_clusters.py` | Sign of the Pearson correlation between genes that share an AP cluster, for all clusters and for the gene pairs of the core network |

## `U_threshold_sensitivity/`

| Script | Analysis |
|---|---|
| `U_module_stability.R` | Rebuilds the core network at U ≥ 12, 15 and 18 and compares its Louvain modules |
| `groups_clades/make_module_maps.R` | Gene → module maps of the networks at U ≥ 12, 15, 18 |
| `groups_clades/run_U.sh` | Runs the unit and group pipeline (copies of `02_units_groups_Figure5` steps 10–16) at a given U |
| `groups_clades/Usens_clades.R` | Rebuilds the Figure 6 dataset clades from a given unit table |
| `groups_clades/compare_U.py` | Compares units, groups and clades at U ≥ 12 / 15 / 18 with those at U ≥ 15 |
| `groups_clades/figure5_hub_links.py` | Links between the hub modules of Figure 5 and their partner groups in the networks rebuilt at U ≥ 12 and U ≥ 18 |

`run_U.sh` needs `pyfim`; set `PYFIM_DIR` if it is not on the Python path.

## `dataset_covariates/`

| Script | Analysis |
|---|---|
| `dataset_covariates.py` | Technical and design covariates (sample count, strain, mapping rate, sequencing depth, experimental design) against the Figure 6 clades and modularity |
| `TableS6.py` | Table S6: Q_c of each unit in each dataset, with clade and region |
| `clade1_subsampling.py` (with `subsampling_network.c`) | Q_c of the Clade 1 datasets after random reduction to the sample counts of Clade 3 |
| `control_and_stressed_samples.py` (with `control_and_stressed_network.c`) | Networks from control samples only, stressed samples only and equal mixtures of both, in eight series |
| `control_and_stressed_samples.csv` | Control and stressed samples of the eight series: run, GEO sample, strain and condition |
| `geo_categories_vs_clades.py` | Experimental conditions of each series (genotype, time, medium, treatment, library), assigned from the GEO sample characteristics by a fixed rule, tested against the clades |
| `download_geo_sample_records.sh` | Downloads the GEO sample records used by `geo_categories_vs_clades.py` |
| `geo_categories_per_dataset.csv` | Output of `geo_categories_vs_clades.py` (Table S1) |

## `repeated_runs/`

In six datasets some samples were sequenced in more than one run, and each run was used as one sample.

| Script | Analysis |
|---|---|
| `runs_of_the_same_sample.csv` | Runs and GEO samples of the six datasets |
| `average_repeated_runs.R` | Averages the TPM values of the runs of each sample and repeats the AP clustering of these datasets |
| `compare_core_network.py` | Core network and clades of Figure 6 with the averaged runs, compared with those of the paper |

## `laboratory_sensitivity_and_runtime/`

| Script | Analysis |
|---|---|
| `lab_collapsed_support.py` | Support counted by laboratory instead of dataset, the core network without the largest laboratory, and random removal of the same number of datasets |
| `dataset_lab.csv` | Laboratory assigned to each dataset (60 laboratories) |
| `clades_without_largest_lab.py` | Clades of Figure 6 without the laboratory with the most datasets, against 1,000 removals of the same number of random datasets |
| `edge_strengths_without_largest_lab.R` | Mixed models of the edge types (Figure S9B) without the same laboratory |
| `time_pair_support.py` | Runtime and memory of building the U ≥ 15 core network from the AP clusters |
| `time_eclat_ap.R` | Runtime of the Eclat itemset mining and of AP clustering on example datasets |
| `ap_runtime_six_datasets.csv`, `eclat_runtime.csv` | Measured runtimes and memory (Table S9) |
