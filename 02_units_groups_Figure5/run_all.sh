#!/bin/bash
# run_all.sh - Figure 5 network, full run from raw files.
# Order: 10 -> 11 -> 12 -> 13 -> 14 -> 15 -> 16 (units + groups) -> 30 -> 31 -> 32 -> 33 -> 34 -> 35 (network, layout, COG, XGMML, previews)
# lib_grouping.R is a library (sourced by 12 and 15). 36 is the RCy3 script to run inside Cytoscape.
set -euo pipefail
export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8
export FIG56_OUT="${FIG56_OUT:-/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output}"
export PYTHONHASHSEED=0                                         # layout uses a deterministic order anyway; fixed for safety
RS="${RS:-Rscript}"; PY="${PY:-python}"
cd "$(dirname "$0")"
mkdir -p "$FIG56_OUT"
$RS -e 'p <- c("data.table","Matrix","igraph"); m <- p[!sapply(p, requireNamespace, quietly = TRUE)]; if (length(m)) stop("missing R packages: ", paste(m, collapse = ", ")); cat("R", as.character(getRversion()), "| igraph", as.character(packageVersion("igraph")), "\n")'
$PY -c 'import pandas, numpy, networkx, matplotlib, fim; print("python ok | pandas", pandas.__version__, "| networkx", networkx.__version__)'
$RS 10_module_gene_map.R
$PY 11_submodule_inputs.py
$RS 12_submodule_merge.R
$PY 13_unit_table.py
$PY 14_group_input.py
$RS 15_group_run.R
$PY 16_group_table.py
$RS 30_fig5_gene_annotation.R
$PY 31_fig5_edges.py
$PY 32_fig5_layout.py
$PY 33_fig5_cog.py
$PY 34_fig5_xgmml.py
$PY 35_fig5_preview.py
