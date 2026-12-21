#!/bin/bash
# Rebuild submodules, units and groups (Figure 5 pipeline, steps 10-16) from the core network at U >= $1.
# U_SPLIT = $1 (support for splitting modules > 20 genes), U_ATTACH2 = $1 - 4 (second attach pass, as 15 / 11).
# Group layer unchanged: c = 8, u = 9, gamma = 4.  Usage: bash run_U.sh <U> <module_map.csv> <out folder>
set -e
cd "$(dirname "$0")"
export PYTHONPATH="${PYFIM_DIR:-}" PYTHONHASHSEED=0 MODULE_MAP="$2" FIG56_OUT="$3" U_SPLIT="$1" U_ATTACH2=$(( $1 - 4 ))
export AP_FILE=${AP_FILE:-/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/U_sensitivity_2026-12-19/AP_info_all_0.5_copy.txt}
mkdir -p "$FIG56_OUT"
Rscript 10_module_gene_map.R && python 11_submodule_inputs.py && Rscript 12_submodule_merge.R && python 13_unit_table.py \
 && python 14_group_input.py && Rscript 15_group_run.R && python 16_group_table.py
