"""Node lists for region_enrichment.R from the two tables in 05_data: modules, submodules, groups and the subregions of Figure 6.
Usage: python enrichment_nodes.py nodes.csv core_genes.txt
Output: nodes.csv (Node_ID, Gene) and core_genes.txt (the 2,604 genes of the core network)"""
import sys
from pathlib import Path
import pandas as pd
D = Path(__file__).resolve().parents[2] / "05_data"
M = pd.read_csv(D / "core_network_louvain_modules.csv"); U = pd.read_csv(D / "units_and_groups.csv")
U["gene"] = U.genes.str.split(";"); G = U.explode("gene")
sub = G[G.unit != G.parent_module]
parts = [(M.Module, M.gene), (sub.unit, sub.gene)] + [(d[c], d.gene) for c in ("group", "subregion") for d in [G.dropna(subset=[c])]]
N = pd.concat([pd.DataFrame({"Node_ID": a, "Gene": b}) for a, b in parts])
N.to_csv(sys.argv[1], index=False); Path(sys.argv[2]).write_text("\n".join(M.gene) + "\n")
print(N.Node_ID.nunique(), "nodes,", len(M), "core genes")
