# Coverage of modules from gene pairs and from hyperedges (Figure S17)

Run in this order, from this folder. The itemsets and the module tables are written to `work/` (not included). Each step can also be started for some values of U only (see the header of the script).

| Script | Step |
|---|---|
| `00_mine_maximal_itemsets.py` | Maximal itemsets (at least two genes) of the AP clusters at each of the 16 values of U (`pyfim`) |
| `01_modules_from_gene_pairs.R` | Gene pairs, Louvain (weight U²), and the same network with each edge weighted by hyperedge support |
| `02_modules_bipartite_infomap.py` | Genes linked to the maximal itemsets that contain them (weight U²), Infomap at Markov time 1 (best of 10 trials) |
| `03_modules_hypergraph_modularity.py` | Hypergraph modularity of the maximal itemsets (weight U², γ = 2); the gene moves are in `hypergraph_moves.c`, which the script compiles with `gcc` |
| `04_coverage.py` | Genes covered by matching RegulonDB terms; writes `../data/coverage_pairs_vs_hyperedges.csv`, which `../02_draw_figures.py` draws |

**Rule of step 4.** A term (at least two of its genes in the network) and a module (at least two genes) match only if they share at least two genes; precision is computed over the module and recall over the genes of the term that are present in the network. Each term is matched to the module with the highest F-score, and a gene is covered when it lies in the overlap of a term and its best module with F-score ≥ 0.5.

Every method was run with 50 random seeds at U = 5–12, 15, 20, 25, 30, 35, 40, 45 and 50. The settings of steps 2 and 3 are the best of 10 (link weight U or U², Markov time 0.25, 0.5, 1, 2 or 4) and 32 combinations by the number of genes covered by operons and RC_strict sets.

**Versions.** Step 2 needs igraph 1.0 or later. Its Infomap agrees with the Infomap package of the authors of the method (at U = 20 both reach a description length of 9.06 bits, 501 and 502 modules). Earlier igraph versions stop at worse partitions of these networks (9.52 bits, 542 modules).
