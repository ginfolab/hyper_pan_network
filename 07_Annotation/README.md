# Functional Annotation (`07_Annotation`)

Functional annotation of the *E. coli* pan-genome clusters (`Ec_…` = MBGD ortholog cluster) used for the enrichment analyses and the figures.

| File | Content |
|---|---|
| [`Ec_gene2go`](./Ec_gene2go) | Term → gene table (tab-separated, no header): COG, KEGG, TIGR and MBGD categories of 27,727 clusters, RegulonDB operons and regulons, and KEGG modules. The table holds no Gene Ontology terms. |
| [`Ec_go2term`](./Ec_go2term) | Names of the terms in `Ec_gene2go` |
| [`Ec_core_gene2GO_propagated.csv`](./Ec_core_gene2GO_propagated.csv) | Gene Ontology terms of the core-network genes (2,175 genes; RegulonDB Gene2GO, propagated to all parent terms with GO.db 3.22) |
| [`Ecoli_genename.fa`](./Ecoli_genename.fa) | Gene names: tab-separated table of the K-12 locus tag, MBGD cluster number and gene name (a table, not a FASTA file) |
| [`Kmodule4Ec05.txt`](./Kmodule4Ec05.txt) | List of the KEGG module identifiers |
| [`mge_genes.txt`](./mge_genes.txt) | Genes of mobile genetic elements and defence systems (prophages, genomic islands, insertion sequences, restriction–modification systems, CRISPR) |
| [`target_gene_list_final.RDS`](./target_gene_list_final.RDS) | Genes of the 11 largest modules with their universality U (515 genes); input of `03_figures/FigureS5_S6/FigureS6.R` |
