"""Joined pairs of units that share a RegulonDB term, in the groups from hyperedges and in the groups from gene pairs (Figure S19).
A unit is annotated with a term when the term contains at least half of its genes (terms with at least two genes in the core network). The share of co-regulated
pairs is compared with 1,000 permutations of the group labels over the grouped units (seed 0), with all groups and without the largest group of each kind.
Inputs: data/groups_hyperedges_and_pairs.csv, data/regulondb_annotation_flat.csv, data/core_genes_modules_k12.csv. Output: data/coregulation_of_grouped_pairs.csv."""
from pathlib import Path
import numpy as np, pandas as pd
D = Path(__file__).resolve().parent / "data"
core = set(pd.read_csv(D / "core_genes_modules_k12.csv").Ec_clustid)
terms = [t for t in (set(x) & core for x in pd.read_csv(D / "regulondb_annotation_flat.csv").Term_clustid.str.split(r",\s*")) if len(t) >= 2]
G = pd.read_csv(D / "groups_hyperedges_and_pairs.csv"); G["genes"] = G.genes.str.split(";").map(set)
def test(g, runs=1000):
    g = g.sort_values("unit"); lab = g.group.to_numpy(object); ann = [{i for i, t in enumerate(terms) if len(s & t) >= 0.5 * len(s)} for s in g.genes]; n = len(g)
    co = np.array([[i != j and bool(ann[i] & ann[j]) for j in range(n)] for i in range(n)]); score = lambda l: int((co & (l[:, None] == l[None, :])).sum()) // 2
    pairs = int((lab[:, None] == lab[None, :]).sum() - n) // 2; rng = np.random.default_rng(0); null = np.array([score(rng.permutation(lab)) / pairs for _ in range(runs)]); obs = score(lab) / pairs
    return dict(units=n, co=score(lab), pairs=pairs, prec=obs, null_mean=null.mean(), null_sd=null.std(), fold=obs / null.mean(), p=((null >= obs).sum() + 1) / (runs + 1))
rows = {}
for kind, g in G.groupby("groups"):
    size = g.group.value_counts(); rows[f"{kind}, all {len(size)} groups"] = test(g); rows[f"{kind}, without the largest group"] = test(g[g.group != size.index[0]])
R = pd.DataFrame(rows).T; R.to_csv(D / "coregulation_of_grouped_pairs.csv"); print(R.round(4).to_string())
