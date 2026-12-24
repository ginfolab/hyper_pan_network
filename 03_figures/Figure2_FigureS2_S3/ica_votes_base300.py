"""ICA arm, step 9: per-dataset iModulons (D'Agostino base 300) -> gene-pair support s(a,b).

Same rule as ica_votes3.py: in dataset d a pair scores 1 if both genes share at least one
iModulon of d, else 0; s(a,b) = sum over the 106 datasets. Run on ccfep1;
Keeps every pair with s >= 1 (was s >= 5) so that Figure 2 covers U = 1-4.
The pairs with s >= 5 are identical in both runs (3,835,457 pairs).

Usage: python ica_votes_base300.py <ica_out3 folder> <output .csv.gz> [base]
  ica_out3/ds###.npz are written by run_ica_v3.py and hold imod_flat_300 / imod_len_300.
"""
import glob, os, sys
import numpy as np
import pandas as pd
from scipy import sparse

src, dest = sys.argv[1], sys.argv[2]
CUT = sys.argv[3] if len(sys.argv) > 3 else "300"     # D'Agostino base: 300 (Figure 2), 550 or 800 (settings grid)
files = sorted(f for f in glob.glob(os.path.join(src, "ds*.npz")) if not os.path.basename(f).startswith("._"))
vocab, per_ds = {}, []
for f in files:
    z = np.load(f, allow_pickle=True)          # the project's own checkpoints (object array of gene IDs)
    genes = [str(g) for g in z["genes"]]
    lens, flat = z["imod_len_" + CUT], z["imod_flat_" + CUT]
    mods, p = [], 0
    for L in lens:
        mods.append(flat[p:p + L]); p += L
    for g in genes:
        vocab.setdefault(g, len(vocab))
    per_ds.append((int(z["idx"]), genes, mods))
G = len(vocab)
acc = None
for idx, genes, mods in per_ds:
    gmap = np.array([vocab[g] for g in genes], dtype=np.int32)
    rows, cols = [], []
    for m in mods:
        if len(m) < 2:
            continue
        gi = np.sort(gmap[m]); rows.append(np.repeat(gi, len(gi))); cols.append(np.tile(gi, len(gi)))
    if not rows:
        continue
    r = np.concatenate(rows); c = np.concatenate(cols); k = r < c
    M = sparse.coo_matrix((np.ones(k.sum(), np.int8), (r[k], c[k])), shape=(G, G)).tocsr()
    M.sum_duplicates(); M.data[:] = 1                  # one vote per dataset
    acc = M.astype(np.int16) if acc is None else acc + M.astype(np.int16)
acc = acc.tocoo()
inv = np.empty(G, dtype=object)
for g, i in vocab.items():
    inv[i] = g
a, b = inv[acc.row], inv[acc.col]; swap = a > b                  # a < b and a fixed order of the rows, so that Louvain is reproducible
df = pd.DataFrame({"a": np.where(swap, b, a), "b": np.where(swap, a, b), "s": acc.data.astype(np.int16)})
df[df.s >= 1].sort_values(["s", "a", "b"], ascending=[False, True, True]).to_csv(dest, index=False, compression="gzip")
