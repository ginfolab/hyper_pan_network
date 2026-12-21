#!/usr/bin/env python
"""
Steps 8-9 of the ICA arm: per-dataset iModulons -> gene-pair votes -> support s(a,b).

Input : ica_out/ds###.npz written by run_ica_prod.py
        each holds `genes` (the dataset's gene IDs, Ec_####, in matrix row order),
        `imod_flat` + `imod_len` (concatenated gene INDICES of its iModulons).
Output: ica_pair_support.csv.gz  with columns a,b,s   (a<b, Ec IDs, s = 1..106)

Rule (identical to the paper's U, with AP clusters swapped for iModulons):
  in dataset d, a pair scores 1 if both genes sit in at least ONE common iModulon
  of that dataset, else 0 -- a gene the dataset never measured simply scores 0.
  s(a,b) is the sum over the 106 datasets.
iModulons may overlap; a pair is counted once per dataset no matter how many
iModulons it shares.
"""
import glob, os, sys
import numpy as np
import pandas as pd
from scipy import sparse

OUT_DIR = os.environ.get("ICA_OUT", "ica_out")
DEST = os.environ.get("ICA_PAIRS", "ica_pair_support.csv.gz")


def main():
    files = sorted(glob.glob(os.path.join(OUT_DIR, "ds*.npz")))
    if not files:
        sys.exit("no checkpoints in %s" % OUT_DIR)
    print("checkpoints: %d" % len(files), flush=True)

    # global gene vocabulary
    vocab = {}
    per_ds = []
    for f in files:
        z = np.load(f, allow_pickle=True)
        genes = [str(g) for g in z["genes"]]
        lens = z["imod_len"]
        flat = z["imod_flat"]
        mods, p = [], 0
        for L in lens:
            mods.append(flat[p:p + L]); p += L
        for g in genes:
            if g not in vocab:
                vocab[g] = len(vocab)
        per_ds.append((int(z["idx"]), genes, mods))
    G = len(vocab)
    print("gene vocabulary: %d" % G, flush=True)

    acc = None
    n_pairs_ds = []
    for idx, genes, mods in per_ds:
        gmap = np.array([vocab[g] for g in genes], dtype=np.int32)
        rows, cols = [], []
        for m in mods:
            if len(m) < 2:
                continue
            gi = np.sort(gmap[m])
            rows.append(np.repeat(gi, len(gi)))
            cols.append(np.tile(gi, len(gi)))
        if not rows:
            n_pairs_ds.append((idx, 0)); continue
        r = np.concatenate(rows); cl = np.concatenate(cols)
        keep = r < cl                      # upper triangle only
        r, cl = r[keep], cl[keep]
        M = sparse.coo_matrix((np.ones(len(r), np.int8), (r, cl)),
                              shape=(G, G)).tocsr()
        M.data[:] = 1                      # one vote per dataset, overlap-safe
        M.sum_duplicates()
        M.data[:] = 1
        acc = M.astype(np.int16) if acc is None else acc + M.astype(np.int16)
        n_pairs_ds.append((idx, int(M.nnz)))
        print("  ds%03d  iModulons=%-4d  voting pairs=%d" % (idx, len(mods), M.nnz), flush=True)

    acc = acc.tocoo()
    inv = np.empty(G, dtype=object)
    for g, i in vocab.items():
        inv[i] = g
    df = pd.DataFrame({"a": inv[acc.row], "b": inv[acc.col], "s": acc.data.astype(np.int16)})
    df = df[df.s >= 5].sort_values("s", ascending=False)
    df.to_csv(DEST, index=False, compression="gzip")
    print("\nwrote %s   pairs=%d  max s=%d" % (DEST, len(df), df.s.max()), flush=True)
    print(df.s.value_counts().sort_index(ascending=False).head(15).to_string(), flush=True)
    pd.DataFrame(n_pairs_ds, columns=["idx", "voting_pairs"]).to_csv(
        "ica_votes_per_dataset.csv", index=False)


if __name__ == "__main__":
    main()
