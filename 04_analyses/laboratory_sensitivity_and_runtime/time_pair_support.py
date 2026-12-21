# time to build the U >= 15 core network by counting co-clustered gene pairs
import time, resource, numpy as np, pandas as pd
import sys
from pathlib import Path
t0 = time.time()
ap = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else "../../05_data/AP_info_all_0.5.txt", sep="\t")   # Usage: python time_pair_support.py [AP_info_all_0.5.txt]
ap["ds"] = ap.batch_cluster.str.rsplit("_", n=1).str[0]
gi = {g: i for i, g in enumerate(sorted(ap.ID.unique()))}; N = len(gi)
t1 = time.time(); allk = []
for ds, sub in ap.groupby("ds"):
    ks = []
    for _, cl in sub.groupby("batch_cluster"):
        idx = np.sort(np.fromiter((gi[g] for g in cl.ID), int))
        if len(idx) < 2: continue
        a, b = np.triu_indices(len(idx), 1); ks.append(idx[a].astype(np.int64) * N + idx[b])
    allk.append(np.unique(np.concatenate(ks)))
k, c = np.unique(np.concatenate(allk), return_counts=True)
t2 = time.time()
print("rows", len(ap), "genes", N, "pairs", len(k), "core pairs", int((c >= 15).sum()))
print(f"read {t1-t0:.1f} s; count {t2-t1:.1f} s; peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**2:.2f} GB (single thread)")
