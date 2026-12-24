"""Sign of the Pearson correlation between genes that share an AP cluster.
AP clustering used the signed correlation matrix of each dataset, with non-significant correlations (BH-adjusted p >= 0.05) set to zero. This script recomputes the correlations
of all gene pairs that share a cluster and counts the negative ones, for all AP clusters and for the gene pairs of the core network (U >= 15).
Usage:  python correlation_sign_within_clusters.py <New_pangenome_Escherichia_coli_TPM5.xlsx> <AP_info_all_0.5.txt> [output.csv]
Input:  the TPM workbook of 01_pipeline (one sheet per dataset, genes x samples) and 05_data/AP_info_all_0.5.txt.
Needs:  numpy, pandas, scipy, pyfim (fim) and python-calamine."""
import sys, itertools
import numpy as np, pandas as pd, fim
from scipy import stats
from python_calamine import CalamineWorkbook
ap = pd.read_csv(sys.argv[2], sep="\t"); ap["dataset"] = ap.batch_cluster.str.rsplit("_", n=1).str[0]
core = {tuple(sorted(x[0])) for x in fim.fpgrowth([list(d.ID) for _, d in ap.groupby("batch_cluster")], target="s", supp=-15, zmin=2, zmax=2, report="a")}
book = CalamineWorkbook.from_path(sys.argv[1]); rows = []; BINS = 200000
for name, g in ap.groupby("dataset"):
    sheet = book.get_sheet_by_name(name).to_python()
    genes = ["Ec_" + str(r[0]).rsplit("&", 1)[1].replace("Ec_", "") for r in sheet[1:]]; X = np.array([r[1:] for r in sheet[1:]], dtype=float); n = X.shape[1]
    row = {}
    for i, x in enumerate(genes): row.setdefault(x, i)
    Z = X - X.mean(1, keepdims=True); norm = np.linalg.norm(Z, axis=1); flat = norm < 1e-9; Z /= np.where(flat, 1, norm)[:, None]; Z[flat] = 0
    # smallest |r| that is significant after BH correction over all gene pairs of the dataset, from a histogram of |r|
    h = np.zeros(BINS + 1); G = len(Z)
    for s in range(0, G, 800):
        r = np.abs(Z[s:s + 800] @ Z.T); upper = np.arange(s, min(s + 800, G))[:, None] < np.arange(G)[None]; h += np.bincount(np.minimum((r[upper] * BINS).astype(int), BINS), minlength=BINS + 1)
    above = h[::-1].cumsum()[::-1]; edge = np.arange(BINS + 1) / BINS; p = 2 * stats.t.sf(edge * np.sqrt((n - 2) / np.maximum(1 - edge ** 2, 1e-15)), n - 2)
    ok = p <= 0.05 * above / h.sum(); cut = edge[np.argmax(ok)] if ok.any() else 2.0
    c = dict(dataset=name, samples=n, r_cutoff=cut, clusters=0, clusters_with_central_gene=0, pairs=0, positive=0, negative=0, negative_significant=0, core_pairs=0, core_not_positive=0)
    for _, d in g.groupby("batch_cluster"):
        ids = sorted(d.ID)
        if len(ids) < 2: continue
        i = [row[x] for x in ids]; R = Z[i] @ Z[i].T; iu = np.triu_indices(len(i), 1); r = R[iu]
        c["clusters"] += 1; c["clusters_with_central_gene"] += int((R > -cut).all(1).any())      # a gene without a significant negative correlation to any member
        c["pairs"] += len(r); c["positive"] += int((r > 0).sum()); c["negative"] += int((r < 0).sum()); c["negative_significant"] += int((r <= -cut).sum())
        for pair, v in zip(itertools.combinations(ids, 2), r):
            if pair in core: c["core_pairs"] += 1; c["core_not_positive"] += int(v <= 0)
    rows.append(c)
T = pd.DataFrame(rows); S = T.drop(columns=["dataset", "samples", "r_cutoff"]).sum()
if len(sys.argv) > 3: T.to_csv(sys.argv[3], index=False)
print(len(T), "datasets;", len(core), "core gene pairs"); print(S.to_string()); print("positive: %.4f%% of the pairs that share a cluster" % (100 * S.positive / S.pairs))
