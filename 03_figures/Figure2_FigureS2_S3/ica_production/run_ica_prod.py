#!/usr/bin/env python
"""
ICA arm for the U-sweep method comparison.

Steps 2-3 of the agreed design (see HANDOFF section 18):
  per-dataset FastICA  ->  robust ICs (Sastry protocol)  ->  iModulons

TWO PUBLISHED PROTOCOLS EXIST — they differ by ~25.6x in cost. Verbatim:

  Sastry et al. 2021, PLoS Comput Biol 17(2):e1008647, Methods "Independent
  component analysis":  FastICA executed 100 times, convergence tolerance 1e-6
  (1e-3 for COLOMBOS), n_components = #PCs reconstructing 99% of variance,
  DBSCAN eps=0.1 / minimum cluster seed size 50, "This process was repeated 10
  times, and only ICs that consistently occurred in all runs were kept."
      => 100 x 10 = 1,000 FastICA runs per dataset.

  Sastry et al. 2019, Nat Commun 10:5536, Methods "Computing robust independent
  components":  FastICA executed 256 times, convergence tolerance 1e-8,
  n_components = #PCs reconstructing 99% of variance (200 for PRECISE),
  DBSCAN eps=0.1 / minimum cluster seed size 128 (50% of the 256 restarts),
  "we computed the clustered components 100 times, and found that 92 components
  were identified in every run".
      => 256 x 100 = 25,600 FastICA runs per dataset.

PROTOCOL below selects which one. Default "plos2021": it is the protocol of the
CROSS-DATASET paper (five heterogeneous datasets, 56-278 samples each), which is
the situation this arm reproduces, and it is ~25.6x cheaper. Measured cost on the
106 datasets: ~88 core-hours for plos2021 vs ~2,243 core-hours for nc2019.
Whichever is used must be named as such in the Methods -- do not write
"the Sastry protocol" without saying which paper.

Thresholding (identical in both papers): IC -> iModulon by iteratively removing
top-|weight| genes until the D'Agostino K^2 statistic of the remainder drops
below DAGOSTINO_CUTOFF.

Declared deviations from whichever protocol is selected:
  - centering: the 106 datasets have no designated reference condition, so each
    dataset is centered per-gene on its own mean (standard ICA preprocessing)
    instead of on a reference-condition mean (2019 used wild-type MG1655 on
    glucose M9; 2021 used a dataset-specific reference condition).
  - DAGOSTINO_CUTOFF is fixed at 550 rather than tuned by sensitivity analysis
    against known regulons as both papers did, because tuning it against
    RegulonDB would be circular here (RegulonDB is the evaluation standard).

Checkpoints one .npz per dataset in ica_out/ ; rerunning skips finished ones.
"""
import os, sys, json, time, warnings

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
from scipy import stats
from sklearn.decomposition import FastICA
from sklearn.cluster import DBSCAN
from joblib import Parallel, delayed

warnings.filterwarnings("ignore")

PROTOCOL = os.environ.get("ICA_PROTOCOL", "plos2021")   # "plos2021" | "nc2019"
_P = {
    # Sastry 2021 PLoS CB, Methods: 100 runs, tol 1e-6, min cluster seed 50,
    # process repeated 10 times.
    "plos2021": dict(N_RUNS=100, N_ROUNDS=10, DBSCAN_MIN=50, TOL=1e-6),
    # Sastry 2019 Nat Commun, Methods: 256 runs, tol 1e-8, min cluster seed 128
    # (50% of restarts), clustering repeated 100 times.
    "nc2019": dict(N_RUNS=256, N_ROUNDS=100, DBSCAN_MIN=128, TOL=1e-8),
}[PROTOCOL]

N_RUNS = _P["N_RUNS"]           # FastICA runs per round
N_ROUNDS = _P["N_ROUNDS"]       # rounds; an IC must survive all of them
DBSCAN_MIN = _P["DBSCAN_MIN"]   # component must recur in >= 50% of the runs
TOL = _P["TOL"]
DBSCAN_EPS = 0.1        # 1 - |corr| ; 0.1 => |r| >= 0.9  (both papers)
MATCH_COS = 0.9         # cross-round matching threshold  (d_xy < 0.1)
DAGOSTINO_CUTOFF = 550      # Sastry 2019, calibrated on PRECISE
DAGOSTINO_N_REF = 3923      # genes in PRECISE; cutoff is rescaled by gene count
MAX_ITER = 1000
N_JOBS = int(os.environ.get("ICA_NJOBS", "11"))

OUT = "ica_out"
os.makedirs(OUT, exist_ok=True)


DTYPE = np.float32 if os.environ.get("ICA_F32", "1") == "1" else np.float64


def load_ds(path, ng, ns):
    return np.fromfile(path, dtype=DTYPE).reshape(ng, ns, order="F").astype(np.float64)


def n_comp_99(X, frac=0.99):
    s = np.linalg.svd(X, compute_uv=False)
    v = s ** 2
    return int(np.searchsorted(np.cumsum(v) / v.sum(), frac) + 1)


def _prep(S):
    """S: (k, n_genes). Sign-fix on max-|w|, then center+unit-norm so that
    cosine similarity equals Pearson r."""
    S = S.astype(np.float32, copy=False)
    j = np.argmax(np.abs(S), axis=1)
    sgn = np.sign(S[np.arange(S.shape[0]), j])
    sgn[sgn == 0] = 1.0
    S = S * sgn[:, None]
    S -= S.mean(axis=1, keepdims=True)
    S /= np.linalg.norm(S, axis=1, keepdims=True) + 1e-12
    return S


def _one_run(path, ng, ns, k, seed):
    os.environ["OMP_NUM_THREADS"] = "1"
    X = load_ds(path, ng, ns)
    ica = FastICA(n_components=k, whiten="unit-variance", fun="logcosh",
                  tol=TOL, max_iter=MAX_ITER, random_state=seed)
    S = ica.fit_transform(X)          # (n_genes, k)
    return _prep(S.T)                 # (k, n_genes)


def robust_round(path, ng, ns, k, seed0):
    """100 FastICA runs + DBSCAN -> centroids of robust components."""
    parts = Parallel(n_jobs=N_JOBS, backend="loky")(
        delayed(_one_run)(path, ng, ns, k, seed0 + r) for r in range(N_RUNS))
    P = np.vstack(parts)                                  # (N_RUNS*k, n_genes)
    del parts
    lab = DBSCAN(eps=DBSCAN_EPS, min_samples=DBSCAN_MIN, metric="cosine",
                 algorithm="brute", n_jobs=N_JOBS).fit_predict(P)
    cents = []
    for c in sorted(set(lab) - {-1}):
        cents.append(P[lab == c].mean(axis=0))
    del P
    if not cents:
        return np.zeros((0, ng), dtype=np.float32)
    return _prep(np.vstack(cents))


def dagostino_cutoff_for(n_genes):
    """Sastry's cutoff rescaled to this dataset's gene count.

    The D'Agostino K^2 statistic grows with the sample size (here: the number of
    genes), so a constant cutoff is not transferable between datasets of different
    size. Sastry 2019 calibrated 550 on PRECISE, which has 3,923 genes; Sastry 2021
    re-calibrated the cutoff "for each individual dataset". We keep the calibrated
    threshold on the SHAPE of the non-normality and rescale it by gene count:

        cutoff(n) = 550 * n / 3923

    Rescaling (not re-fitting) keeps the choice independent of RegulonDB, which is
    the evaluation standard for every arm of this comparison.

    Measured on this data (full protocol): a constant 550 leaves 11 of 12 robust
    components of the smallest dataset (1,648 genes) with an EMPTY gene set, while
    datasets above ~4,500 genes are unaffected.
    """
    return DAGOSTINO_CUTOFF * n_genes / DAGOSTINO_N_REF


def dagostino_threshold(w, cutoff=None):
    if cutoff is None:
        cutoff = dagostino_cutoff_for(len(w))
    """Sastry's iterative-removal thresholding. w: 1-D IC gene weights.
    Returns the absolute-weight cutoff defining the iModulon."""
    order = np.argsort(-np.abs(w))
    keep = np.ones(w.size, dtype=bool)
    K = stats.normaltest(w).statistic
    i = 0
    while K > cutoff and i < w.size - 8:
        keep[order[i]] = False
        i += 1
        K = stats.normaltest(w[keep]).statistic
    if i == 0:
        return np.abs(w).max() + 1.0     # no gene passes -> empty iModulon
    return np.abs(w[order[:i]]).min()


def process(e, k):
    path, ng, ns = e["file"], e["n_genes"], e["n_samples"]
    rounds = []
    for r in range(N_ROUNDS):
        rounds.append(robust_round(path, ng, ns, k, seed0=1000 * r + 1))
        if rounds[-1].shape[0] == 0:
            break
    base = rounds[0]
    if base.shape[0] == 0:
        return np.zeros((0, ng), dtype=np.float32), np.zeros(0, dtype=bool)
    ok = np.ones(base.shape[0], dtype=bool)
    for other in rounds[1:]:
        if other.shape[0] == 0:
            ok[:] = False
            break
        ok &= (np.abs(base @ other.T).max(axis=1) >= MATCH_COS)
    return base[ok], ok


def main():
    man = json.load(open(os.environ.get("ICA_MANIFEST", "manifest.json")))
    todo = []
    for e in man:
        f = os.path.join(OUT, "ds%03d.npz" % e["idx"])
        if not os.path.exists(f):
            todo.append(e)
    # most expensive first: cost ~ n_genes * k^2
    ks = {}
    for e in man:
        X = load_ds(e["file"], e["n_genes"], e["n_samples"])
        ks[e["idx"]] = n_comp_99(X)
    todo.sort(key=lambda e: -(e["n_genes"] * ks[e["idx"]] ** 2))
    lim = int(os.environ.get("ICA_LIMIT", "0"))
    if lim:
        todo = todo[-lim:]            # cheapest ones first for a dry run
    print("datasets to do: %d / %d  (n_jobs=%d, protocol=%s, %d runs x %d rounds)"
          % (len(todo), len(man), N_JOBS, PROTOCOL, N_RUNS, N_ROUNDS), flush=True)
    LOG = open("progress.log", "a", buffering=1)
    for n, e in enumerate(todo, 1):
        k = ks[e["idx"]]
        t0 = time.time()
        S, _ = process(e, k)
        imods = []
        for row in S:
            thr = dagostino_threshold(row)
            imods.append(np.where(np.abs(row) >= thr)[0].astype(np.int32))
        np.savez_compressed(
            os.path.join(OUT, "ds%03d.npz" % e["idx"]),
            idx=e["idx"], k=k, n_robust=S.shape[0],
            genes=np.array(e["genes"], dtype=object),
            imod_flat=np.concatenate(imods) if imods else np.zeros(0, np.int32),
            imod_len=np.array([len(x) for x in imods], dtype=np.int32),
        )
        LOG.write("[%3d/%3d] ds%03d k=%d robust=%d imods=%d %.1f min\n"
                  % (n, len(todo), e["idx"], k, S.shape[0], len(imods), (time.time()-t0)/60))
        print("[%3d/%3d] ds%-4d k=%-4d robust=%-4d imods=%-4d sizes med=%-5s  %.1f min"
              % (n, len(todo), e["idx"], k, S.shape[0], len(imods),
                 (int(np.median([len(x) for x in imods])) if imods else "-"),
                 (time.time() - t0) / 60), flush=True)
    print("ALL DONE", flush=True)


def _guard():
    """Refuse to start the full pipeline unless the caller asked for it on purpose.

    This script's main is a ~300 core-hour job. It was once started by accident
    by `python run_ica_arm.py --help` (there is no argument parser, so the flag was
    ignored and main ran), and it pegged a laptop for hours. Running it now takes
    an explicit opt-in that cannot be triggered by a stray flag.
    """
    import json as _json
    if os.environ.get("ICA_RUN") != "yes":
        man_n = "?"
        try:
            man_n = len(_json.load(open("ica_in/manifest.json")))
        except Exception:
            pass
        print(
            "run_ica_arm.py — NOT started (safety guard).\n"
            f"  protocol        : {PROTOCOL}  ({N_RUNS} runs x {N_ROUNDS} rounds "
            f"= {N_RUNS * N_ROUNDS} FastICA runs per dataset)\n"
            f"  datasets found  : {man_n}\n"
            f"  n_jobs          : {N_JOBS}\n"
            "  estimated cost  : ~292 core-hours on a cluster node; do NOT run on a laptop.\n"
            "\n"
            "To really run it:   ICA_RUN=yes python run_ica_arm.py\n"
            "Smaller protocol:   ICA_PROTOCOL=plos2021 ICA_NJOBS=4 ICA_RUN=yes python run_ica_arm.py\n",
            flush=True)
        raise SystemExit(0)


if __name__ == "__main__":
    _guard()
    main()
