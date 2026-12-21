"""Re-run the ICA arm (same protocol and seeds as run_ica_prod.py) but SAVE the robust IC weight vectors,
and threshold every IC at three D'Agostino cutoffs (300, 550, 800; each rescaled by gene count as before)."""
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import run_ica_prod as R
OUT = "ica_out3"; os.makedirs(OUT, exist_ok=True)
CUTS = [300, 550, 800]
man = json.load(open(os.environ.get("ICA_MANIFEST", "manifest.json")))
ks = {e["idx"]: R.n_comp_99(R.load_ds(e["file"], e["n_genes"], e["n_samples"])) for e in man}
todo = [e for e in man if not os.path.exists(os.path.join(OUT, "ds%03d.npz" % e["idx"]))]
todo.sort(key=lambda e: -(e["n_genes"] * ks[e["idx"]] ** 2))
NP = int(os.environ.get("ICA_NPART", "1")); PART = int(os.environ.get("ICA_PART", "0"))
if NP > 1:
    load = [0.0] * NP; asg = {}
    for e in sorted(man, key=lambda e: -(e["n_genes"] * ks[e["idx"]] ** 2)):
        j = min(range(NP), key=lambda q: load[q]); asg[e["idx"]] = j; load[j] += e["n_genes"] * ks[e["idx"]] ** 2
    todo = [e for e in todo if asg[e["idx"]] == PART]
for n, e in enumerate(todo, 1):
    t0 = time.time(); S, _ = R.process(e, ks[e["idx"]]); out = dict(idx=e["idx"], k=ks[e["idx"]], n_robust=S.shape[0], genes=np.array(e["genes"], dtype=object), S=S.astype(np.float32))
    for c in CUTS:
        imods = []
        for row in S:
            thr = R.dagostino_threshold(row, cutoff=c * len(row) / R.DAGOSTINO_N_REF); imods.append(np.where(np.abs(row) >= thr)[0].astype(np.int32))
        out[f"imod_flat_{c}"] = np.concatenate(imods) if imods else np.zeros(0, np.int32); out[f"imod_len_{c}"] = np.array([len(x) for x in imods], dtype=np.int32)
    np.savez_compressed(os.path.join(OUT, "ds%03d.npz" % e["idx"]), **out)
    print("[%d/%d] ds%03d k=%d robust=%d %.1f min" % (n, len(todo), e["idx"], ks[e["idx"]], S.shape[0], (time.time() - t0) / 60), flush=True)
print("ALL DONE", flush=True)
