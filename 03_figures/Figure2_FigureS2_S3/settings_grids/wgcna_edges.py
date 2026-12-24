"""Consensus WGCNA edges for Figure 2: per dataset an unsigned TOM (|r|^beta, log2(TPM+1)), top 2% of the pairs;
the weight of a pair at cutoff U is the U-th largest of its values. Writes wg<beta>_<U>.csv (a, b, v).
Usage: python wgcna_edges.py <TPM workbook> <out folder> <beta> <U list, e.g. 5-70>"""
import sys, gc, time, numpy as np, pandas as pd
xls, out, beta, us = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
lo, hi = map(int, us.split('-')); t0 = time.time()
x = pd.ExcelFile(xls, engine='calamine'); per = []; seen = set()
for sh in x.sheet_names:
    d = x.parse(sh); g = ['Ec_' + str(s).split('&', 2)[2] for s in d.iloc[:, 0]]
    per.append((g, d.iloc[:, 1:].to_numpy(float))); seen.update(g)
G = sorted(seen); ix = {s: i for i, s in enumerate(G)}; A, V = [], []
for k, (gid, m) in enumerate(per):
    y = np.log2(m + 1); ok = y.std(1) > 1e-10; y = y[ok]; gi = np.array([ix[s] for s, o in zip(gid, ok) if o]); n = len(gi)
    z = y - y.mean(1, keepdims=True); z /= np.sqrt((z ** 2).sum(1, keepdims=True))
    a = np.abs(np.clip(z @ z.T, -1, 1)) ** beta; np.fill_diagonal(a, 0)
    deg = a.sum(1); T = a @ a; T += a; a -= 1; a *= -1; a += np.minimum.outer(deg, deg); T /= a; del a
    iu = np.triu_indices(n, 1); v = T[iu].astype(np.float32); del T
    kk = int(np.floor(0.02 * (n * (n - 1) // 2))); sel = np.argpartition(-v, kk - 1)[:kk]; sel = sel[v[sel] > 0]
    ga, gb = gi[iu[0][sel]], gi[iu[1][sel]]; A.append(np.minimum(ga, gb).astype(np.int64) * len(G) + np.maximum(ga, gb)); V.append(v[sel])
    del iu, v; gc.collect()
    if k % 25 == 0: print(beta, k, n, round(time.time() - t0), flush=True)
code, val = np.concatenate(A), np.concatenate(V); o = np.lexsort((-val, code)); code, val = code[o], val[o]
st = np.r_[True, code[1:] != code[:-1]]; idx = np.arange(len(code)); rk = idx - np.maximum.accumulate(np.where(st, idx, 0)) + 1
names = np.array(G)
for U in range(lo, hi + 1):
    q = rk == U
    if q.any(): pd.DataFrame({'a': names[code[q] // len(G)], 'b': names[code[q] % len(G)], 'v': val[q]}).to_csv(f'{out}/wg{beta}_{U}.csv', index=False)
print('done', beta, 'max U', rk.max(), round(time.time() - t0))
