/* Single-gene moves that raise the hypergraph modularity (Kaminski et al. 2019) of a partition, "linear" weights: a hyperedge of d genes counts c/d
   for a community that holds c > d/2 of them. Genes are visited in the order given by perm (one row per sweep); each gene goes to the community with
   the largest gain among those present in its hyperedges; the sweeps end when no gene moves.
   Wt[t] = (total weight of the hyperedges of size D[t]) * (Cc[t]/D[t]) * choose(D[t], Cc[t]), the terms of the expected value. */
#include <stdlib.h>
static double expected(double q, int nt, const int *D, const int *Cc, const double *Wt, int maxd) {
  double p[256], r[256], s = 0; p[0] = r[0] = 1;
  for (int i = 1; i <= maxd; i++) { p[i] = p[i - 1] * q; r[i] = r[i - 1] * (1 - q); }
  for (int t = 0; t < nt; t++) s += Wt[t] * p[Cc[t]] * r[D[t] - Cc[t]];
  return s;
}
#define SHARE(d, c) (2 * (c) > (d) ? (double)(c) / (d) : 0.0)
int moves(int nE, int nV, const long *eptr, const int *emem, const long *gptr, const int *gedge, const double *w, int *memb, double gamma,
          int max_sweeps, const int *perm, int nt, const int *D, const int *Cc, const double *Wt, int maxd) {
  int k = 0, sweep; for (int v = 0; v < nV; v++) if (memb[v] >= k) k = memb[v] + 1;
  double *vol = calloc((size_t)k, 8), *deg = calloc((size_t)nV, 8), *ex = malloc((size_t)k * 8), *delta = calloc((size_t)k, 8), S = 0, V = 0;
  char *seen = calloc((size_t)k, 1); int *cand = malloc((size_t)k * sizeof(int)), *cnt = calloc((size_t)k, sizeof(int)), loc[256];
  for (int e = 0; e < nE; e++) { S += w[e]; for (long i = eptr[e]; i < eptr[e + 1]; i++) deg[emem[i]] += w[e]; }
  for (int v = 0; v < nV; v++) vol[memb[v]] += deg[v];
  for (int a = 0; a < k; a++) V += vol[a];
  for (int a = 0; a < k; a++) ex[a] = expected(vol[a] / V, nt, D, Cc, Wt, maxd);
  for (sweep = 0; sweep < max_sweeps; sweep++) {
    int n_moves = 0; const int *order = perm + (long)sweep * nV;
    for (int iv = 0; iv < nV; iv++) {
      int v = order[iv], a = memb[v], nc = 0, best = a; double now = 0, base = 0, best_gain = 0;
      for (long j = gptr[v]; j < gptr[v + 1]; j++) {                 /* hyperedges of v: value now, value without v in a, and change if v joins b */
        int e = gedge[j], d = (int)(eptr[e + 1] - eptr[e]), nl = 0, mx = 0, rest = 1;
        for (long i = eptr[e]; i < eptr[e + 1]; i++) { int m = memb[emem[i]]; if (!cnt[m]++) loc[nl++] = m; }
        for (int l = 0; l < nl; l++) { int c = cnt[loc[l]]; if (c > mx) mx = c; if (loc[l] == a) c--; if (c > rest) rest = c; }
        now += w[e] * SHARE(d, mx); base += w[e] * SHARE(d, rest);
        for (int l = 0; l < nl; l++) { int m = loc[l]; if (m != a) { if (!seen[m]) { seen[m] = 1; cand[nc++] = m; } if (cnt[m] + 1 > rest) delta[m] += w[e] * (SHARE(d, cnt[m] + 1) - SHARE(d, rest)); } }
        for (int l = 0; l < nl; l++) cnt[loc[l]] = 0;
      }
      if (!nc) continue;
      for (int i = 1; i < nc; i++) { int x = cand[i], j = i - 1; while (j >= 0 && cand[j] > x) { cand[j + 1] = cand[j]; j--; } cand[j + 1] = x; }
      double ex_a = expected((vol[a] - deg[v]) / V, nt, D, Cc, Wt, maxd);
      for (int i = 0; i < nc; i++) {
        int b = cand[i]; double gain = (base + delta[b] - now - gamma * (ex_a + expected((vol[b] + deg[v]) / V, nt, D, Cc, Wt, maxd) - ex[a] - ex[b])) / S;
        if (gain > best_gain + 1e-12) { best = b; best_gain = gain; }
      }
      for (int i = 0; i < nc; i++) { delta[cand[i]] = 0; seen[cand[i]] = 0; }
      if (best != a) { vol[a] -= deg[v]; vol[best] += deg[v]; memb[v] = best; n_moves++; ex[a] = expected(vol[a] / V, nt, D, Cc, Wt, maxd); ex[best] = expected(vol[best] / V, nt, D, Cc, Wt, maxd); }
    }
    if (!n_moves) break;
  }
  free(vol); free(deg); free(ex); free(delta); free(seen); free(cand); free(cnt); return sweep;
}
