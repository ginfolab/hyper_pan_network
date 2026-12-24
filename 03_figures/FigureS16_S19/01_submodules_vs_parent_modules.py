"""Submodules vs their parent modules against RegulonDB, F-score as in Figure 4.
Precision over the K-12 genes of a unit, recall over Term_size, at least two shared genes; a unit matches a type when one term reaches F >= 0.5,
and a term is matched when at least one unit reaches F >= 0.5 with it (these numbers of terms are drawn in Figure S18).
Random expectation: 1,000 random divisions of each parent module into parts of the same sizes (seed 20261224).
Inputs: data/grp2_units_hyper.csv, data/regulondb_annotation_flat.csv, data/core_genes_modules_k12.csv (from Module_Gene_Region_Annotation.RDS)."""
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp
D = Path(__file__).resolve().parent / "data"
U = pd.read_csv(D / "grp2_units_hyper.csv"); U["gs"] = U.genes.str.split(";")
R = pd.read_csv(D / "regulondb_annotation_flat.csv"); TG = list(R.Term_clustid.str.split(r",\s*").map(set)); TS = R.Term_size.to_numpy(float)
TY = R.Type.replace({"RC_only": "RC_strict", "RC_muti": "RC_extended"}).to_numpy()
A = pd.read_csv(D / "core_genes_modules_k12.csv"); k12 = set(A[A.K12 == 1].Ec_clustid); M = A[A.Module.notna()].groupby("Module").Ec_clustid.apply(set)
sub = U[U.unit.str.contains("_S")]; par = sorted(sub.parent.unique(), key=lambda x: -len(M[x]))
allg = sorted(set().union(*TG) | set(A.Ec_clustid)); ai = {x: i for i, x in enumerate(allg)}
def incidence(sets): return sp.csr_matrix((np.ones(sum(map(len, sets))), ([ai[x] for s in sets for x in s], np.repeat(np.arange(len(sets)), [len(s) for s in sets]))), shape=(len(allg), len(sets)))
TM = incidence(TG).T.tocsr()
def fscore(sets):
    O = (TM @ incidence(sets)).toarray(); k = np.array([len(set(s) & k12) for s in sets], float)
    F = np.nan_to_num(2 * O / (TS[:, None] + np.where(k > 0, k, np.nan)[None, :])); F[O < 2] = 0; return F
TYPES = ["Operon", "RC_strict", "RC_extended", "Regulon"]
hit = lambda F, t: {**{y: (F[TY == y] >= t - 1e-9).any(0) for y in TYPES}, "Any type": (F >= t - 1e-9).any(0)}
nterm = lambda F, t: {y: int((F[TY == y] >= t - 1e-9).any(1).sum()) for y in TYPES}
Fs, Fp = fscore(sub.gs.tolist()), fscore([M[p] for p in par]); hs, hp, hs8, hp8 = hit(Fs, .5), hit(Fp, .5), hit(Fs, .8), hit(Fp, .8)
rng = np.random.default_rng(20261224); null, nullt = [], []
for _ in range(1000):
    S = []
    for p in par:
        gl = rng.permutation(sorted(M[p])); i = 0
        for k in sub[sub.parent == p].n: S.append(gl[i:i + k]); i += k
    F = fscore(S); null.append({k: v.mean() for k, v in hit(F, .5).items()}); nullt.append(nterm(F, .5))
N, NT = pd.DataFrame(null), pd.DataFrame(nullt); ts, tp = nterm(Fs, .5), nterm(Fp, .5)
T = pd.DataFrame([dict(type=t, sub_matched=int(hs[t].sum()), sub_n=len(sub), parent_matched=int(hp[t].sum()), parent_n=len(par), random_mean=N[t].mean(), random_lo=N[t].quantile(.025), random_hi=N[t].quantile(.975),
                       perm_p=(1 + (N[t] >= hs[t].mean() - 1e-9).sum()) / 1001, sub_F08=int(hs8[t].sum()), parent_F08=int(hp8[t].sum()),
                       **(dict(sub_terms=ts[t], parent_terms=tp[t], random_terms_mean=NT[t].mean(), random_terms_lo=NT[t].quantile(.025), random_terms_hi=NT[t].quantile(.975), perm_p_terms=(1 + (NT[t] >= ts[t]).sum()) / 1001) if t in ts else {})) for t in TYPES + ["Any type"]])
T = T.astype({"sub_terms": "Int64", "parent_terms": "Int64"}); T.round(4).to_csv(D / "submodules_vs_parent_modules.csv", index=False); print(T.round(3).to_string())
