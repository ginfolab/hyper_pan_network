# =====================================================================================
# 32_fig5_layout.py  -  Figure 5, step F2: node table (attributes + layout coordinates)
# Re-runs, in order, the layout steps of the original analysis (in order):
#   A start positions: old Figure 5 positions from the authors' Cytoscape session; submodules on a
#     circle around their parent; far-away group members pulled to the group median; nodes without a position
#     at the mean of their u=11 neighbours (+ normal noise, seed = len(name)); circle-overlap removal.
#   B groups laid out internally on a circle (members ordered by angle), group centres pushed apart.
#   C switch to the u=9 edge set: new nodes placed at neighbour mean (+noise), groups re-packed
#     (3000 steps with pull 0.01, then 6000 more steps with pull 0.002).  -> node table, x/y rounded to 0.1
#   D Node_Id of submodules "k.j" -> "k-j"; integer columns; y_flip; Group_box.
#   E "supernodes" (a multi-unit group or a single node); force layout of the largest connected
#     component, small components and isolated supernodes on rings (intermediate; it fixes the rounded
#     within-supernode offsets used below).
#   F final layout: offsets scaled so no node overlaps inside a supernode; force layout of the main
#     component (krep 800, kgrav 0.006), dangling leaves pulled in, anisotropic compaction (0.7, 1.5),
#     rectangle-overlap removal of group boxes; small components + isolated supernodes shelf-packed in a
#     column on the left, sorted by Region then height.
#   G Node_Id "k-j" -> "k_j".
# ORDER OF COMPONENT MEMBERS (the one non-reproducible point, see FIGURE5_README.md):
#   the parent code used list(set) of networkx connected components (main = list(comps[0])). The iteration
#   order of a Python set of strings depends on the per-process string-hash key (PYTHONHASHSEED not set ->
#   random), and the force layouts depend on node order. FIG5_ORDER=graph (default) uses the deterministic
#   order of the supernode graph instead; FIG5_ORDER=set reproduces the original hash-dependent behaviour.
# Inputs : Module(Cyto)_relation_node.txt, Module_network_shared_hyperedges.cys;
#          <OUT>/units_hyper.csv, <OUT>/groups_hyper_c8_u9_g4.csv, <OUT>/Fig5_new_edges.txt, <OUT>/work/fig5_edges_u11.csv
# Output : <OUT>/work/fig5_nodes_layout.txt  (302 nodes x 27 columns; input of 33_);
#          <OUT>/work/fig5_nodes_stageC.txt (intermediate after step C, for verification)
# Run    : python 32_fig5_layout.py     (pandas, numpy, networkx 3.6.1, matplotlib; ~1-2 min)
# =====================================================================================
import os, re, zipfile, itertools, collections
from collections import defaultdict
import numpy as np, pandas as pd, networkx as nx
from matplotlib.colors import to_hex

NODE_FILE = "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/Module(Cyto)_relation_node.txt"
CYS_FILE = "/Users/jiangzhenbo/Desktop/Rwork/test/New_Escherichia_coli/Gephi/Cyto/Module_network_shared_hyperedges.cys"
OUT = os.environ.get("FIG56_OUT", "/Users/jiangzhenbo/Desktop/Rwork/test/Fig5_Fig6_output")
ORDER = os.environ.get("FIG5_ORDER", "graph")
for f in [NODE_FILE, CYS_FILE, f"{OUT}/units_hyper.csv", f"{OUT}/groups_hyper_c8_u9_g4.csv",
          f"{OUT}/Fig5_new_edges.txt", f"{OUT}/work/fig5_edges_u11.csv"]:
    assert os.path.exists(f), f"missing input: {f}"

def node_id(u):
    mm = re.match(r"Module_(\d+)(?:_S(\d+))?$", u)
    return f"S1_M{mm.group(1)}" + (f"_S{mm.group(2)}" if mm.group(2) else "")
def nsize(s): return float(np.interp(s, [0, 39.3, 200], [22.6, 90.2, 100]))   # = ModuLand NODE_SIZE mapping of the .cys

N = pd.read_csv(NODE_FILE, sep="\t"); NN = N.set_index("Node_name"); cols_N = list(N.columns)
UTh = pd.read_csv(f"{OUT}/units_hyper.csv"); GRP = pd.read_csv(f"{OUT}/groups_hyper_c8_u9_g4.csv")
UI = UTh.set_index("unit"); gof = dict(zip(GRP.unit, GRP.group))
gmem = GRP.groupby("group").unit.apply(list).to_dict()

# ---- A: start positions ------------------------------------------------------------
z = zipfile.ZipFile(CYS_FILE); view = z.read([n for n in z.namelist() if "/views/" in n][0]).decode()
pos = {}
for m in re.finditer(r'<node id="\d+" label="(S1_M\d+)"[^>]*>\s*<graphics[^>]*?y="([-\d.]+)" x="([-\d.]+)"', view):
    pos[m.group(1)] = (float(m.group(3)), float(m.group(2)))
n_lab = len(set(re.findall(r'<node id="\d+" label="(S1_M\d+)"', view)))   # the original .cys view holds 262 module nodes
if len(pos) == 0 or len(pos) != n_lab:   # a re-saved .cys may use another XML attribute order -> fail instead of silent (0,0) coordinates
    raise SystemExit(f"{len(pos)} of {n_lab} module coordinates read from {CYS_FILE}: the .cys view format is not the expected one")
print("module coordinates read from .cys:", len(pos))
allx = np.array(list(pos.values()))
E11 = pd.read_csv(f"{OUT}/work/fig5_edges_u11.csv")
ED = E11.rename(columns={"Node1_name": "A", "Node2_name": "B"})
nodes = sorted(set(ED.A) | set(ED.B) | set(GRP.unit))
P = {}
for u in nodes:
    if node_id(u) in pos: P[u] = np.array(pos[node_id(u)])
for parent, d in UTh[UTh.unit.str.contains("_S")].groupby("parent"):
    c = np.array(pos.get(node_id(parent), (np.nan, np.nan))); subs = [u for u in d.unit if u in nodes]; k = len(subs)
    R = 40 + 12 * k
    for j, u in enumerate(subs): P[u] = c + R * np.array([np.cos(2 * np.pi * j / k), np.sin(2 * np.pi * j / k)])
for g, mem in gmem.items():
    have = [u for u in mem if u in P and not np.isnan(P[u]).any()]
    med = np.median([P[u] for u in have], axis=0) if have else None
    if med is None: continue
    far = [u for u in mem if (u not in P) or np.isnan(P[u]).any() or np.linalg.norm(P[u] - med) > 250]
    for j, u in enumerate(far):
        ang = 2 * np.pi * j / max(len(far), 1); P[u] = med + (70 + 10 * len(far)) * np.array([np.cos(ang), np.sin(ang)])
nb = defaultdict(list)
for a, b in zip(ED.A, ED.B): nb[a].append(b); nb[b].append(a)
miss = [u for u in nodes if u not in P or np.isnan(P[u]).any()]
for it in range(3):
    for u in list(miss):
        q = [P[v] for v in nb[u] if v in P and not np.isnan(P[v]).any()]
        if q: P[u] = np.mean(q, axis=0) + np.random.default_rng(len(u)).normal(0, 60, 2); miss.remove(u)
x0, y1 = allx[:, 0].min(), allx[:, 1].max()
for j, u in enumerate(miss): P[u] = np.array([x0 + 90 * (j % 25), y1 + 150 + 90 * (j // 25)])
names_ = list(P); X = np.array([P[u] for u in names_]); rad = np.array([np.interp(UI.n[u], [0, 39.3, 200], [22.6, 90.2, 100]) / 2 + 6 for u in names_])
for it in range(300):
    D = X[:, None, :] - X[None, :, :]; dist = np.linalg.norm(D, axis=2) + 1e-9; need = rad[:, None] + rad[None, :]
    ov = np.clip(need - dist, 0, None); np.fill_diagonal(ov, 0)
    if ov.max() < 0.5: break
    X += 0.5 * ((D / dist[..., None]) * ov[..., None]).sum(1)
P = {u: X[i] for i, u in enumerate(names_)}

# ---- B: group-internal circles, groups pushed apart ---------------------------------
def internal(mem):
    r = np.array([nsize(UI.n[u]) / 2 for u in mem]); k = len(mem)
    if k == 1: return np.zeros((1, 2)), r[0]
    if k == 2: off = np.array([[-(r[0] + 4), 0], [r[1] + 4, 0]]); return off, max(r) + r.sum() / 2 + 4
    R = max((2 * r.max() + 8) / (2 * np.sin(np.pi / k)), r.sum() * 1.1 / np.pi)
    off = np.array([[R * np.cos(2 * np.pi * j / k), R * np.sin(2 * np.pi * j / k)] for j in range(k)]); return off, R + r.max()
grp_of_node = {u: gof[u] for u in nodes if isinstance(gof.get(u), str)}
sup = [list(mem) for g, mem in gmem.items()] + [[u] for u in nodes if u not in grp_of_node]
OFF, RAD, C0 = [], [], []
for mem in sup:
    o, rr = internal(mem); OFF.append(o); RAD.append(rr + 18); C0.append(np.median([P[u] for u in mem if u in P], axis=0))
C0 = np.array(C0); C = C0.copy(); RAD = np.array(RAD)
for it in range(2000):
    D = C[:, None, :] - C[None, :, :]; dist = np.linalg.norm(D, axis=2) + 1e-9; ov = np.clip(RAD[:, None] + RAD[None, :] - dist, 0, None); np.fill_diagonal(ov, 0)
    if ov.max() < 0.5: break
    C += 0.5 * ((D / dist[..., None]) * ov[..., None]).sum(1) + 0.01 * (C0 - C)
P2 = {}
for mem, o, c in zip(sup, OFF, C):
    if len(mem) > 2:
        ang = [np.arctan2(*(P[u] - np.mean([P[v] for v in mem], axis=0))[::-1]) for u in mem]; mem = [mem[i] for i in np.argsort(ang)]
    for u, oo in zip(mem, o): P2[u] = c + oo

# ---- C: u = 9 edge set, new nodes, re-pack -----------------------------------------
ET_ = pd.read_csv(f"{OUT}/Fig5_new_edges.txt", sep="\t")
ED = ET_.rename(columns={"Node1_name": "A", "Node2_name": "B"})
nodes = sorted(set(ED.A) | set(ED.B) | set(GRP.unit))
P = {u: np.array(P2[u]) for u in nodes if u in P2}
nb = defaultdict(list)
for a, b in zip(ED.A, ED.B): nb[a].append(b); nb[b].append(a)
miss = [u for u in nodes if u not in P]
for it in range(4):
    for u in list(miss):
        q = [P[v] for v in nb[u] if v in P]
        if q: P[u] = np.mean(q, axis=0) + np.random.default_rng(len(u)).normal(0, 60, 2); miss.remove(u)
allP = np.array(list(P.values()))
for j, u in enumerate(miss): P[u] = np.array([allP[:, 0].min() + 90 * (j % 25), allP[:, 1].max() + 150 + 90 * (j // 25)])
sup = [list(m) for m in gmem.values()] + [[u] for u in nodes if u not in gof]
OFF, RAD, C0 = [], [], []
for mem in sup:
    o, rr = internal(mem); OFF.append(o); RAD.append(rr + 18); C0.append(np.median([P[u] for u in mem], axis=0))
C0 = np.array(C0); C = C0.copy(); RAD = np.array(RAD)
for it in range(3000):
    D_ = C[:, None, :] - C[None, :, :]; dist = np.linalg.norm(D_, axis=2) + 1e-9; ov = np.clip(RAD[:, None] + RAD[None, :] - dist, 0, None); np.fill_diagonal(ov, 0)
    if ov.max() < 0.5: break
    C += 0.5 * ((D_ / dist[..., None]) * ov[..., None]).sum(1) + 0.01 * (C0 - C)
for it in range(6000):
    D_ = C[:, None, :] - C[None, :, :]; dist = np.linalg.norm(D_, axis=2) + 1e-6; ov = np.clip(RAD[:, None] + RAD[None, :] - dist, 0, None); np.fill_diagonal(ov, 0)
    if ov.max() < 0.5: break
    C += 0.5 * ((D_ / dist[..., None]) * ov[..., None]).sum(1) + 0.002 * (C0 - C)
P3 = {}
for mem, o, c in zip(sup, OFF, C):
    if len(mem) > 2:
        cen = np.mean([P[v] for v in mem], axis=0); ang = [np.arctan2(*(P[u] - cen)[::-1]) for u in mem]; mem = [mem[i] for i in np.argsort(ang)]
    for u, oo in zip(mem, o): P3[u] = c + oo
gname = {g: f"Group_{g[1:]}" for g in gmem}
rows = []
for u in nodes:
    r = UI.loc[u]; parent = r.parent; prow = NN.loc[parent].to_dict()
    if u == parent: d = prow.copy()
    else:
        k, j = re.match(r"Module_(\d+)_S(\d+)", u).groups(); d = {c: np.nan for c in cols_N}
        for c in ["Module_color_mapping", "Region", "SubRegion", "Region_color", "SubRegion_color", "Function_color"]: d[c] = prow[c]
        d["Node_Id"] = f"{k}.{j}"
    d.update(Node=node_id(u), Node_name=u, Size=int(r.n), Group=gname[gof[u]] if u in gof else f"Single_{node_id(u)}",
             Parent_module=parent, Is_submodule=u != parent, Region_inherited_from_parent=u != parent,
             x=round(P3[u][0], 1), y=round(P3[u][1], 1))
    rows.append(d)
NT = pd.DataFrame(rows)[cols_N + ["Parent_module", "Is_submodule", "Region_inherited_from_parent", "x", "y"]]
NT["Node_Id"] = NT.Node_Id.astype(str)
NT["Module_color_hex"] = NT.Module_color_mapping.map(lambda c: to_hex(c).upper())
NT.to_csv(f"{OUT}/work/fig5_nodes_stageC.txt", sep="\t", index=False)   # intermediate node table after layout step C

# ---- D: ID format, integer columns, helper columns -----------------------------------
NT.loc[NT.Is_submodule, "Node_Id"] = NT.loc[NT.Is_submodule, "Node_Id"].str.replace(".", "-", regex=False)
for c in ["Size", "Core_gene_num", "None_core_gene_num", "K12_gene", "Other_genes"]:
    NT[c] = pd.to_numeric(NT[c], errors="coerce").round().astype("Int64")
NT["y_flip"] = -NT.y
NT["Group_box"] = NT.Group.where(NT.Group.str.startswith("Group_"), "")
NT["Group_box"] = NT.Group_box.replace("", np.nan)        # as after the file round trip in the original analysis

# ---- E/F: supernode layout -----------------------------------------------------------
NT["sn"] = np.where(NT.Group.str.startswith("Group_"), NT.Group, NT.Node)
rad_node = NT.Size.astype(float).map(nsize) / 2
sn_info = {}
for s, d in NT.groupby("sn"):
    c = np.array([d.x.mean(), d.y.mean()]); off = d[["x", "y"]].values.astype(float) - c
    R = float((np.linalg.norm(off, axis=1) + rad_node[d.index].values).max()) + 20
    sn_info[s] = dict(nodes=d.Node.tolist(), off=off, R=R)
sn_of = dict(zip(NT.Node, NT.sn))
W = collections.Counter()
for a, b, w in zip(ET_.Node1, ET_.Node2, ET_.Edge_weight):
    A, B = sn_of[a], sn_of[b]
    if A != B: W[tuple(sorted((A, B)))] += w
G = nx.Graph(); G.add_nodes_from(sn_info)
for (A, B), w in W.items(): G.add_edge(A, B, weight=w)
iso = [s for s in G if G.degree(s) == 0]; con = [s for s in G if G.degree(s) > 0]
comps = sorted(nx.connected_components(G.subgraph(con)), key=len, reverse=True)
def members(cset):                         # <- the only deliberate change, see header
    return list(cset) if ORDER == "set" else [s for s in G if s in cset]
Wc = {k: v for k, v in W.items()}
Rd = {s: v["R"] for s, v in sn_info.items()}

def force_layout(nodes, edges, R, iters=3000, seed=1, gap=25, krep=2000, kgrav=0.002):
    idx = {s: i for i, s in enumerate(nodes)}; n = len(nodes); Rv = np.array([R[s] for s in nodes])
    Gs = nx.Graph(); Gs.add_nodes_from(nodes); Gs.add_weighted_edges_from([(a, b, np.log1p(w / 18)) for (a, b), w in edges.items()])
    p0 = nx.spring_layout(Gs, weight="weight", seed=seed, iterations=200)
    scale = np.sqrt((np.pi * Rv ** 2).sum()) * 0.9
    P = np.array([p0[s] for s in nodes]) * scale
    E = np.array([(idx[a], idx[b]) for (a, b) in edges]); s = np.array([np.log1p(w / 18) for w in edges.values()])
    L = Rv[E[:, 0]] + Rv[E[:, 1]] + gap
    for it in range(iters):
        t = 1 - it / iters
        F = np.zeros_like(P)
        D = P[E[:, 1]] - P[E[:, 0]]; d = np.linalg.norm(D, axis=1) + 1e-6; f = (0.02 * s * (d - L))[:, None] * D / d[:, None]
        np.add.at(F, E[:, 0], f); np.add.at(F, E[:, 1], -f)
        DD = P[:, None, :] - P[None, :, :]; dd = np.linalg.norm(DD, axis=2) + 1e-6
        rep = (krep * (Rv[:, None] * Rv[None, :]) / dd ** 2); np.fill_diagonal(rep, 0); F += (rep[..., None] * DD / dd[..., None]).sum(1) * 0.01
        F += -kgrav * P
        P += np.clip(F, -30 * t - 1, 30 * t + 1)
        ov = np.clip(Rv[:, None] + Rv[None, :] + 8 - dd, 0, None); np.fill_diagonal(ov, 0)
        P += 0.5 * ((DD / dd[..., None]) * ov[..., None]).sum(1)
    for it in range(2000):
        DD = P[:, None, :] - P[None, :, :]; dd = np.linalg.norm(DD, axis=2) + 1e-6; ov = np.clip(Rv[:, None] + Rv[None, :] + 8 - dd, 0, None); np.fill_diagonal(ov, 0)
        if ov.max() < 0.5: break
        P += 0.5 * ((DD / dd[..., None]) * ov[..., None]).sum(1)
    return {s_: P[i] for i, s_ in enumerate(nodes)}, ov.max()

def maj(vals):
    v = [x for x in vals if isinstance(x, str)]
    return collections.Counter(v).most_common(1)[0][0] if v else "NA"
reg = {s: maj(NT[NT.sn == s].Region) for s in sn_info}; sub = {s: maj(NT[NT.sn == s].SubRegion) for s in sn_info}

# E: intermediate ring layout (sets the rounded coordinates the final offsets are taken from)
main = members(comps[0]); small = [members(c) for c in comps[1:]]
Pm, _ = force_layout(main, {k: v for k, v in Wc.items() if k[0] in comps[0]}, Rd)
cm = np.mean(list(Pm.values()), axis=0); Pm = {s: p - cm for s, p in Pm.items()}
Rmain = max(np.linalg.norm(p) + Rd[s] for s, p in Pm.items())
blocks = []
for c in small:
    if len(c) == 1: loc = {c[0]: np.zeros(2)}
    else:
        loc, _ = force_layout(c, {k: v for k, v in Wc.items() if k[0] in c}, Rd, iters=800); m = np.mean(list(loc.values()), axis=0); loc = {s: p - m for s, p in loc.items()}
    R = max(np.linalg.norm(p) + Rd[s] for s, p in loc.items())
    key = collections.Counter(reg[s] for s in c).most_common(1)[0][0]
    blocks.append((c, loc, R, key, collections.Counter(sub[s] for s in c).most_common(1)[0][0]))
def ring_place(items, r_in, gap=30):
    items = sorted(items, key=lambda t: t[2]); need = sum(2 * t[1] + gap for t in items)
    r = max(r_in + max(t[1] for t in items), need / (2 * np.pi)); out = {}
    tot = sum(2 * t[1] + gap for t in items); ang = -np.pi / 2
    for loc, R, _ in items:
        step = 2 * np.pi * (2 * R + gap) / tot; ang += step / 2; c = r * np.array([np.cos(ang), np.sin(ang)])
        for s, p in loc.items(): out[s] = c + p
        ang += step / 2
    return out, r + max(t[1] for t in items)
P1, r1 = ring_place([(b[1], b[2], (b[3] == "NA", b[3], b[4])) for b in blocks], Rmain + 30, gap=25)
P2_, r2 = ring_place([({s: np.zeros(2)}, Rd[s], (reg[s] == "NA", reg[s], sub[s])) for s in iso], r1 + 30, gap=20)
Pfin = {**Pm, **P1, **P2_}
XY = pd.DataFrame([(nname, *(Pfin[s] + o)) for s, v in sn_info.items() for nname, o in zip(v["nodes"], v["off"])], columns=["Node", "x", "y"]).set_index("Node")
NT["x"] = NT.Node.map(XY.x).round(1); NT["y"] = NT.Node.map(XY.y).round(1); NT["y_flip"] = -NT.y

# F: offsets from the current coordinates, scaled to avoid overlap inside a supernode
PAD_NODE = 6
NT["sn"] = np.where(NT.Group.str.startswith("Group_"), NT.Group, NT.Node)
rad_node = NT.Size.astype(float).map(nsize) / 2
sn_info = {}
for s, d in NT.groupby("sn"):
    c = np.array([d.x.mean(), d.y.mean()]); off = d[["x", "y"]].values.astype(float) - c
    rr = rad_node[d.index].values
    if len(d) > 1:
        Dm = np.linalg.norm(off[:, None] - off[None], axis=2); np.fill_diagonal(Dm, 1e9)
        need = ((rr[:, None] + rr[None, :] + PAD_NODE) / Dm).max()
        if need > 1: off = off * need
    R = float((np.linalg.norm(off, axis=1) + rr).max()) + (12 if len(d) > 1 else 4)
    sn_info[s] = dict(nodes=d.Node.tolist(), off=off, R=R)
Rd = {s: v["R"] for s, v in sn_info.items()}
def bbox(loc):
    return (min(p[0] - Rd[s] for s, p in loc.items()), max(p[0] + Rd[s] for s, p in loc.items()),
            min(p[1] - Rd[s] for s, p in loc.items()), max(p[1] + Rd[s] for s, p in loc.items()))
# small components and isolated supernodes (left column)
others = []
for c in small:
    if len(c) == 1: loc = {c[0]: np.zeros(2)}
    else:
        loc, _ = force_layout(c, {k: v for k, v in Wc.items() if k[0] in c}, Rd, iters=1500, gap=8, krep=300, kgrav=0.03)
        m = np.mean(list(loc.values()), axis=0); loc = {s: p - m for s, p in loc.items()}
    others.append((loc, collections.Counter(reg[s] for s in c).most_common(1)[0][0], collections.Counter(sub[s] for s in c).most_common(1)[0][0]))
for s in iso: others.append(({s: np.zeros(2)}, reg[s], sub[s]))
others = sorted(others, key=lambda t: (t[1] == "NA", t[1], -(bbox(t[0])[3] - bbox(t[0])[2])))
area = sum((b[1] - b[0]) * (b[3] - b[2]) for b in (bbox(o[0]) for o in others))
# [2882/2892] main component: force layout, then pull in dangling leaves
Gm = G.subgraph(main); E_main = {k: v for k, v in Wc.items() if k[0] in comps[0]}
def relocate_leaves(Pm, gap=10):
    P = {s: p.copy() for s, p in Pm.items()}; cen = np.mean(list(P.values()), axis=0)
    leaves = [s for s in main if Gm.degree(s) == 1]
    for s in sorted(leaves, key=lambda s: -Rd[s]):
        nb_ = next(iter(Gm[s])); d0 = np.linalg.norm(P[s] - P[nb_]) - Rd[s] - Rd[nb_]
        if d0 < 80: continue
        best = None
        for rr in np.arange(Rd[s] + Rd[nb_] + gap, Rd[s] + Rd[nb_] + 400, 15):
            for a in np.linspace(0, 2 * np.pi, 72, endpoint=False):
                q = P[nb_] + rr * np.array([np.cos(a), np.sin(a)])
                if all(np.linalg.norm(q - P[t]) >= Rd[s] + Rd[t] + 8 for t in P if t != s):
                    sc = np.linalg.norm(q - cen)
                    if best is None or sc < best[0]: best = (sc, q)
            if best is not None: break
        if best is not None: P[s] = best[1]
    return P
base, _ = force_layout(main, E_main, Rd, gap=12, krep=800, kgrav=0.006); base = relocate_leaves(base)
# anisotropic compaction + overlap clean-up
def compact(P0, edges, R, steps=400, pull=0.02, pad=6, aniso=(1.0, 1.0)):
    names = list(P0); idx = {s: i for i, s in enumerate(names)}; P = np.array([P0[s] for s in names]); Rv = np.array([R[s] for s in names])
    E = np.array([(idx[a], idx[b]) for (a, b) in edges if a in idx and b in idx])
    sw = np.array([np.log1p(edges[(names[a], names[b])] / 18) if (names[a], names[b]) in edges else 1 for a, b in E])
    for it in range(steps):
        c = P.mean(0); P += pull * (c - P) * np.array(aniso)
        D = P[E[:, 1]] - P[E[:, 0]]; d = np.linalg.norm(D, axis=1) + 1e-6; L = Rv[E[:, 0]] + Rv[E[:, 1]] + pad
        f = (0.01 * sw * np.clip(d - L, 0, None))[:, None] * D / d[:, None]; F = np.zeros_like(P); np.add.at(F, E[:, 0], f); np.add.at(F, E[:, 1], -f); P += F
        for _ in range(20):
            DD = P[:, None, :] - P[None, :, :]; dd = np.linalg.norm(DD, axis=2) + 1e-6; ov = np.clip(Rv[:, None] + Rv[None, :] + pad - dd, 0, None); np.fill_diagonal(ov, 0)
            if ov.max() < 0.3: break
            P += 0.5 * ((DD / dd[..., None]) * ov[..., None]).sum(1)
    return {s: P[i] for i, s in enumerate(names)}, ov.max()
def final_clean(P0, R, pad=6):
    names = list(P0); P = np.array([P0[s] for s in names]); Rv = np.array([R[s] for s in names])
    for _ in range(3000):
        DD = P[:, None, :] - P[None, :, :]; dd = np.linalg.norm(DD, axis=2) + 1e-6; ov = np.clip(Rv[:, None] + Rv[None, :] + pad - dd, 0, None); np.fill_diagonal(ov, 0)
        if ov.max() < 0.05: break
        P += 0.5 * ((DD / dd[..., None]) * ov[..., None]).sum(1)
    return {s: P[i] for i, s in enumerate(names)}
Pm, _ = compact(base, E_main, Rd, steps=150, pull=0.01, aniso=(0.7, 1.5)); Pm = final_clean(Pm, Rd)
cm = np.mean(list(Pm.values()), axis=0); Pm = {s: p - cm for s, p in Pm.items()}
# rectangle (group-box) overlap removal, then shelf packing of the left column
NTs = NT.set_index("Node"); ext = {}
for s, v in sn_info.items():
    rr = np.array([nsize(NTs.Size[n]) / 2 for n in v["nodes"]]); o = v["off"]; padb = 8 if len(v["nodes"]) > 1 else 2
    ext[s] = ((o[:, 0] - rr).min() - padb, (o[:, 0] + rr).max() + padb, (o[:, 1] - rr).min() - padb, (o[:, 1] + rr).max() + padb)
def aabb_clean(P0, gap=6, iters=4000):
    names = list(P0); P = np.array([P0[s] for s in names]); ex = np.array([ext[s] for s in names])
    for it in range(iters):
        x0 = P[:, 0] + ex[:, 0]; x1 = P[:, 0] + ex[:, 1]; y0 = P[:, 1] + ex[:, 2]; y1 = P[:, 1] + ex[:, 3]
        ox = np.minimum(x1[:, None], x1[None, :]) - np.maximum(x0[:, None], x0[None, :]) + gap
        oy = np.minimum(y1[:, None], y1[None, :]) - np.maximum(y0[:, None], y0[None, :]) + gap
        ov = (ox > 0) & (oy > 0); np.fill_diagonal(ov, False)
        if not ov.any(): break
        i, j = np.where(np.triu(ov))
        for a, b in zip(i, j):
            if ox[a, b] < oy[a, b]:
                d = np.sign((P[b, 0] + (ex[b, 0] + ex[b, 1]) / 2) - (P[a, 0] + (ex[a, 0] + ex[a, 1]) / 2)) or 1; P[a, 0] -= d * ox[a, b] / 2; P[b, 0] += d * ox[a, b] / 2
            else:
                d = np.sign((P[b, 1] + (ex[b, 2] + ex[b, 3]) / 2) - (P[a, 1] + (ex[a, 2] + ex[a, 3]) / 2)) or 1; P[a, 1] -= d * oy[a, b] / 2; P[b, 1] += d * oy[a, b] / 2
    return {s: P[k] for k, s in enumerate(names)}, it
Pm2, _ = aabb_clean(Pm)
xs = [Pm2[s][0] + ext[s][0] for s in Pm2] + [Pm2[s][0] + ext[s][1] for s in Pm2]; ys = [Pm2[s][1] + ext[s][2] for s in Pm2] + [Pm2[s][1] + ext[s][3] for s in Pm2]
mx0, mx1, my0, my1 = min(xs), max(xs), min(ys), max(ys); H = my1 - my0
def pack(others, H, GAPB=12):
    best = None
    for fac in np.linspace(0.6, 3, 120):
        Wl = max(area / H * fac, max(bbox(o[0])[1] - bbox(o[0])[0] for o in others)); x = y = rowh = 0
        for loc, _, _ in others:
            x0, x1, y0, y1 = bbox(loc); w, h = x1 - x0, y1 - y0
            if x + w > Wl and x > 0: x = 0; y += rowh + GAPB; rowh = 0
            x += w + GAPB; rowh = max(rowh, h)
        if y + rowh <= H and (best is None or Wl < best): best = Wl
    return best
GAPB = 12; Wleft = pack(others, H); x = y = rowh = 0; place = {}
for loc, rg, sr in others:
    x0, x1, y0, y1 = bbox(loc); w, h = x1 - x0, y1 - y0
    if x + w > Wleft and x > 0: x = 0; y += rowh + GAPB; rowh = 0
    ox_ = mx0 - GAPB * 2 - Wleft + x - x0; oy_ = my0 + y - y0
    for s, p in loc.items(): place[s] = p + np.array([ox_, oy_])
    x += w + GAPB; rowh = max(rowh, h)
Pfin = {**Pm2, **place}
XY = pd.DataFrame([(nname, *(Pfin[s] + o)) for s, v in sn_info.items() for nname, o in zip(v["nodes"], v["off"])], columns=["Node", "x", "y"]).set_index("Node")
NT["x"] = NT.Node.map(XY.x).round(1); NT["y"] = NT.Node.map(XY.y).round(1); NT["y_flip"] = -NT.y

# ---- G: Node_Id "k-j" -> "k_j" ------------------------------------------------------
NT["Node_Id"] = NT.Node_Id.str.replace(r"^(\d+)-(\d+)$", r"\1_\2", regex=True)
NT = NT.drop(columns=["sn"])
X = NT[["x", "y"]].values; r = NT.Size.astype(float).map(nsize).values / 2
Dm = np.linalg.norm(X[:, None] - X[None], axis=2); np.fill_diagonal(Dm, 1e9)
NT.to_csv(f"{OUT}/work/fig5_nodes_layout.txt", sep="\t", index=False)
print(f"order={ORDER} | nodes {len(NT)} | supernodes {len(sn_info)}: main component {len(main)}, small components {len(small)}, isolated {len(iso)}"
      f" | node overlaps {int((Dm < (r[:, None] + r[None, :])).sum() // 2)} | canvas {NT.x.max() - NT.x.min():.0f} x {NT.y.max() - NT.y.min():.0f}")
