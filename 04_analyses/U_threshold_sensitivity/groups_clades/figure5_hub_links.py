"""Hub-centred domains of Figure 5 in the networks rebuilt at other U thresholds.
For the 17 links between hub modules and their partner groups or modules that the Results name, counts the maximal itemsets (>= 3 genes, U >= 9, as in Figure 5) that contain
genes of both sides, with the units of each network. A unit of a rebuilt network belongs to a module or group when more than half of its genes do.
Also counts, for the six hub modules and all 65 groups, how many hub-group links exist and how many of them are kept.
Usage:  python figure5_hub_links.py <AP_info_all_0.5.txt> <units U15.csv> <groups U15.csv> <units U12.csv> <units U18.csv> [output.csv]
Input:  05_data/AP_info_all_0.5.txt; units_hyper.csv and groups_hyper_c8_u9_g4.csv of 02_units_groups_Figure5; units_hyper.csv written by run_U.sh at U >= 12 and U >= 18.
Needs:  pandas and pyfim (fim)."""
import sys, itertools
from collections import Counter
import pandas as pd, fim
ap = pd.read_csv(sys.argv[1], sep="\t"); clusters = [list(d.ID) for _, d in ap.groupby("batch_cluster")]
def units(path): d = pd.read_csv(path); d["genes"] = d.genes.str.split(";").map(set); return d
ref = units(sys.argv[2]); group_of = pd.read_csv(sys.argv[3]).set_index("unit").group
module = {m: set().union(*d.genes) for m, d in ref.groupby("parent")}; group = {g: set().union(*d.genes) for g, d in ref.groupby(ref.unit.map(group_of))}
LINKS = {"Module_6": ["G1", "G3", "G6", "Module_192"], "Module_32": ["G15", "G27", "G10", "G17"], "Module_307": ["G20", "G8", "G19"],
         "Module_5": ["G30", "Module_145", "Module_76"], "Module_18": ["Module_42", "G16"], "Module_42": ["G16"]}
pairs = [(h, t) for h, ts in LINKS.items() for t in ts]; genes = lambda k: group[k] if k in group else module[k]
def links(table):
    unit_of = {g: u for u, s in zip(table.unit, table.genes) for g in s}
    data = [t for t in ([g for g in c if g in unit_of] for c in clusters) if len(t) >= 3]; n = Counter()
    for items, _ in fim.fpgrowth(data, target="m", supp=-9, zmin=3, report="a"):
        n.update(itertools.combinations(sorted({unit_of[g] for g in items}), 2))
    return n
def between(table, n, a, b):
    A, B = ({u for u, s in zip(table.unit, table.genes) if len(s & x) > 0.5 * len(s)} for x in (genes(a), genes(b)))
    return sum(v for (u, w), v in n.items() if (u in A and w in B) or (w in A and u in B))
named, every = {}, {}
for label, path in (("U >= 15", sys.argv[2]), ("U >= 12", sys.argv[4]), ("U >= 18", sys.argv[5])):
    table = units(path); n = links(table); named[label] = [between(table, n, a, b) for a, b in pairs]
    every[label] = {(h, g) for h in LINKS for g in group if not genes(h) & group[g] and between(table, n, h, g)}
T = pd.DataFrame(named, index=[f"{a} - {b}" for a, b in pairs]); print(T.to_string())
print("named links present:", (T > 0).sum().to_dict(), "of", len(T))
total = sum(not genes(h) & s for h in LINKS for s in group.values())
for label, s in every.items(): print(f"{label}: {len(s)} of {total} possible hub-group pairs linked; {len(s & every['U >= 15'])} of the {len(every['U >= 15'])} links at U >= 15 kept")
if len(sys.argv) > 6: T.to_csv(sys.argv[6])
