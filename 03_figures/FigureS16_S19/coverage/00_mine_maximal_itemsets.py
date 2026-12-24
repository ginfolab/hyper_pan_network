"""Maximal itemsets (at least two genes) of the AP clusters at support U.  usage: python 00_mine_maximal_itemsets.py [U,U,...]
Input: ../../../05_data/AP_info_all_0.5.txt (columns batch_cluster, ID). Output: work/maximal_U<U>.csv (Itemsets, Universality)."""
import sys, pandas as pd, fim
from pathlib import Path
H = Path(__file__).resolve().parent; (H / "work").mkdir(exist_ok=True)
US = [int(u) for u in sys.argv[1].split(",")] if len(sys.argv) > 1 else [5, 6, 7, 8, 9, 10, 11, 12, 15, 20, 25, 30, 35, 40, 45, 50]
ap = pd.read_csv(H / "../../../05_data/AP_info_all_0.5.txt", sep="\t"); clusters = [list(d.ID) for _, d in ap.groupby("batch_cluster")]
for U in US:
    r = fim.fpgrowth(clusters, target="m", supp=-U, zmin=2, report="a"); print(U, len(r), flush=True)
    pd.DataFrame({"Itemsets": [",".join(sorted(x[0])) for x in r], "Universality": [x[1] for x in r]}).to_csv(H / f"work/maximal_U{U}.csv", index=False)
