"""Analysis of the stability bound, Proposition 1 and Sec. IX B.

Reads stab_results.txt (cumulative click counts per time step for ten configurations of the cat-map
detector) and prints, for several t1, the tolerance Delta on the clock -ln Pr(T*>t), the bound
6 Delta / Pr(T* <= t1), and the largest observed deviation |Pr(K=1|T*<=t1) - p|.
Usage:  python3 python/analyze_stab.py [--data DIR]     (default: results/)
"""
import argparse, re
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--data", default=str(ROOT / "results"), help="folder with stab_results.txt (default: results/)")
args = ap.parse_args()

txt = (Path(args.data) / "stab_results.txt").read_text().split("== ")[1:]
data = {}
for blk in txt:
    lines = blk.strip().split("\n"); M1, M2 = map(int, lines[0].split())
    N = int(re.search(r"N=(\d+)", lines[1]).group(1))
    arr = np.array([[int(x) for x in l.split()[2:]] for l in lines[2:] if l.startswith("t ")])  # cum, cum1
    data[(M1, M2)] = (N, arr)
p = 0.3
def Imax(c): return max(p / c[0], (1 - p) / c[1])
fine = [c for c in data if Imax(c) <= 0.05]; allc = list(data)
print("fine:", sorted(fine), "I_f=%.3f" % max(Imax(c) for c in fine))
for t1 in (2, 5, 10, 20):
    for name, S in (("fine", fine), ("all", allc)):
        L = {c: -np.log(1 - data[c][1][:t1, 0] / data[c][0]) for c in S}
        D = max(np.max(np.abs(L[a] - L[b])) for a in S for b in S)
        res = []
        for c in S:
            N, arr = data[c]; P = arr[t1 - 1, 0] / N; Pk = arr[t1 - 1, 1] / arr[t1 - 1, 0]
            se = np.sqrt(Pk * (1 - Pk) / arr[t1 - 1, 0])
            res.append((abs(Pk - p), se, 6 * D / P, P, c))
        worst = max(res, key=lambda r: r[0])
        # statistical noise of the clock: sqrt(F/(N(1-F))) at t1 for the configuration with the largest F
        Fmax = max(data[c][1][t1 - 1, 0] / data[c][0] for c in S); noise = np.sqrt(Fmax / (4e5 * (1 - Fmax)))
        print(f"t1={t1:3d} {name:4s} Delta={D:.4f} (stat {noise:.4f})  max|P-p|={worst[0]:.4f}+-{worst[1]:.4f} "
              f"at {worst[4]}  bound 6Delta/P in [{min(r[2] for r in res):.3f},{max(r[2] for r in res):.3f}]  "
              f"P(T<=t1) in [{min(r[3] for r in res):.3f},{max(r[3] for r in res):.3f}]")
