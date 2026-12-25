"""Exact solution of the race with element-specific telegraph rate noise (Proposition 9, Fig. 4a).

Three elements with intensities I = (0.2, 0.3, 0.5) have capture rates kbar*(1 + s*sigma_a(t)), where the
sigma_a = +-1 are independent telegraph processes with flip rate nu, so that the correlation time is
tau_c = 1/(2 nu). The capture probabilities follow from a linear system on the 2^3 noise states.
The script prints them for a few values of kbar*tau_c and writes the curve u(kbar*tau_c) plotted in Fig. 4(a).

Usage:  python3 python/telegraph_exact.py [--out DIR]     (writes DIR/telegraph_curve.txt; default output/)
"""
import argparse, itertools
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
I = np.array([0.2, 0.3, 0.5]); s = 0.5; kbar = 1.0
states = list(itertools.product([-1, 1], repeat=3))
idx = {st: i for i, st in enumerate(states)}

def exact(nu):
    """Capture probabilities for flip rate nu, averaged over the stationary initial noise state."""
    n = len(states); P = np.zeros(3)
    for a in range(3):
        A = np.zeros((n, n)); b = np.zeros(n)
        for st in states:
            i = idx[st]; r = kbar * (1 + s * np.array(st)) * I
            A[i, i] = r.sum() + 3 * nu; b[i] = r[a]
            for e in range(3):
                st2 = list(st); st2[e] = -st2[e]; A[i, idx[tuple(st2)]] -= nu
        x = np.linalg.solve(A, b); P[a] = x.mean()
    return P

Q = (I ** 2).sum(); g = s * s * I * (Q - I)
def uest(P):
    """Least-squares estimate of u in Pr(K=a) = I_a [1 + s^2 u (Q - I_a)], Eq. (36)."""
    return ((P - I) * g).sum() / (g * g).sum()

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=str(ROOT / "output"), help="output folder (default: output/)")
    args = ap.parse_args()
    for kt in [0.03, 0.1, 0.3, 1, 3, 10, 1e6]:
        nu = 1 / (2 * kt); P = exact(nu); print(kt, P.round(4), round(uest(P), 3))
    curve = np.array([[kt, uest(exact(1 / (2 * kt)))] for kt in np.logspace(-2, 2.3, 60)])
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    np.savetxt(out / "telegraph_curve.txt", curve, fmt="%.10e", header="kbar*tau_c   u (exact, Markov chain)")
    print("wrote", out / "telegraph_curve.txt")
