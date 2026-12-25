"""Fitted response exponents of the mixing detectors, Table IX.

For each detector the capture ratio obeys P2/P1 = r^(2 beta) with r = |psi_2|/|psi_1|. The exponent is
obtained by weighted least squares of ln(P2/P1) on ln r, with weights from Poisson counts, from
collective_results.txt and boundmode_results.txt. The four-site exponents of Fig. 5(a) are printed by the
foursite program itself (field "alpha").
Usage:  python3 python/fit_exponents.py [--data DIR]     (default: results/)
"""
import argparse, re
from collections import defaultdict
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]

def fit(rows):
    """Weighted fit of ln(n2/n1) = q ln r + c; returns q, se(q), chi^2, degrees of freedom."""
    r = np.array([x[0] for x in rows]); n1 = np.array([x[1] for x in rows], float); n2 = np.array([x[2] for x in rows], float)
    y = np.log(n2 / n1); w = 1 / (1 / n1 + 1 / n2); X = np.log(r)
    A = np.vstack([X, np.ones_like(X)]).T; W = np.diag(w)
    cov = np.linalg.inv(A.T @ W @ A); b = cov @ A.T @ W @ y
    res = y - A @ b
    return b[0], np.sqrt(cov[0, 0]), float(res @ W @ res), len(y) - 2

def report(label, rows):
    q, sq, chi2, dof = fit(rows)
    print(f"{label:48s} beta = {q / 2:.4f} +- {sq / 2:.4f}   chi2/dof = {chi2:.1f}/{dof}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", default=str(ROOT / "results"), help="folder with the raw results (default: results/)")
    data = Path(ap.parse_args().data)

    groups = defaultdict(list)
    for line in open(data / "collective_results.txt"):
        m = re.search(r"forward (\S+) d=(\d) r=([\d.]+) phase=(\d+) N=\d+ \| P1=(\d+) P2=(\d+)", line)
        if m:
            groups[(m.group(1), m.group(2), m.group(4))].append((float(m.group(3)), int(m.group(5)), int(m.group(6))))
    # the bath detector with d = 2 and phase 0 was run with back-action B = 0.5 and B = 3; the runs alternate
    bath = groups.pop(("bath", "2", "0"))
    groups[("bath", "2", "0")] = bath[0::2]; groups[("bath B=3", "2", "0")] = bath[1::2]
    names = [(("bath", "2", "0"), "Collective, chaos through the bath"),
             (("bath B=3", "2", "0"), "  strong back-action"),
             (("bath", "2", "90"), "  relative phase 90 deg"),
             (("bath", "2", "180"), "  relative phase 180 deg"),
             (("em", "2", "0"), "Collective, chaos through shared mode"),
             (("uncoupled", "2", "0"), "Collective, uncoupled channels"),
             (("bath", "1", "0"), "Collective, one-quadrature window (d=1)"),
             (("bath", "4", "0"), "Collective, two-mode window (d=4)"),
             (("near", "2", "0"), "Near-integrable")]
    for key, label in names:
        report(label, groups[key])

    bm = defaultdict(list)
    for line in open(data / "boundmode_results.txt"):
        m = re.search(r"(\S+) decay=([\d.]+) kappa=([\d.e-]+) r=([\d.]+) N=\d+ \| P1=(\d+) P2=(\d+)", line)
        if m and float(m.group(3)) > 0:
            bm[(m.group(1), m.group(2), m.group(3))].append((float(m.group(4)), int(m.group(5)), int(m.group(6))))
    for key, rows in bm.items():
        report(f"Bound mode, {key[0]}, decay={key[1]}, Omega={key[2]}", rows)
