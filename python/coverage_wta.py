"""Coverage test (local vs uncaptured-charge gate) and winner-take-all replicator dynamics.

Coverage: a single quantum is split equally between Alice's and Bob's detectors. Each detector has M dose--deficit
elements (unit-exponential deficits, the detector's stationary microstates) and absorbs 98% of its incident half,
at a constant rate, over an interval of T steps. Element a has dose D_a(t) = int h_a, with
  local gate:       h_a = lam * ndot_a,          lam fixed so that a full beam is detected with probability 0.98;
  normalized gate:  h_a = ndot_a / (1 - n_tot),  n_tot the charge absorbed by all detectors.
The first element whose dose reaches its deficit captures the quantum. Quantum mechanics: P_A = 0.49 always.

Sec. VIII and IX G, Table X, and the winner-take-all flow of Theorem 7, Eq. (40).
Usage:  python3 python/coverage_wta.py [--runs N] [--wta-runs N] [--wta-steps S]
"""
import argparse
import numpy as np

def coverage(config, gate, N=200000, M=16, T=2000, seed=1):
    rng = np.random.default_rng(seed)
    dt = 1.0; tgrid = np.arange(-T, 2 * T + 1) * dt
    c = -np.log(0.02) / T                                      # absorption rate: 98% of incident half in T steps
    def absorbed(t0, present):
        if not present: return np.zeros_like(tgrid)
        s = np.clip(tgrid - t0, 0, T); return 0.5 * (1 - np.exp(-c * s))
    tA = 0
    tB = {"simultaneous": 0, "absent": 0, "earlier": -T, "later": T}[config]
    nA = absorbed(tA, True); nB = absorbed(tB, config != "absent")
    ntot = nA + nB
    dnA, dnB = np.gradient(nA, dt), np.gradient(nB, dt)
    if gate == "local":
        lam = np.log(50) / 0.98
        hA, hB = lam * dnA, lam * dnB
    else:
        hA, hB = dnA / (1 - ntot), dnB / (1 - ntot)
    # cumulative dose per element (detector dose shared equally among its M elements)
    DA = np.concatenate([[0], np.cumsum(0.5 * (hA[1:] + hA[:-1]) * dt)]) / M
    DB = np.concatenate([[0], np.cumsum(0.5 * (hB[1:] + hB[:-1]) * dt)]) / M
    delta = rng.exponential(size=(N, 2 * M))
    def cap_time(D, dl):
        idx = np.searchsorted(D, dl)                           # first grid point with dose >= deficit
        t = np.where(idx < len(D), tgrid[np.minimum(idx, len(D) - 1)], np.inf)
        return t
    tAel = cap_time(DA, delta[:, :M]).min(axis=1)
    tBel = cap_time(DB, delta[:, M:]).min(axis=1) if config != "absent" else np.full(N, np.inf)
    alice = (tAel < tBel) & np.isfinite(tAel)
    return alice.mean(), np.sqrt(alice.mean() * (1 - alice.mean()) / N)

def wta(N=100000, steps=4000, seed=2):
    rng = np.random.default_rng(seed)
    I = np.array([1, 0.5, 0.25, 0.125]); c0 = I / I.sum()
    theta = rng.exponential(size=(N, 4))
    logc = np.log(np.tile(c0, (N, 1)))
    for _ in range(steps):
        c = np.exp(logc); rho = c / theta; rbar = (c * rho).sum(axis=1, keepdims=True)
        dtau = 0.2 / rho.max(axis=1, keepdims=True)
        logc = logc + dtau * (rho - rbar)
        logc -= np.log(np.exp(logc).sum(axis=1, keepdims=True))   # stay on the simplex (charge conservation)
    c = np.exp(logc)
    winner = c.argmax(axis=1); pred = (c0 / theta).argmax(axis=1)
    return (winner == pred).mean(), c.max(axis=1).min(), np.bincount(winner, minlength=4) / N, I / I.sum()

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Coverage test and winner-take-all flow")
    ap.add_argument("--runs", type=int, default=200000, help="runs per coverage configuration (default 200000)")
    ap.add_argument("--wta-runs", type=int, default=100000, help="threshold sets for the flow (default 100000)")
    ap.add_argument("--wta-steps", type=int, default=4000, help="integration steps of the flow (default 4000)")
    args = ap.parse_args()
    for cfg in ["simultaneous", "absent", "earlier", "later"]:
        pl, sl = coverage(cfg, "local", N=args.runs); pn, sn = coverage(cfg, "normalized", N=args.runs)
        print(f"{cfg:13s}  local P_A = {pl:.4f} +- {sl:.4f}   normalized P_A = {pn:.4f} +- {sn:.4f}")
    lam = np.log(50) / 0.98
    print("analytic local: simultaneous %.4f absent %.4f earlier %.4f later %.4f" %
          (0.5 * (1 - np.exp(-lam * 0.98)), 1 - np.exp(-lam * 0.49), np.exp(-lam * 0.49) * (1 - np.exp(-lam * 0.49)), 1 - np.exp(-lam * 0.49)))
    agree, cmin, freq, born = wta(N=args.wta_runs, steps=args.wta_steps)
    print("winner-take-all: winner = argmax c(0)/theta in %.6f of runs; min final max-fraction %.8f" % (agree, cmin))
    print("  frequencies", np.round(freq, 4), " Born", np.round(born, 4))
