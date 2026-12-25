"""Fig. 4: noise in every sector. (a) local rate noise versus correlation time, (b) spreading over M
elements, (c) collapse-type noise with and without the compensating drift.

Data: noise_sector_results.txt (simulations) and telegraph_curve.txt (exact Markov-chain solution, written
by python/telegraph_exact.py). The exact static values in (a) and (b) are computed here.
Usage:  python3 figures/make_fig4_noise.py [--data DIR] [--out DIR]
"""
import argparse, itertools, re
from math import comb
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--data", default=str(ROOT / "results"), help="folder with the raw results (default: results/)")
ap.add_argument("--out", default=str(ROOT / "figures"), help="output folder (default: figures/)")
args = ap.parse_args()
DATA, OUT = Path(args.data), Path(args.out)
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
                     "axes.formatter.use_mathtext": True, "font.size": 9, "axes.unicode_minus": False,
                     "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True})

# ---- simulation results, looked up by run label (the last occurrence of a label is used)
res = {}
for line in open(DATA / "noise_sector_results.txt"):
    m = re.match(r"(.*?)\s+P1=(\S+) P2=(\S+)(?: P3=(\S+))?", line)
    if m:
        res[m.group(1).strip()] = tuple(float(x) for x in m.groups()[1:] if x is not None)
def get(prefix):
    keys = [k for k in res if k.startswith(prefix)]
    assert len(keys) == 1, (prefix, keys)
    return np.array(res[keys[0]])

I = np.array([0.2, 0.3, 0.5]); Q = (I ** 2).sum(); s = 0.5
g = s * s * I * (Q - I)
def uest(P, N=1e6):
    """Least-squares u in Pr(K=a) = I_a[1 + s^2 u (Q - I_a)] and its standard error for N runs."""
    P = np.array(P); d = P - I
    var = (g * g * P * (1 - P)).sum() - 2 * sum(g[i] * g[j] * P[i] * P[j] for i in range(3) for j in range(i + 1, 3))
    return (d * g).sum() / (g * g).sum(), np.sqrt(var / N) / (g * g).sum()

# kbar*tau_c = 1: mean of the two 3e6-run checks (different time steps)
data = {0.03: get("G local s=0.5 kappa*tau_c=0.03"), 0.1: get("C3 local env telegraph"),
        0.3: get("G local s=0.5 kappa*tau_c=0.30"),
        1.0: 0.5 * (get("J local s=0.5 kt=1 dt=0.005") + get("J local s=0.5 kt=1 dt=0.0025")),
        3.0: get("G local s=0.5 kappa*tau_c=3.00"), 10.0: get("G local s=0.5 kappa*tau_c=10.00")}
static = get("C1 local env static (s=0.5)")

# ---- exact static values: rates kbar(1 + s sigma_a) with frozen sigma_a = +-1
def static_three():
    P = np.zeros(3)
    for st in itertools.product([-1, 1], repeat=3):
        r = (1 + s * np.array(st)) * I; P += r / r.sum() / 8
    return P
def static_two(M, p=0.3):
    tot = 0.0
    for k1 in range(M + 1):
        for k2 in range(M + 1):
            R1 = p / M * (k1 * (1 + s) + (M - k1) * (1 - s)); R2 = (1 - p) / M * (k2 * (1 + s) + (M - k2) * (1 - s))
            tot += comb(M, k1) * comb(M, k2) / 4 ** M * R1 / (R1 + R2)
    return tot

fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.35))
# (a) local rate noise versus kbar*tau_c
kt = np.array(sorted(data)); u = [uest(data[k], 6e6 if k == 1.0 else 1e6) for k in kt]
x = np.logspace(-2, 2.3, 200)
cur = np.loadtxt(DATA / "telegraph_curve.txt")
ax[0].plot(cur[:, 0], cur[:, 1], color="k", lw=1, label="exact (Markov chain)")
ax[0].plot(x, x / (1 + x), color="k", lw=0.9, ls="--", label=r"2nd order, $\bar\kappa\tau_c/(1+\bar\kappa\tau_c)$")
ax[0].errorbar(kt, [v[0] for v in u], yerr=[v[1] for v in u], fmt="o", color="C0", ms=4, capsize=1.5, label="simulation")
us, ue = uest(static); ux, _ = uest(static_three())
ax[0].errorbar([150], [us], yerr=[ue], fmt="s", color="C3", ms=4, capsize=1.5, label="static")
ax[0].plot([150], [ux], marker="_", ms=12, color="k", mew=1.2)
ax[0].set_xscale("log"); ax[0].set_xlabel(r"$\bar\kappa\tau_c$"); ax[0].set_ylabel(r"fitted $u$")
ax[0].set_xticks([0.01, 0.1, 1, 10, 150]); ax[0].set_xticklabels(["0.01", "0.1", "1", "10", "static"])
ax[0].set_ylim(-0.15, 1.3); ax[0].legend(fontsize=6.5, frameon=False, loc="upper left")
ax[0].text(0.97, 0.06, "(a)", transform=ax[0].transAxes, ha="right")
# (b) spreading over M elements per channel, static local noise
M = np.array([1, 2, 4, 8, 16])
sim = np.array([get("D1 local static")[0], get("H local static s=0.5, 2 ch x M=2")[0], get("D2 local static")[0],
                get("H local static s=0.5, 2 ch x M=8")[0], get("D3 local static")[0]])
ex = np.array([static_two(m) for m in M])
p = 0.3; xx = np.linspace(0, 1.05, 50)
ax[1].plot(xx, 0.25 * p * (1 - p) * (1 - 2 * p) * xx, color="k", lw=1, label="second order")
ax[1].plot(1 / M, ex - p, "x", color="C2", ms=6, label="exact (static)")
ax[1].errorbar(1 / M, sim - p, yerr=0.0005, fmt="o", color="C0", ms=4, mfc="none", capsize=1.5, label="simulation")
ax[1].set_xlabel(r"$1/M$"); ax[1].set_ylabel(r"$\Pr(K=1)-p_1$"); ax[1].legend(fontsize=6.5, frameon=False, loc="upper left")
ax[1].set_xlim(0, 1.05); ax[1].set_ylim(-0.001, 0.026)
ax[1].text(0.97, 0.06, "(b)", transform=ax[1].transAxes, ha="right")
# (c) collapse-type noise, gamma^2/kbar = 0.1, 0.3, 0.6
g2 = np.array([0.1, 0.3, 0.6])
un = [get("I collapse g^2=0.1 comp=0"), get("F1 collapse noise, uncompensated"), get("I collapse g^2=0.6 comp=0")]
cp = [get("I collapse g^2=0.1 comp=1"), get("F2 collapse noise, compensated"), get("I collapse g^2=0.6 comp=1")]
un1, un3 = np.array([v[0] for v in un]), np.array([v[2] for v in un])
cp1, cp3 = np.array([v[0] for v in cp]), np.array([v[2] for v in cp])
xx = np.linspace(0, 0.65, 50)
ax[2].plot(xx, xx * I[0] * (Q - I[0]), color="C0", lw=0.9, ls="--")
ax[2].plot(xx, xx * I[2] * (Q - I[2]), color="C1", lw=0.9, ls="--")
ax[2].errorbar(g2, un1 - I[0], yerr=0.0006, fmt="o", color="C0", ms=4, capsize=1.5, label=r"$a=1$, uncompensated")
ax[2].errorbar(g2, un3 - I[2], yerr=0.0008, fmt="o", color="C1", ms=4, capsize=1.5, label=r"$a=3$, uncompensated")
ax[2].errorbar(g2, cp1 - I[0], yerr=0.0006, fmt="s", color="C0", ms=4, mfc="none", capsize=1.5, label=r"$a=1$, compensated")
ax[2].errorbar(g2, cp3 - I[2], yerr=0.0008, fmt="s", color="C1", ms=4, mfc="none", capsize=1.5, label=r"$a=3$, compensated")
ax[2].axhline(0, color="0.5", lw=0.6)
ax[2].set_xlabel(r"$\gamma^2/\bar\kappa$"); ax[2].set_ylabel(r"$\Pr(K=a)-I_a$")
ax[2].set_xlim(0, 0.65); ax[2].legend(fontsize=6.2, frameon=False, loc="lower left")
ax[2].text(0.5, 0.92, "(c)", transform=ax[2].transAxes, ha="center")
fig.tight_layout(w_pad=0.8)
fig.savefig(OUT / "fig4_noise.pdf", metadata={"CreationDate": None})
print("wrote", OUT / "fig4_noise.pdf")
for k, v in zip(kt, u): print(f"kbar*tau_c={k}: u = {v[0]:.3f} +- {v[1]:.3f}")
print(f"static: u = {us:.3f} +- {ue:.3f}, exact {ux:.3f}")
