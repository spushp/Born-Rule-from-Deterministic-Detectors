"""Fig. 2: chaotic cat-map detector. (a) Pr(K=1|click) and (b) mean click time versus elements per channel.

Data: catmap_detector_results.txt (runs with the switch-on ramp, equal numbers of elements per channel).
Usage:  python3 figures/make_fig2_catmap.py [--data DIR] [--out DIR]
"""
import argparse, re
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
p = 0.3
# type 0 polynomial (P), 1 trigonometric (T), 2 cusp (C), 3 quartic (Q); M -> (P1|click, s.e., mean click time)
data = {"P": {}, "T": {}, "C": {}, "Q": {}}
pat = re.compile(r"type=(\d) .* M1=(\d+) M2=(\d+) ramp=(\d+) .*P1\|click=(\S+) \+- (\S+) .*mean t=(\S+)")
for line in open(DATA / "catmap_detector_results.txt"):
    m = pat.search(line)
    if m and m.group(2) == m.group(3) and m.group(4) == "20":
        data["PTCQ"[int(m.group(1))]][int(m.group(2))] = (float(m.group(5)), float(m.group(6)), float(m.group(7)))

style = {"P": ("o", "C0", r"smooth, $\kappa d^2(1+2d)^2$"), "T": ("s", "C2", r"smooth, trigonometric"),
         "C": ("^", "C3", r"cusp, $\kappa|d|$"), "Q": ("v", "C1", r"quartic, $\kappa d^4$")}
fig, ax = plt.subplots(2, 1, figsize=(3.375, 4.1), sharex=True)
for k, (mk, c, lab) in style.items():
    M = np.array(sorted(data[k])); P = np.array([data[k][x][0] for x in M]); se = np.array([data[k][x][1] for x in M])
    t = np.array([data[k][x][2] for x in M])
    ax[0].errorbar(M, P, yerr=se, marker=mk, color=c, ms=4, lw=1, capsize=0, label=lab)
    ax[1].plot(M, t, marker=mk, color=c, ms=4, lw=1, label=lab)
lims = [(p, r"Born, $p$"), (np.sqrt(p) / (np.sqrt(p) + np.sqrt(1 - p)), r"$\beta=1/2$"), (p ** 2 / (p ** 2 + (1 - p) ** 2), r"$\beta=2$")]
pos = {r"Born, $p$": (1.7, -0.006, "top"), r"$\beta=1/2$": (1.7, -0.006, "top"), r"$\beta=2$": (1.7, 0.006, "bottom")}
for v, lab in lims:
    ax[0].axhline(v, ls="--", lw=0.7, color="0.5", zorder=0)
    x0, dy, va = pos[lab]
    ax[0].text(x0, v + dy, lab, fontsize=7.5, color="0.3", ha="left", va=va)
ax[1].set_xscale("log", base=2); ax[1].set_xlabel(r"elements per channel, $M$")
ax[1].set_xticks([1, 4, 16, 64, 256]); ax[1].set_xticklabels(["1", "4", "16", "64", "256"])
ax[0].set_ylabel(r"$\Pr(K=1\,|\,\mathrm{click})$"); ax[0].set_ylim(0.12, 0.45)
ax[1].set_yscale("log"); ax[1].set_ylabel(r"$\langle T_\ast\rangle$ (time steps)")
ax[1].set_yticks([5, 10, 20, 50, 100, 200]); ax[1].set_yticklabels(["5", "10", "20", "50", "100", "200"]); ax[1].minorticks_off()
ax[0].text(0.97, 0.94, "(a)", transform=ax[0].transAxes, va="top", ha="right")
ax[1].text(0.97, 0.94, "(b)", transform=ax[1].transAxes, va="top", ha="right")
ax[0].legend(fontsize=7, frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.13), handlelength=1.5, labelspacing=0.25)
fig.tight_layout(h_pad=0.4)
fig.savefig(OUT / "fig2_catmap.pdf", metadata={"CreationDate": None})
print("wrote", OUT / "fig2_catmap.pdf")
