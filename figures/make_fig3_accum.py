"""Fig. 3: accumulating deterministic elements and the coupling-order law beta = m*beta0/2.

Data: single_results.txt (a) and race_results.txt (b, c).
Usage:  python3 figures/make_fig3_accum.py [--data DIR] [--out DIR]
"""
import argparse, logging, re
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
logging.getLogger("fontTools").setLevel(logging.ERROR)   # silence timestamp warnings from the bundled cmr10 font
ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--data", default=str(ROOT / "results"), help="folder with the raw results (default: results/)")
ap.add_argument("--out", default=str(ROOT / "figures"), help="output folder (default: figures/)")
args = ap.parse_args()
DATA, OUT = Path(args.data), Path(args.out)
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
                     "axes.formatter.use_mathtext": True, "font.size": 9, "axes.unicode_minus": False,
                     "pdf.fonttype": 42})

models = [((1, 1), r"$m=1,\ \beta_0=1$ ($\beta=\frac{1}{2}$)", "C3", "v"),
          ((1, 2), r"$m=1,\ \beta_0=2$ ($\beta=1$)", "C0", "o"),
          ((2, 1), r"$m=2,\ \beta_0=1$ ($\beta=1$)", "C2", "s"),
          ((2, 2), r"$m=2,\ \beta_0=2$ ($\beta=2$)", "C1", "^")]
single, race = {}, {}
for l in open(DATA / "single_results.txt"):
    m = re.search(r"m=(\d) beta0=(\d) g=\S+ I=(\S+) .*F=(\S+) \+- (\S+)", l)
    single.setdefault((int(m.group(1)), int(m.group(2))), []).append((float(m.group(3)), float(m.group(4)), float(m.group(5))))
for l in open(DATA / "race_results.txt"):
    m = re.search(r"m=(\d) beta0=(\d) .*M1=(\d+) M2=(\d+) .*P1\|click=(\S+) \+- (\S+) .*mean t=(\S+)", l)
    if m and m.group(3) == m.group(4):
        race.setdefault((int(m.group(1)), int(m.group(2))), []).append(
            (int(m.group(3)), float(m.group(5)), float(m.group(6)), float(m.group(7))))

fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.35))
for key, lab, c, mk in models:
    d = np.array(single[key])
    ax[0].loglog(d[:, 0], d[:, 1], mk, color=c, ms=3.5, label=lab)
    sel = d[:, 0] <= 1e-4
    a = np.exp(np.mean(np.log(d[sel, 1]) - key[0] * key[1] / 2 * np.log(d[sel, 0])))
    xx = np.array([1e-6, 0.3]); ax[0].loglog(xx, a * xx ** (key[0] * key[1] / 2), "-", color=c, lw=0.7)
    r = np.array(sorted(race[key]))
    ax[1].errorbar(r[:, 0], r[:, 1], yerr=r[:, 2], fmt=mk + "-", color=c, ms=3.5, lw=0.8, capsize=0)
    ax[2].loglog(r[:, 0], r[:, 3], mk + "-", color=c, ms=3.5, lw=0.8)
ax[0].set_xlabel(r"single-element intensity $I$"); ax[0].set_ylabel(r"$F_t(I)$, $t=20$ steps")
ax[0].legend(fontsize=5.6, frameon=False, loc="lower right"); ax[0].text(0.05, 0.9, "(a)", transform=ax[0].transAxes)
p = 0.3
for val, txt in [(np.sqrt(p) / (np.sqrt(p) + np.sqrt(1 - p)), r"$\beta=\frac{1}{2}$"), (p, "Born"),
                 (p ** 2 / (p ** 2 + (1 - p) ** 2), r"$\beta=2$")]:
    ax[1].axhline(val, color="0.5", ls="--", lw=0.6); ax[1].text(8, val - 0.004, txt, fontsize=6.5, ha="center", va="top")
ax[1].set_xscale("log", base=2); ax[1].set_xticks([1, 4, 16, 64, 256]); ax[1].set_xticklabels(["1", "4", "16", "64", "256"])
ax[1].set_xlabel(r"elements per channel, $M$"); ax[1].set_ylabel(r"$\Pr(K=1\,|\,\mathrm{click})$")
ax[1].set_ylim(0.135, 0.44); ax[1].text(0.88, 0.9, "(b)", transform=ax[1].transAxes)
ax[2].set_xscale("log", base=2); ax[2].set_xticks([1, 4, 16, 64, 256]); ax[2].set_xticklabels(["1", "4", "16", "64", "256"])
ax[2].set_xlabel(r"elements per channel, $M$"); ax[2].set_ylabel(r"$\langle T_\ast\rangle$ (time steps)")
ax[2].text(0.88, 0.9, "(c)", transform=ax[2].transAxes)
fig.tight_layout(pad=0.3, w_pad=0.6)
fig.savefig(OUT / "fig3_accum.pdf", metadata={"CreationDate": None})
print("wrote", OUT / "fig3_accum.pdf")
