"""Fig. 5: mixing detectors. (a) four-site detector, (b) collective detector, (c) bound-mode gate.

Data: foursite_results.txt, collective_results.txt, boundmode_results.txt.
Usage:  python3 figures/make_fig5_mixing.py [--data DIR] [--out DIR]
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

# (a) four-site detector
I = np.array([1, 0.5, 0.25, 0.125]); q = I / I.sum()
four = {}
for l in open(DATA / "foursite_results.txt"):
    m = re.search(r"forward dyn=(\d) d=(\d) centre=0 mu1=0.01 .*P = (\S+) (\S+) (\S+) (\S+)", l)
    if m: four[(int(m.group(1)), int(m.group(2)))] = np.array([float(m.group(i)) for i in range(3, 7)])
fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.45))
styles = [((0, 1), r"cat map, $d=1$", "C3", "v"), ((0, 2), r"cat map, $d=2$", "C2", "s"),
          ((0, 4), r"cat map, $d=4$", "C1", "^"), ((1, 2), r"rotation, $d=2$", "k", "x")]
xx = np.linspace(q.min() * 0.8, q.max() * 1.2, 50)
for d, c in [(1, "C3"), (2, "C2"), (4, "C1")]:
    norm = (I ** (d / 2)).sum() / I.sum() ** (d / 2)
    ax[0].loglog(xx, xx ** (d / 2) / norm, "-", color=c, lw=0.7)
for key, lab, c, mk in styles:
    ax[0].loglog(q, four[key], mk, color=c, ms=4 if mk != "x" else 5, label=lab, mfc="none" if mk == "x" else c)
ax[0].set_xticks(q); ax[0].set_xticklabels(["8/15", "4/15", "2/15", "1/15"]); ax[0].minorticks_off()
ax[0].set_xlabel(r"intensity fraction $I_k/\sum_lI_l$"); ax[0].set_ylabel(r"capture probability $P_k$")
ax[0].legend(fontsize=6, frameon=False, loc="lower right"); ax[0].text(0.05, 0.9, "(a)", transform=ax[0].transAxes)

# (b) collective detector
groups = {}
order = []
for l in open(DATA / "collective_results.txt"):
    m = re.search(r"forward (\S+) d=(\d) r=([\d.]+) phase=(\d+) N=\d+ \| P1=(\d+) P2=(\d+)", l)
    if not m: continue
    key = (m.group(1), m.group(2), m.group(4))
    groups.setdefault(key, []).append((float(m.group(3)), int(m.group(5)), int(m.group(6))))
# split the two bath d=2 phase-0 series (B = 0.5 and B = 3), which alternate in the file
bath = groups.pop(("bath", "2", "0")); groups[("bath", "2", "0")] = bath[0::2]; groups[("bathB3", "2", "0")] = bath[1::2]
rr = np.array([0.27, 1.05])
for pw, txt, x0 in [(1, r"$r$", 0.29), (2, r"$r^2$", 0.29), (4, r"$r^4$", 0.36)]:
    ax[1].loglog(rr, rr ** pw, "--", color="0.6", lw=0.6); ax[1].text(x0, x0 ** pw * 0.5, txt, fontsize=6.5, color="0.4")
cstyles = [(("bath", "2", "0"), r"$d=2$, bath", "C2", "s"), (("em", "2", "0"), r"$d=2$, shared mode", "C0", "o"),
           (("uncoupled", "2", "0"), r"$d=2$, uncoupled", "C4", "D"), (("bath", "1", "0"), r"$d=1$", "C3", "v"),
           (("bath", "4", "0"), r"$d=4$", "C1", "^"), (("near", "2", "0"), r"near-integrable", "k", "x")]
for key, lab, c, mk in cstyles:
    a = np.array(groups[key], float); r, n1, n2 = a[:, 0], a[:, 1], a[:, 2]
    y = n2 / n1; e = y * np.sqrt(1 / n1 + 1 / n2)
    ax[1].errorbar(r, y, yerr=e, fmt=mk, color=c, ms=3.5, label=lab, capsize=0, mfc="none" if mk in "xD" else c, lw=0.8)
ax[1].set_xlabel(r"amplitude ratio $r=|\psi_2|/|\psi_1|$"); ax[1].set_ylabel(r"capture ratio $P_2/P_1$")
ax[1].set_xticks([0.3, 0.45, 0.7, 1]); ax[1].set_xticklabels(["0.3", "0.45", "0.7", "1"]); ax[1].minorticks_off()
ax[1].legend(fontsize=5.6, frameon=False, loc="lower right"); ax[1].text(0.05, 0.9, "(b)", transform=ax[1].transAxes)
ax[1].set_ylim(5e-3, 1.5)

# (c) bound-mode gate
bm = {}
for l in open(DATA / "boundmode_results.txt"):
    m = re.search(r"(\S+) decay=([\d.]+) kappa=([\d.e-]+) r=([\d.]+) N=\d+ \| P1=(\d+) P2=(\d+)", l)
    if not m or float(m.group(3)) == 0: continue
    bm.setdefault((m.group(1), m.group(2), m.group(3)), []).append((float(m.group(4)), int(m.group(5)), int(m.group(6))))
for pw in (2, 4):
    ax[2].loglog(rr, rr ** pw, "--", color="0.6", lw=0.6)
ax[2].text(0.29, 0.285 ** 2 * 0.55, r"$r^2$", fontsize=6.5, color="0.4"); ax[2].text(0.36, 0.36 ** 4 * 0.5, r"$r^4$", fontsize=6.5, color="0.4")
bstyles = [(("empty", "0.950", "0.00965"), r"empty, $\tau_{\rm b}=19.5$ steps", "C2", "s"),
           (("empty", "0.800", "0.0186"), r"empty, $\tau_{\rm b}=4.5$ steps", "C0", "o"),
           (("coherent", "1.000", "0.0006"), r"coherent loading", "C1", "^"),
           (("preexc", "0.950", "0.22"), r"pre-occupied mode", "C3", "v")]
for key, lab, c, mk in bstyles:
    a = np.array(bm[key], float); r, n1, n2 = a[:, 0], a[:, 1], a[:, 2]
    y = n2 / n1; e = y * np.sqrt(1 / n1 + 1 / n2)
    ax[2].errorbar(r * (1.0 if mk != "o" else 1.02), y, yerr=e, fmt=mk, color=c, ms=3.5, label=lab, capsize=0, lw=0.8)
ax[2].set_xlabel(r"amplitude ratio $r=|\psi_2|/|\psi_1|$"); ax[2].set_ylabel(r"capture ratio $P_2/P_1$")
ax[2].set_xticks([0.3, 0.45, 0.7, 1]); ax[2].set_xticklabels(["0.3", "0.45", "0.7", "1"]); ax[2].minorticks_off()
ax[2].legend(fontsize=5.6, frameon=False, loc="lower right"); ax[2].text(0.05, 0.9, "(c)", transform=ax[2].transAxes)
ax[2].set_ylim(5e-3, 1.5)
fig.tight_layout(pad=0.3, w_pad=0.6)
fig.savefig(OUT / "fig5_mixing.pdf", metadata={"CreationDate": None})
print("wrote", OUT / "fig5_mixing.pdf")
