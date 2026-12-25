"""Fig. 1: a single quantum spread over twelve elements (a) and the dose-deficit race (b). Illustrative."""
import argparse
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser(description=__doc__.split("\\n")[0])
ap.add_argument("--out", default=str(ROOT / "figures"), help="output folder (default: figures/)")
args = ap.parse_args()
OUT = Path(args.out)
OUT.mkdir(parents=True, exist_ok=True)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
                     "axes.formatter.use_mathtext": True, "font.size": 9, "axes.unicode_minus": False,
                     "xtick.direction": "in", "ytick.direction": "in"})
fig, ax = plt.subplots(2, 1, figsize=(3.375, 4.0), gridspec_kw={"height_ratios": [1, 1.25]})
# (a) intensity profile over elements
x = np.arange(1, 13)
prof = np.exp(-0.5 * ((x - 6.2) / 2.6) ** 2); prof /= prof.sum()
c1, c2 = "C0", "C1"
cols = [c1 if a <= 4 else c2 for a in x]
ax[0].bar(x, prof, color=cols, width=0.75, edgecolor="k", lw=0.4)
p1 = prof[:4].sum()
ax[0].text(2.5, prof.max() * 1.02, r"channel $C_1$" + "\n" + r"$p_1=\sum_{a\in C_1}I_a$", ha="center", va="bottom", fontsize=8, color=c1)
ax[0].text(9.0, prof.max() * 1.02, r"channel $C_2$" + "\n" + r"$p_2=\sum_{a\in C_2}I_a$", ha="center", va="bottom", fontsize=8, color=c2)
ax[0].axvline(4.5, color="0.4", lw=0.7, ls=":")
ax[0].set_xlim(0.3, 12.7); ax[0].set_ylim(0, prof.max() * 1.55)
ax[0].set_xticks(x); ax[0].set_xlabel(r"detector element $a$"); ax[0].set_ylabel(r"$I_a=\Psi_a^2+\Phi_a^2$")
ax[0].text(0.01, 0.97, "(a)", transform=ax[0].transAxes, va="top")
# (b) dose-deficit race
t = np.linspace(0, 6, 400); Lam = t ** 2 / (1 + t)  # arbitrary internal clock
els = [2, 4, 6, 8, 10]
delta = {2: 0.55, 4: 1.25, 6: 0.95, 8: 1.45, 10: 0.30}
first = None; tfirst = 1e9
for a in els:
    D = prof[a - 1] * Lam * 2.0
    col = c1 if a <= 4 else c2
    ax[1].plot(t, D, color=col, lw=1.1)
    ax[1].axhline(delta[a], color=col, lw=0.6, ls="--", alpha=0.8)
    idx = np.argmax(D >= delta[a]) if (D >= delta[a]).any() else None
    if idx is not None and t[idx] < tfirst: tfirst = t[idx]; first = (a, delta[a])
    ax[1].text(6.08, D[-1], r"$a=%d$" % a, fontsize=7, color=col, va="center")
ax[1].plot([tfirst], [first[1]], marker="*", ms=10, color="k", zorder=5)
ax[1].annotate(r"first capture: $K=$ channel of $a_\ast=%d$" % first[0], xy=(tfirst, first[1]), xytext=(0.75, 1.62),
               fontsize=7.5, arrowprops=dict(arrowstyle="->", lw=0.7))
ax[1].set_xlim(0, 6.9); ax[1].set_ylim(0, 1.8)
ax[1].set_xlabel(r"time $t$"); ax[1].set_ylabel(r"dose $I_a\Lambda(t)$; deficits $\delta_a$ (dashed)")
ax[1].text(0.01, 0.97, "(b)", transform=ax[1].transAxes, va="top")
fig.tight_layout(h_pad=0.6)
fig.savefig(OUT / "fig1_schematic.pdf", metadata={"CreationDate": None})
print("wrote", OUT / "fig1_schematic.pdf")
