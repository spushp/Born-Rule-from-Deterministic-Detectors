"""Virtual granularity experiment: estimating the response exponent beta with two pixelated detectors.

Sec. IX E and Table VII (rows without dithering).  Usage:  python3 python/virtual_granularity.py [reps]
(default 200 repetitions per scenario; the dithered J = 25 rows use reps//5, see virtual_j25.py).

Protocol (swap): a balanced (or any fixed) beam splitter feeds two pixel arrays. Configuration A focuses arm 1
(waist w_foc) and spreads arm 2 (waist w_spr); configuration B swaps them. With per-pixel efficiency
correction, the arm signals obey  ln(C1/C2) = beta ln(p1/p2) + (1-beta)[H(q1) - H(q2)] + ...,  where H is the
Shannon (Renyi_beta) entropy of the normalized pixel-intensity profile, so
    beta_hat = 1 + [y_A - y_B] / (2 DeltaS),  y = ln(C1/C2),  DeltaS = H(spread) - H(focused).
The splitting ratio and overall arm efficiencies cancel between A and B.

Counts are generated from expected pixel rates with Poisson (Gaussian-approximated) arm-level noise; the
systematic effects are modeled exactly at the pixel level:
  * pixel efficiencies eta_a = 1 + sigma_eta g_a, known only through a calibration map with relative error sigma_cal;
  * non-paralyzable dead time tau (measured rate r/(1 + r tau)), corrected with an estimate of tau;
  * gated dark counts per pixel, subtracted using an equal-duration dark run;
  * optional dithering: the spot centre is moved over J positions and counts summed.
"""
import numpy as np
from math import erf, sqrt, log

L = 96                      # pixels per side of each array
xs = np.arange(L) - L / 2 + 0.5

def profile(w, cx=0.0, cy=0.0):
    """Gaussian beam exp(-2 r^2/w^2) integrated exactly over square pixels; normalized to 1."""
    def edge(c):
        e = (np.arange(L + 1) - L / 2 - c) * np.sqrt(2) / w
        return np.array([erf(v) for v in e])
    ex, ey = edge(cx), edge(cy)
    px, py = np.diff(ex), np.diff(ey)
    q = np.outer(py, px); return q / q.sum()

def shannon(q):
    q = q[q > 0]; return float(-(q * np.log(q)).sum())

def run(cfg, rng, beta_true=1.0):
    p1 = cfg.get("p1", 0.5); N_tot = cfg["N_tot"]; R = cfg.get("R", 2e5)
    tau, tau_err = cfg.get("tau", 0.0), cfg.get("tau_err", 0.0)
    dark, dark_correct = cfg.get("dark", 0.0), cfg.get("dark_correct", True)
    s_eta, s_cal = cfg.get("sigma_eta", 0.0), cfg.get("sigma_cal", 0.0)
    J = cfg.get("J", 1); wf, ws = cfg["w_foc"], cfg["w_spr"]
    # efficiency maps (two arrays) and calibration maps
    eta = [1 + s_eta * rng.standard_normal((L, L)) for _ in range(2)]
    if cfg.get("calibrated", True):
        eta_hat = [e * (1 + s_cal * rng.standard_normal((L, L))) for e in eta]
    else:
        eta_hat = [np.ones((L, L)) for _ in range(2)]
    tau_hat = tau * (1 + tau_err * rng.standard_normal()) if (tau > 0 and cfg.get("dead_correct", True)) else 0.0
    T = N_tot / 2 / R                                  # duration of each configuration
    centres = [(0.0, 0.0)] if J == 1 else [tuple(rng.uniform(-L / 4, L / 4, 2)) for _ in range(J)]
    y = {}
    for conf in "AB":
        w_arm = (wf, ws) if conf == "A" else (ws, wf)
        sig = [0.0, 0.0]; var = [0.0, 0.0]
        for (cx, cy) in centres:
            q = [profile(w_arm[k], cx, cy) for k in range(2)]
            # true click allocation ~ eta_a I_a^beta, I_a = p_k q_a
            wts = [eta[k] * ((p1 if k == 0 else 1 - p1) * q[k]) ** beta_true for k in range(2)]
            tot = wts[0].sum() + wts[1].sum()
            for k in range(2):
                r = R * wts[k] / tot                           # true pixel rates (per position, per unit time)
                region = q[k] > 1e-9                           # analysis region
                tp = T / len(centres)
                n_exp = (r / (1 + r * tau) + dark) * tp        # expected measured counts per pixel
                n_tot = n_exp[region].sum()
                d_sub = dark * tp * region.sum() if dark_correct else 0.0
                # dead-time correction with tau_hat, efficiency correction with eta_hat (pixel level, deterministic part)
                nm = np.clip(n_exp - (dark * tp if dark_correct else 0.0), 0, None)
                rm = nm / tp
                r_corr = rm / (1 - rm * tau_hat) if tau_hat > 0 else rm
                c = (r_corr * tp / eta_hat[k])[region].sum()
                # statistical noise: Poisson counts of signal+dark, plus dark-run subtraction noise
                v = n_tot + (d_sub if dark_correct else 0.0)
                frac = c / max(n_tot - d_sub, 1e-300)
                sig[k] += c; var[k] += v * frac ** 2
        y[conf] = np.log(sig[0] / sig[1]) + rng.standard_normal() * np.sqrt(var[0] / sig[0] ** 2 + var[1] / sig[1] ** 2)
    qf, qs = profile(wf), profile(ws)
    dS = shannon(qs) - shannon(qf)
    return 1 + (y["A"] - y["B"]) / (2 * dS), dS

def scenario(name, cfg, reps, seed=1, beta_true=1.0):
    rng = np.random.default_rng(seed)
    b = np.array([run(cfg, rng, beta_true)[0] for _ in range(reps)])
    return name, b.mean() - beta_true, b.std(ddof=1)

if __name__ == "__main__":
    base = dict(N_tot=1e10, w_foc=1.0, w_spr=10.0, R=2e5)
    print("DeltaS (Shannon) =", shannon(profile(10.0)) - shannon(profile(1.0)),
          " ln(w_spr^2/w_foc^2) =", log(100))
    rows = [
        ("statistics only", dict(base)),
        ("efficiency spread 3%, uncalibrated", dict(base, sigma_eta=0.03, calibrated=False)),
        ("efficiency spread 3%, uncalibrated, J=25", dict(base, sigma_eta=0.03, calibrated=False, J=25)),
        ("efficiency calibrated to 1e-3", dict(base, sigma_eta=0.03, sigma_cal=1e-3)),
        ("efficiency calibrated to 1e-3, J=25", dict(base, sigma_eta=0.03, sigma_cal=1e-3, J=25)),
        ("dead time 50 ns, uncorrected", dict(base, tau=50e-9, dead_correct=False)),
        ("dead time 50 ns, corrected (tau to 1%)", dict(base, tau=50e-9, tau_err=0.01)),
        ("gated dark counts 1/s/pixel, subtracted", dict(base, dark=1.0)),
        ("gated dark counts 1/s/pixel, not subtracted", dict(base, dark=1.0, dark_correct=False)),
        ("all effects, corrected, J=25", dict(base, sigma_eta=0.03, sigma_cal=1e-3, J=25, tau=50e-9,
                                              tau_err=0.01, dark=1.0)),
    ]
    import sys
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    for name, cfg in rows:
        r = reps if cfg.get("J", 1) == 1 else max(reps // 5, 20)
        n, bias, sd = scenario(name, cfg, r)
        print(f"{n:45s}  bias = {bias:+.2e}   sd = {sd:.2e}   (reps={r})")
