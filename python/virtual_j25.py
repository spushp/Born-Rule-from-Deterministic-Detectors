"""Dithered-spot (J = 25) scenarios of Table VII rerun with 1000 repetitions each.
Usage:  python3 python/virtual_j25.py [reps]   (default 1000)"""
import sys
import numpy as np
from virtual_granularity import scenario
base = dict(N_tot=1e10, w_foc=1.0, w_spr=10.0, R=2e5)
rows = [("efficiency spread 3%, uncalibrated, J=25", dict(base, sigma_eta=0.03, calibrated=False, J=25)),
        ("efficiency calibrated to 1e-3, J=25", dict(base, sigma_eta=0.03, sigma_cal=1e-3, J=25)),
        ("all effects, corrected, J=25", dict(base, sigma_eta=0.03, sigma_cal=1e-3, J=25, tau=50e-9,
                                              tau_err=0.01, dark=1.0))]
reps = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
for name, cfg in rows:
    n, bias, sd = scenario(name, cfg, reps, seed=7)
    print(f"{n:45s}  bias = {bias:+.2e}   sd = {sd:.2e}   (reps={reps}, sd uncertainty {sd/np.sqrt(2*(reps-1)):.1e})", flush=True)
