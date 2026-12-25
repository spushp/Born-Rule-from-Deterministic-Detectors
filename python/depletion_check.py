"""Numerical check of Proposition 13 (absorption as depletion).

Six field modes evolve under a random Hermitian H; elements with damped bound modes sit on modes 1 and 3,
Eqs. (31) and (32). The script compares ||psi(t)||^2 with 1 - n_tot(t), where n_a is computed both from its
definition, Eq. (33), and by integrating the rate of Proposition 13(ii).
Usage:  python3 python/depletion_check.py
"""
import numpy as np
from scipy.integrate import solve_ivp, trapezoid

rng = np.random.default_rng(3)
N, A = 6, [1, 3]          # 6 field modes, elements on modes 1 and 3
H = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)); H = (H + H.conj().T) / 2 * 0.3
Om, tb, nu = 0.05, 4.0, 0.2

def f(t, y):
    psi = y[:N] + 1j * y[N:2 * N]; z = y[2 * N:2 * N + 2] + 1j * y[2 * N + 2:2 * N + 4]
    dpsi = -1j * (H @ psi)
    for k, a in enumerate(A):
        dpsi[a] += -1j * Om * z[k]
    dz = np.array([-(1 / tb + 1j * nu) * z[k] - 1j * Om * psi[a] for k, a in enumerate(A)])
    dn = np.array([-2 * Om * np.imag(np.conj(psi[a]) * z[k]) for k, a in enumerate(A)])
    return np.concatenate([dpsi.real, dpsi.imag, dz.real, dz.imag, dn])

psi0 = rng.normal(size=N) + 1j * rng.normal(size=N); psi0 /= np.linalg.norm(psi0)
y0 = np.concatenate([psi0.real, psi0.imag, np.zeros(4), np.zeros(2)])
sol = solve_ivp(f, (0, 200), y0, rtol=1e-10, atol=1e-12, dense_output=True)
for t in [10, 50, 200]:
    y = sol.sol(t); psi = y[:N] + 1j * y[N:2 * N]; z = y[2 * N:2 * N + 2] + 1j * y[2 * N + 2:2 * N + 4]; nint = y[2 * N + 4:]
    # n_a from its definition: |z|^2 + (2/tb) int |z|^2
    ts = np.linspace(0, t, 20001); Z = sol.sol(ts); zz = Z[2 * N:2 * N + 2] ** 2 + Z[2 * N + 2:2 * N + 4] ** 2
    ndef = np.abs(z) ** 2 + 2 / tb * trapezoid(zz, ts, axis=1)
    print(f"t={t}: ||psi||^2={np.linalg.norm(psi)**2:.8f}  1-n_tot(def)={1-ndef.sum():.8f}  "
          f"n via (ii)={nint}  n def={ndef}")
