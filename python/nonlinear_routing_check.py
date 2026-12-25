"""Row (P1) of Table XI: a two-mode routing stage with a Kerr nonlinearity g.

For g = 0 the output population is a quadratic form in the input amplitudes and contains only the
0 and 2*alpha harmonics of the input angle alpha; for g != 0 the 4*alpha and 6*alpha harmonics appear,
so Pr(a) is no longer a quadratic form in psi.  Usage:  python3 python/nonlinear_routing_check.py
"""
import numpy as np
from scipy.integrate import solve_ivp
def P1(alpha, g, t=np.pi/4, J=1.0):
    def f(_, y):
        p = y[:2] + 1j*y[2:]
        d = -1j*np.array([-J*p[1] + g*abs(p[0])**2*p[0], -J*p[0] + g*abs(p[1])**2*p[1]])
        return np.concatenate([d.real, d.imag])
    y0 = np.array([np.cos(alpha), np.sin(alpha), 0, 0])
    y = solve_ivp(f, (0, t), y0, rtol=1e-11, atol=1e-13).y[:, -1]
    return y[0]**2 + y[2]**2
al = np.linspace(0, np.pi, 64, endpoint=False)
for g in [0.0, 3.0]:
    P = np.array([P1(a, g) for a in al])
    c = np.fft.rfft(P) / len(al)
    print(f"g={g}: |harmonics| 0,2a,4a,6a:", np.round(np.abs(c[[0,2,4,6]]), 6), " (a quadratic form has only 0 and 2a)")
