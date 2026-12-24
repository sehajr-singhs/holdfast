"""Energy (Lyapunov) certificate for the model in model.py.

Post-fault:  W(delta, w) = 1/2 M W0 w^2 ... written in the model's units:
    W = 1/2 * M * w^2 + (1/W0) * integral_{ds}^{delta} (P(s) - P0) ds,     dW/dt = -D w^2 <= 0
Certified at clearing if W < W(du, 0) and ds - 2pi < delta < du (basin condition; without it a state that already
slipped during the fault looks low-energy).
certified_cct(): the longest fault the certificate proves, found along the fault-on trajectory.
"""
import numpy as np
from model import power, equilibria, rhs, W0

S = np.linspace(-np.pi, np.pi, 8001)


def potential(P0, Xg):
    f = power(S, 1.0, Xg)[0] - P0
    U = np.cumsum(f) * (S[1] - S[0]) / W0
    ds, du = equilibria(P0, Xg)
    U = U - np.interp(ds, S, U)
    return U, float(ds), float(du), float(np.interp(du, S, U))


def certified_cct(P0, H, D, SCR, Vf, tmax=1.0, dt=2.5e-4):
    """Longest fault duration the certificate proves for one parameter point (scalar)."""
    Xg = 1.0 / SCR; M = 2 * H
    U, ds, du, Wcr = potential(P0, Xg)
    if not np.isfinite(du):
        return 0.0
    d, w = ds, 0.0
    for k in range(int(tmax / dt)):
        Wnow = 0.5 * M * w ** 2 + np.interp(d, S, U)
        if not (Wnow < Wcr and ds - 2 * np.pi < d < du):
            return k * dt
        a = rhs(d, w, P0, H, D, Vf, Xg)
        b = rhs(d + dt / 2 * a[0], w + dt / 2 * a[1], P0, H, D, Vf, Xg)
        c = rhs(d + dt / 2 * b[0], w + dt / 2 * b[1], P0, H, D, Vf, Xg)
        e = rhs(d + dt * c[0], w + dt * c[1], P0, H, D, Vf, Xg)
        d = float(d + dt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + e[0])); w = float(w + dt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + e[1]))
    return tmax
