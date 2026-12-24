"""Generic grid-forming inverter, single machine against a Thevenin grid (phasor / RMS).

Virtual synchronous machine:
    d(delta)/dt = W0 * w
    M dw/dt     = P0 - P(delta) - D w,       M = 2H
Electrical side: internal EMF E behind a virtual reactance XV, grid voltage Vg behind R + jXg with Xg = 1/SCR.
Current limiter: circular (|I| <= IMAX), implemented as a growing virtual reactance, the common way GFM controllers
limit current while staying voltage-source-like. Fault = grid voltage sags to Vf for Tf seconds.
Written for Holdfast; not taken from any vendor's code.
"""
import numpy as np

W0 = 2 * np.pi * 60.0
XV = 0.15        # virtual reactance [pu]
R = 0.02         # grid resistance [pu]
IMAX = 1.2       # current limit [pu]
E = 1.0          # internal EMF [pu]


def power(delta, Vg, Xg, imax=IMAX):
    """Electrical power and limiter state at angle delta (vectorized)."""
    dE = E * np.exp(1j * delta) - Vg
    I = dE / (R + 1j * (XV + Xg))
    sat = np.abs(I) > imax
    Xt = np.sqrt(np.maximum((np.abs(dE) / imax) ** 2 - R ** 2, 0.0))
    I = np.where(sat, dE / (R + 1j * Xt + 1e-300), I)
    return (E * np.exp(1j * delta) * np.conj(I)).real, sat


def rhs(delta, w, P0, H, D, Vg, Xg):
    P, _ = power(delta, Vg, Xg)
    return W0 * w, (P0 - P - D * w) / (2 * H)


def simulate(P0, H, D, SCR, Vf, Tf, T=4.0, dt=5e-4, d0=None):
    """RK4. Returns (rode_through, max_angle). Ride-through = angle never passes the post-fault unstable point."""
    P0, H, D, SCR, Vf, Tf = np.broadcast_arrays(*map(lambda a: np.asarray(a, float), (P0, H, D, SCR, Vf, Tf)))
    Xg = 1.0 / SCR
    ds, du = equilibria(P0, Xg)
    d = ds.copy() if d0 is None else d0.copy(); w = np.zeros_like(d); dmax = d.copy()
    for k in range(int(T / dt)):
        t = k * dt
        Vg = np.where(t < Tf, Vf, 1.0)
        a = rhs(d, w, P0, H, D, Vg, Xg)
        b = rhs(d + dt / 2 * a[0], w + dt / 2 * a[1], P0, H, D, Vg, Xg)
        c = rhs(d + dt / 2 * b[0], w + dt / 2 * b[1], P0, H, D, Vg, Xg)
        e = rhs(d + dt * c[0], w + dt * c[1], P0, H, D, Vg, Xg)
        d = d + dt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + e[0]); w = w + dt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + e[1])
        dmax = np.maximum(dmax, d)
    return dmax < du, dmax


_S = np.linspace(-np.pi, np.pi, 8001)


def equilibria(P0, Xg):
    """Stable (ds) and unstable (du) post-fault equilibria from the limiter's real power curve."""
    P0, Xg = np.broadcast_arrays(np.asarray(P0, float), np.asarray(Xg, float))
    ds = np.full(P0.shape, np.nan); du = np.full(P0.shape, np.nan)
    flatP, flatX = P0.ravel(), Xg.ravel()
    cache = {}
    for i, (p, x) in enumerate(zip(flatP, flatX)):
        key = (round(float(p), 9), round(float(x), 9))
        if key not in cache:
            f = power(_S, 1.0, x)[0] - p
            up = np.where((f[:-1] < 0) & (f[1:] >= 0) & (_S[:-1] > -0.5))[0]
            if len(up) == 0:
                cache[key] = (np.nan, np.nan)
            else:
                s0 = _S[up[0]]
                dn = np.where((f[:-1] > 0) & (f[1:] <= 0) & (_S[:-1] > s0))[0]
                cache[key] = (s0, _S[dn[0]] if len(dn) else np.nan)
        ds.flat[i], du.flat[i] = cache[key]
    return ds, du
