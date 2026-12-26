"""Fleet model: N grid-forming inverters (the Holdfast VSM with circular current limiter) on a small lossy network.

Per inverter i (phasor / RMS, same constants as verify/model.py):
    d(delta_i)/dt = W0 w_i
    2 H_i dw_i/dt = P0_i - P_i - D_i w_i
    tau dv_i/dt   = V_i - v_i                  (v_i: filtered PCC voltage, complex)
    z_i = (E e^{j delta_i} - v_i) / (j XV)      (current reference of the virtual reactance)
    I_i = sat(z_i) = z_i min(1, IMAX / |z_i|)   (circular current limiter)
    P_i = Re(v_i conj(I_i))                     (power from filtered voltage and current)
Network (no shunts, lossy lines), Kron-reduced to the N PCC buses:
    V = Vth + Z I,   Z = N x N complex impedance seen at the PCCs, Vth = open-circuit PCC voltages (= grid voltage).
Why the filter: in a meshed network a current limiter without any measurement lag is an implicit algebraic loop
(each limiter depends on every other inverter's current). The voltage measurement filter (tau = 5 ms) makes the model
an explicit ODE and is present in real GFM controllers. With a single inverter the circular limiter here keeps the
direction of the current reference, which is the same thing the growing virtual reactance in verify/model.py does.
Written for Holdfast; public example network, no vendor data.
"""
import os
import numpy as np

W0 = 2 * np.pi * 60.0
XV = 0.15
IMAX = 1.2
E = 1.0
TAU = 0.005

# Radial feeder with a weak tie. Buses: 'g' infinite grid, 0 substation, 1..4 inverter PCCs.
# (from, to, R, X) in pu on the inverter rating.
# Two variants: 'base' (grid tie X = 0.05) and 'weak' (grid tie X = 0.12, shared by all four inverters). Env FLEET_NET.
NET = os.environ.get("FLEET_NET", "base")
XG = {"base": 0.05, "weak": 0.12}[NET]
LINES = [("g", 0, XG / 5, XG),
         (0, 1, 0.03, 0.15), (1, 2, 0.03, 0.15),
         (0, 3, 0.03, 0.15), (3, 4, 0.03, 0.15),
         (2, 4, 0.06, 0.40)]        # weak tie between the two feeder ends
INV_BUS = [1, 2, 3, 4]
N = len(INV_BUS)


def ybus(lines, extra_shunt=None):
    """Bus admittance over buses ['g', 0, 1, 2, 3, 4]; extra_shunt = {bus: admittance}."""
    names = ["g", 0, 1, 2, 3, 4]; ix = {b: i for i, b in enumerate(names)}
    Y = np.zeros((6, 6), complex)
    for (a, b, r, x) in lines:
        y = 1.0 / complex(r, x); i, j = ix[a], ix[b]
        Y[i, i] += y; Y[j, j] += y; Y[i, j] -= y; Y[j, i] -= y
    for b, ysh in (extra_shunt or {}).items():
        Y[ix[b], ix[b]] += ysh
    return Y, ix


def reduce(lines=LINES, inv=INV_BUS, extra_shunt=None, Vg=1.0):
    """Kron reduction to the inverter PCCs with the grid as a fixed source: V_pcc = Vth + Z I_inj."""
    Y, ix = ybus(lines, extra_shunt)
    keep = [ix[b] for b in inv]; g = ix["g"]
    others = [i for i in range(6) if i not in keep and i != g]
    # eliminate internal (non-inverter, non-grid) buses
    K = keep + [g]
    Ykk = Y[np.ix_(K, K)]; Yko = Y[np.ix_(K, others)]; Yoo = Y[np.ix_(others, others)]
    Yr = Ykk - Yko @ np.linalg.solve(Yoo, Yko.T)
    n = len(keep)
    Ypp = Yr[:n, :n]; Ypg = Yr[:n, n]
    Z = np.linalg.inv(Ypp)
    Vth = -Z @ Ypg * Vg
    return Z, Vth


def fault_network(kind, where=None, Vf=None, xf=None):
    """Fault-on (Z, Vth). kind 'grid': grid voltage sags to Vf. kind 'bus': shunt reactance xf at inverter bus `where`."""
    if kind == "grid":
        return reduce(Vg=Vf)
    return reduce(extra_shunt={where: 1.0 / complex(0.0, xf)})


def local_map(delta, vr, vi):
    """Per-inverter local nonlinearity: (P, Ir, Ii) from (delta, v). Vectorized."""
    wr = E * np.cos(delta) - vr; wi = E * np.sin(delta) - vi
    zr, zi = wi / XV, -wr / XV
    m = np.hypot(zr, zi)
    s = np.minimum(1.0, IMAX / np.maximum(m, 1e-300))
    Ir, Ii = zr * s, zi * s
    return vr * Ir + vi * Ii, Ir, Ii, m > IMAX


def rhs(x, P0, H, D, Z, Vth):
    """x: (..., 4N) = [delta, w, vr, vi]. Z (..., N, N), Vth (..., N) complex. Returns dx/dt."""
    d, w, vr, vi = np.split(x, 4, axis=-1)
    P, Ir, Ii, _ = local_map(d, vr, vi)
    V = Vth + np.einsum("...ij,...j->...i", Z, Ir + 1j * Ii)
    return np.concatenate([W0 * w, (P0 - P - D * w) / (2 * H), (V.real - vr) / TAU, (V.imag - vi) / TAU], axis=-1)


def equilibrium(P0, Z=None, Vth=None, x0=None):
    """Steady state with w = 0: P_i = P0_i, v = V. Newton on (delta, vr, vi)."""
    from scipy.optimize import fsolve
    if Z is None:
        Z, Vth = reduce()
    n = len(Vth)
    P0 = np.broadcast_to(np.asarray(P0, float), (n,))

    def res(y):
        d, vr, vi = y[:n], y[n:2 * n], y[2 * n:]
        P, Ir, Ii, _ = local_map(d, vr, vi)
        V = Vth + Z @ (Ir + 1j * Ii)
        return np.concatenate([P - P0, V.real - vr, V.imag - vi])
    guesses = [x0] if x0 is not None else [np.concatenate([np.full(n, g), Vth.real, Vth.imag + g / 2]) for g in (0.2, 0.4, 0.1, 0.6)]
    best = None
    for y0 in guesses:
        y = fsolve(res, y0, xtol=1e-14); y = fsolve(res, y, xtol=1e-14)
        r = float(np.abs(res(y)).max())
        d, vr, vi = y[:n], y[n:2 * n], y[2 * n:]
        _, Ir, Ii, sat = local_map(d, vr, vi)
        key = (r > 1e-9, bool(sat.any()), float(np.abs(d).max()))
        if best is None or key < best[0]:
            best = (key, y, r)
    _, y, r = best
    d, vr, vi = y[:n], y[n:2 * n], y[2 * n:]
    x = np.concatenate([d, np.zeros(n), vr, vi])
    _, Ir, Ii, sat = local_map(d, vr, vi)
    return x, r, np.hypot(Ir, Ii), sat


def jacobian(x, P0, H, D, Z, Vth, h=1e-7):
    f0 = rhs(x, P0, H, D, Z, Vth); J = np.zeros((len(x), len(x)))
    for k in range(len(x)):
        xp = x.copy(); xp[k] += h; xm = x.copy(); xm[k] -= h
        J[:, k] = (rhs(xp, P0, H, D, Z, Vth) - rhs(xm, P0, H, D, Z, Vth)) / (2 * h)
    return J


def simulate(xs, P0, H, D, Zf, Vthf, Zp, Vthp, Tf, T=8.0, dt=2.5e-4, record=None):
    """Batched RK4 of fault (Zf, Vthf for t < Tf) then post-fault (Zp, Vthp). xs: (B, 4N) equilibrium start.
    H, D, P0: (B, N); Zf: (B, N, N); Vthf: (B, N); Tf: (B,). Ride-through criterion: no angle deviation from the
    post-fault equilibrium ever exceeds pi, and over the last second every angle deviation stays below 0.3 rad.
    Returns (ok, max_dev, last_dev)."""
    B = xs.shape[0]; N = xs.shape[1] // 4
    x = xs.copy(); ds = xs[:, :N]
    maxdev = np.zeros(B); lastdev = np.zeros(B)
    nsteps = int(round(T / dt)); nlast = int(round(1.0 / dt))
    Tf = np.asarray(Tf, float)
    for kstep in range(nsteps):
        t = kstep * dt
        on = (t < Tf)[:, None, None]
        Zc = np.where(on, Zf, Zp); Vc = np.where(on[:, :, 0], Vthf, Vthp)
        a = rhs(x, P0, H, D, Zc, Vc)
        b = rhs(x + dt / 2 * a, P0, H, D, Zc, Vc)
        c = rhs(x + dt / 2 * b, P0, H, D, Zc, Vc)
        e = rhs(x + dt * c, P0, H, D, Zc, Vc)
        x = x + dt / 6 * (a + 2 * b + 2 * c + e)
        dev = np.abs(x[:, :N] - ds).max(axis=1)
        dev = np.where(np.isfinite(dev), dev, 1e9)
        maxdev = np.maximum(maxdev, dev)
        if kstep >= nsteps - nlast:
            lastdev = np.maximum(lastdev, dev)
        if record is not None and kstep % record[0] == 0:
            record[1].append(x.copy())
    ok = (maxdev < np.pi) & (lastdev < 0.3)
    return ok, maxdev, lastdev
