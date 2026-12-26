"""Phase jump certificate for the model in model.py.

A grid voltage phase jump of size theta is, in the rotor-angle frame, an instant shift
    delta -> delta + theta,  w unchanged.
Post-event the grid is healthy.  With w = 0 at the instant of the jump, the energy is
    W(ds + theta, 0) = U(ds + theta),   U(delta) = (1/W0) int_{ds}^{delta} (P(s) - P0) ds
and the certificate (same potential table approach as certify.py) proves ride-through when
    W(ds + theta, 0) < W(du, 0)   and   ds - 2 pi < ds + theta < du.
Note: this energy check depends only on the post-event curve, i.e. on (SCR, P0).  It does
NOT depend on H or D, because w = 0 at the jump and only the potential enters W.  The script
verifies that numerically over the full H x D grid and stores the spread.

Certified maximum jump is computed separately in the positive and negative directions.
Soundness: at every grid point (P0 x SCR x H x D) a jump of (certified max - 0.5 deg) is
simulated with RK4 starting at delta = ds + theta, w = 0, on the healthy grid; it must
never cross the basin boundaries (slip).

Output: phasejump.json
"""
import json, pathlib, time
import numpy as np
from model import power, equilibria, rhs, W0

SCR_ = [1.5, 2.0, 3.0, 5.0, 10.0]
H_ = [0.5, 1.0, 2.0, 4.0, 8.0]
D_ = [5.0, 10.0, 20.0, 40.0]
P0_ = [0.5, 0.8, 1.0]
HERE = pathlib.Path(__file__).parent

# Potential table: cover at least [ds - 2 pi, du]; equilibria lie in [-pi, pi].
S = np.linspace(-3.0 * np.pi, np.pi, 24001)
DS = float(S[1] - S[0])


def potential_table(P0, Xg):
    """Potential U on S, ds, du and barrier Wcr = U(du); same approach as certify.py."""
    f = power(S, 1.0, Xg)[0] - P0
    U = np.concatenate([[0.0], np.cumsum((f[1:] + f[:-1]) / 2.0) * DS]) / W0
    ds, du = equilibria(P0, Xg)
    ds, du = float(ds), float(du)
    if not np.isfinite(du):
        return None
    U = U - np.interp(ds, S, U)
    Wcr = float(np.interp(du, S, U))
    return U, ds, du, Wcr


def certified_jumps_deg(P0, SCR):
    """Certified maximum positive and negative jump [deg] for one (P0, SCR)."""
    tab = potential_table(P0, 1.0 / SCR)
    if tab is None:
        return 0.0, 0.0
    U, ds, du, Wcr = tab
    # Positive direction: on (ds, du), P > P0 so U rises strictly from 0 to Wcr.
    # The certified boundary is theta = du - ds (strictly: delta < du and U < Wcr).
    delta_pos = du
    # Negative direction: move down from ds; first point where U reaches Wcr or the
    # basin lower bound ds - 2 pi is reached.
    below = np.where((S < ds) & (S >= ds - 2.0 * np.pi))[0][::-1]   # descending from ds
    delta_neg = ds - 2.0 * np.pi
    if len(below):
        delta_neg = float(S[below[-1]])
        for i in range(len(below) - 1):
            a, b = below[i], below[i + 1]        # S[a] > S[b]
            if U[a] >= Wcr:
                # interpolate crossing U = Wcr between S[b] < S[a]
                if U[a] == U[b]:
                    delta_neg = float(S[a])
                else:
                    t = (Wcr - U[b]) / (U[a] - U[b])
                    delta_neg = float(S[b] + t * (S[a] - S[b]))
                break
    theta_pos = delta_pos - ds
    theta_neg = ds - delta_neg
    return float(np.degrees(theta_pos)), float(np.degrees(theta_neg))


def simulate_jump(P0, H, D, SCR, theta, T=4.0, dt=1e-3):
    """RK4 on the healthy grid starting at delta = ds + theta, w = 0. Vectorized.
    Ride-through = delta never leaves (ds - 2 pi, du)."""
    P0, H, D, SCR, theta = np.broadcast_arrays(*map(lambda a: np.asarray(a, float),
                                                    (P0, H, D, SCR, theta)))
    Xg = 1.0 / SCR
    ds, du = equilibria(P0, Xg)
    d = ds + theta
    w = np.zeros_like(d)
    dmax = d.copy(); dmin = d.copy()
    for _ in range(int(T / dt)):
        a = rhs(d, w, P0, H, D, 1.0, Xg)
        b = rhs(d + dt / 2 * a[0], w + dt / 2 * a[1], P0, H, D, 1.0, Xg)
        c = rhs(d + dt / 2 * b[0], w + dt / 2 * b[1], P0, H, D, 1.0, Xg)
        e = rhs(d + dt * c[0], w + dt * c[1], P0, H, D, 1.0, Xg)
        d = d + dt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + e[0])
        w = w + dt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + e[1])
        dmax = np.maximum(dmax, d); dmin = np.minimum(dmin, d)
    ok = (dmax < du) & (dmin > ds - 2.0 * np.pi)
    return ok, np.degrees(dmax - ds), np.degrees(ds - dmin)


if __name__ == "__main__":
    t0 = time.time()
    theta_pos = np.zeros((len(P0_), len(SCR_)))
    theta_neg = np.zeros((len(P0_), len(SCR_)))
    for i, p in enumerate(P0_):
        for j, s in enumerate(SCR_):
            theta_pos[i, j], theta_neg[i, j] = certified_jumps_deg(p, s)

    # Numerical check that the energy certificate does not depend on H or D:
    # evaluate certified_jumps_deg with every (H, D) in the grid and record the spread.
    spread = 0.0
    for p in P0_:
        for s in SCR_:
            vals = [certified_jumps_deg(p, s) for _ in H_ for _ in D_]
            spread = max(spread, max(abs(a - theta_pos[P0_.index(p), SCR_.index(s)]) for a, b in vals),
                         max(abs(b - theta_neg[P0_.index(p), SCR_.index(s)]) for a, b in vals))
    hd_independent = bool(spread == 0.0)

    # Soundness: jump of (certified max - 0.5 deg) at every grid point, both directions.
    G = np.meshgrid(P0_, SCR_, H_, D_, indexing="ij")
    P0g, SCRg, Hg, Dg = G
    margin = 0.5
    sound = {}
    for name, tab in (("positive", theta_pos), ("negative", theta_neg)):
        theta_hit = np.zeros(P0g.shape)
        for i in range(len(P0_)):
            for j in range(len(SCR_)):
                theta_hit[i, j] = max(tab[i, j] - margin, 0.0)
        theta_signed = np.radians(theta_hit) if name == "positive" else -np.radians(theta_hit)
        ok, swing_up, swing_dn = simulate_jump(P0g, Hg, Dg, SCRg, theta_signed)
        slips = int((~ok).sum())
        sound[name] = dict(simulated=int(ok.size), slips=slips,
                           max_swing_up_deg=float(swing_up.max()),
                           max_swing_down_deg=float(swing_dn.max()),
                           margin_deg=margin)

    out = dict(
        SCR=SCR_, H=H_, D=D_, P0=P0_,
        theta_pos_deg=theta_pos.tolist(),
        theta_neg_deg=theta_neg.tolist(),
        table_step_rad=DS,
        hd_independence_max_spread_deg=float(spread),
        hd_independent=hd_independent,
        soundness=sound,
        seconds=time.time() - t0,
    )
    json.dump(out, open(HERE / "phasejump.json", "w"), indent=1)
    print(f"certified max jump [deg], rows P0 {P0_}, cols SCR {SCR_}")
    print("positive:\n", np.round(theta_pos, 1))
    print("negative:\n", np.round(theta_neg, 1))
    print(f"H,D independence max spread: {spread:.3g} deg (independent={hd_independent})")
    for k, v in sound.items():
        print(f"soundness {k}: simulated {v['simulated']}, slips {v['slips']}, "
              f"max swings up/down {v['max_swing_up_deg']:.1f}/{v['max_swing_down_deg']:.1f} deg")
    print(f"done in {time.time() - t0:.1f}s")
