"""Cell certificates: a certified ride-through time that holds for EVERY (H, D) inside a cell, not just at grid points.

Method (validated integration + branch and bound):
- Parameters H in [h0, h1], D in [d0, d1] are intervals; SCR and the sag depth Vf are fixed per run.
- Fault-on dynamics  d' = W0 w,  w' = (P0 - Pf(d) - D w) / (2H)  are integrated with a first-order validated scheme:
  for each step of length h, find a box B with  x_k + [0, h] f(B) inside B  (a priori enclosure, so the true state
  stays in B for the whole step), then  x_{k+1} in x_k + h f(B).
- Pf over an angle interval [a, b] is enclosed as [min(P(a), P(b)) - L (b - a)/2, max(...) + L (b - a)/2], where L is an
  analytic bound on |dP/d delta| for this limiter model (lipschitz_bound()).
- At every step the certificate is checked on the whole box B (which covers every clearing time inside the step):
  sup W over B < lower bound of W_cr, and B's angle range inside the basin (ds - 2 pi, du).
  W = H w^2 + U(delta) (M = 2H), U from a fine trapezoid table with an explicit error bound.
- If a cell's bound is weak, split it (H and D halves) up to MAX_DEPTH and take the minimum over the children.
Result: CCT_cell[SCR][Hcell][Dcell] = min over sag depths, proved for every (H, D) in the cell at that SCR.
What it does NOT cover: SCR between grid values (SCR is fixed per run), and floating-point rounding (not using
directed rounding; margins are many orders larger than float error).
"""
import json, pathlib, time
import numpy as np
from model import power, equilibria, W0, E, R, XV, IMAX

HERE = pathlib.Path(__file__).parent
S = np.linspace(-np.pi, np.pi, 40001)
DS_ = S[1] - S[0]
MAX_DEPTH = 3
DT = 2e-4
TMAX = 0.25


def lipschitz_bound(Xg, V):
    """Analytic upper bound on |dP/d delta| for the circular-limiter model (see the derivation in RESULTS)."""
    Zmag = abs(complex(R, XV + Xg))
    Xmin = XV + Xg                      # port reactance in saturation is at least the unsaturated reactance
    L_unsat = E * (E + V) / Zmag + E * E / Zmag
    L_sat = E * IMAX + E * E / Zmag + R * E * E / (Zmag * Xmin)
    return 1.05 * max(L_unsat, L_sat)  # 5% extra for safety


def P_enclose(a, b, Vg, Xg, L):
    Pa = power(np.array([a]), Vg, Xg)[0][0]; Pb = power(np.array([b]), Vg, Xg)[0][0]
    pad = L * (b - a) / 2
    return min(Pa, Pb) - pad, max(Pa, Pb) + pad


def idiv(lo, hi, dlo, dhi):  # [lo, hi] / [dlo, dhi], dlo > 0
    c = (lo / dlo, lo / dhi, hi / dlo, hi / dhi)
    return min(c), max(c)


def f_enclose(dl, dh, wl, wh, P0, hl, hh, dml, dmh, Vf, Xg, L):
    Pl, Ph = P_enclose(dl, dh, Vf, Xg, L)
    # D * w over intervals
    dw = (dml * wl, dml * wh, dmh * wl, dmh * wh)
    num_lo = P0 - Ph - max(dw); num_hi = P0 - Pl - min(dw)
    a_lo, a_hi = idiv(num_lo, num_hi, 2 * hl, 2 * hh)
    return W0 * wl, W0 * wh, a_lo, a_hi


def potential_table(P0, Xg):
    f = power(S, 1.0, Xg)[0] - P0
    U = np.concatenate([[0.0], np.cumsum((f[1:] + f[:-1]) / 2) * DS_]) / W0
    ds, du = equilibria(P0, Xg)
    ds, du = float(ds), float(du)
    U = U - np.interp(ds, S, U)
    L = lipschitz_bound(Xg, 1.0)
    eU = L * DS_ * 2 * np.pi / W0                      # trapezoid error bound over the whole range
    slope = (np.abs(f).max()) / W0                     # |U'| bound, for values between table points
    return U, ds, du, eU, slope


def U_sup(U, a, b, eU, slope):
    i0 = max(int(np.floor((a + np.pi) / DS_)), 0); i1 = min(int(np.ceil((b + np.pi) / DS_)), len(S) - 1)
    return U[i0:i1 + 1].max() + eU + slope * DS_


def cell_cct(P0, hl, hh, dml, dmh, SCR, Vf, tab):
    """Certified CCT valid for every (H, D) in [hl, hh] x [dml, dmh]."""
    Xg = 1.0 / SCR
    U, ds, du, eU, slope = tab
    Wcr_lo = float(np.interp(du, S, U)) - eU - slope * DS_
    L = lipschitz_bound(Xg, Vf)
    dl = dh = ds; wl = wh = 0.0
    t = 0.0
    while t < TMAX:
        # a priori enclosure for this step
        fl = f_enclose(dl, dh, wl, wh, P0, hl, hh, dml, dmh, Vf, Xg, L)
        Bdl, Bdh = dl + min(0, DT * fl[0]), dh + max(0, DT * fl[1])
        Bwl, Bwh = wl + min(0, DT * fl[2]), wh + max(0, DT * fl[3])
        for _ in range(30):
            g = f_enclose(Bdl, Bdh, Bwl, Bwh, P0, hl, hh, dml, dmh, Vf, Xg, L)
            nd = (dl + min(0, DT * g[0]), dh + max(0, DT * g[1])); nw = (wl + min(0, DT * g[2]), wh + max(0, DT * g[3]))
            if nd[0] >= Bdl and nd[1] <= Bdh and nw[0] >= Bwl and nw[1] <= Bwh:
                break
            # next candidate: the new reach set, inflated by 10% of its width (plus a tiny absolute pad)
            pd = 0.1 * (nd[1] - nd[0]) + 1e-12; pw = 0.1 * (nw[1] - nw[0]) + 1e-15
            Bdl, Bdh = min(Bdl, nd[0] - pd), max(Bdh, nd[1] + pd)
            Bwl, Bwh = min(Bwl, nw[0] - pw), max(Bwh, nw[1] + pw)
        else:
            return t                                     # enclosure failed: stop certifying here
        # certificate on the whole step box B
        if not (Bdl > ds - 2 * np.pi and Bdh < du):
            return t
        Wsup = hh * max(Bwl ** 2, Bwh ** 2) + U_sup(U, Bdl, Bdh, eU, slope)
        if not Wsup < Wcr_lo:
            return t
        # advance
        dl, dh = dl + DT * g[0], dh + DT * g[1]
        wl, wh = wl + DT * g[2], wh + DT * g[3]
        t += DT
    return TMAX


def bab(P0, hl, hh, dml, dmh, SCR, Vf, tab, target, depth=0):
    """Branch and bound: split until the cell's bound reaches `target` (the corner minimum) or depth runs out."""
    c = cell_cct(P0, hl, hh, dml, dmh, SCR, Vf, tab)
    if c >= target - 1e-9 or depth >= MAX_DEPTH:
        return c, 1
    hm, dm = (hl + hh) / 2, (dml + dmh) / 2
    res, n = [], 1
    for a, b in ((hl, hm), (hm, hh)):
        for c_, d_ in ((dml, dm), (dm, dmh)):
            r, k = bab(P0, a, b, c_, d_, SCR, Vf, tab, target, depth + 1); res.append(r); n += k
    return max(c, min(res)), n


if __name__ == "__main__":
    env = json.load(open(HERE / "envelope.json"))
    SCR_, H_, D_, VF_, P0 = env["SCR"], env["H"], env["D"], env["VF"], env["P0"]
    point = np.array(env["cct"])                         # [SCR][H][D][VF] point certificates
    t0 = time.time()
    cell = np.zeros((len(SCR_), len(H_) - 1, len(D_) - 1, len(VF_)))
    boxes = 0
    for i, scr in enumerate(SCR_):
        tab = potential_table(P0, 1.0 / scr)
        for v, vf in enumerate(VF_):
            for j in range(len(H_) - 1):
                for k in range(len(D_) - 1):
                    corner_min = point[i, j:j + 2, k:k + 2, v].min()
                    cell[i, j, k, v], n = bab(P0, H_[j], H_[j + 1], D_[k], D_[k + 1], scr, vf, tab, corner_min)
                    boxes += n
        print(f"SCR {scr}: done ({time.time() - t0:.0f}s, {boxes} boxes so far)", flush=True)
    env_cell = cell.min(axis=3)
    corner = np.array([[[point[i, j:j + 2, k:k + 2, :].min() for k in range(len(D_) - 1)] for j in range(len(H_) - 1)] for i in range(len(SCR_))])
    ratio = env_cell / np.maximum(corner, 1e-9)
    print(f"cells: {env_cell.size}, proved CCT / corner-minimum heuristic: median {np.median(ratio):.2f}, min {ratio.min():.2f}, max {ratio.max():.2f}")
    print(f"cells where the proved value is below the corner heuristic (the proof is more cautious there; this alone does not show the heuristic was unsafe): {int((env_cell < corner - 1e-6).sum())}")
    json.dump(dict(SCR=SCR_, H=H_, D=D_, VF=VF_, P0=P0, cell=cell.tolist(), env_cell=env_cell.tolist(), corner=corner.tolist(),
                   dt=DT, max_depth=MAX_DEPTH, boxes=boxes, seconds=time.time() - t0), open(HERE / "cells.json", "w"), indent=1)
