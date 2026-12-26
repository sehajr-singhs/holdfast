"""Box certificates with SCR (and optionally pre-fault power P0) as interval dimensions.

A box is  H in [hl, hh] x D in [dl, dh] x Xg in [xl, xh] x P0 in [pl, ph],  with Xg = 1 / SCR (so an SCR interval
[s_lo, s_hi] is Xg in [1/s_hi, 1/s_lo]; s_hi = inf gives Xg down to 0). The sag depth Vf is fixed per run.
The proved time T means: for EVERY parameter point in the box and every fault of length t <= T, the post-fault
angle never reaches u_lo, a point below the unstable equilibrium of every member of the box.

Same certificate as verify/cells.py, extended to interval Xg and P0:
- Power enclosure over an angle interval [a, b] and a reactance interval [xl, xh]: evaluate P at the corners and
  pad by  Ld (b - a) / 2 + LX (xh - xl) / 2.  Ld is the angle Lipschitz bound of cells.lipschitz_bound (decreasing
  in Xg, so taken at xl). LX bounds |dP/dXg|: unsaturated, |dP/dXg| <= E |I| / |Z| <= E IMAX / |Z|; saturated, P does
  not depend on Xg; P is continuous across the switch. So LX = 1.05 E IMAX / |R + j (XV + xl)|.
- Post-fault energy with reference u_lo:  W = H w^2 + V(delta),  V(delta) = -(1/W0) int_delta^u_lo (P(s) - P0) ds.
  dW/dt = -D w^2 <= 0 for every member. If sup W < 0 at clearing, delta can never reach u_lo afterwards.
  V is bounded above by G(delta) = -(1/W0) int_delta^u_lo g(s) ds, with g a piecewise constant lower bound of
  P(s; Xg) - P0 over the whole box (fine angle table, Xg sliced). G is piecewise linear, so its max on an angle box
  is the max over the table points that bracket it.
- u_lo: the last coarse-grid point of a run where g > 0 that starts at ds_hi. So P - P0 > 0 on [ds_hi, u_lo] for
  every member and u_lo is at or below the model's (coarse-grid) unstable equilibrium du.
- Initial state: w = 0, delta in [ds_lo - 2 pi / 8000, ds_hi]. ds_lo: P - P0 < 0 for every member on [-0.5, ds_lo];
  ds_hi: P - P0 > 0 for every member there. The 2 pi / 8000 covers the model's grid rounding of ds (model.equilibria).
- Fault-on dynamics: first-order validated integration (a priori box, then Euler step on that box), as in cells.py,
  with P0 and Xg intervals in the right-hand side.
Assumption (not proved, checked by sampling in the soundness script): each member's P - P0 has a single up-crossing
between -0.5 and ds_hi (no second equilibrium pair inside the bracket). Floating-point rounding is not directed.
"""
import math
import numpy as np
from model import power, W0, E, R, XV, IMAX
from cells import lipschitz_bound

S = np.linspace(-np.pi, np.pi, 40001)
DS_ = S[1] - S[0]
COARSE = 2 * np.pi / 8000          # model.equilibria grid step
DT = 2e-4
TMAX = 0.25
NX_POT = 64                        # Xg slices for the potential table
NX_FLT = 4                         # Xg slices for the fault-on power enclosure


def pw(d, V, X):
    """Scalar version of model.power (same formulas), much faster than numpy on one element."""
    c = math.cos(d); s = math.sin(d)
    dr = E * c - V; di = E * s
    zi = XV + X
    den = R * R + zi * zi
    ir = (dr * R + di * zi) / den; ii = (di * R - dr * zi) / den
    if ir * ir + ii * ii > IMAX * IMAX:
        xt = math.sqrt(max((dr * dr + di * di) / (IMAX * IMAX) - R * R, 0.0))
        den = R * R + xt * xt
        ir = (dr * R + di * xt) / den; ii = (di * R - dr * xt) / den
    return E * (c * ir + s * ii)


def lip_x(xl):
    return 1.05 * E * IMAX / abs(complex(R, XV + xl))


def P_enclose(a, b, V, xl, xh, Ld, Lx):
    if xh > xl:
        n = NX_FLT
        xs = [xl + (xh - xl) * i / n for i in range(n + 1)]
    else:
        n = 1; xs = [xl]
    vals = [pw(a, V, x) for x in xs] + [pw(b, V, x) for x in xs]
    pad = Ld * (b - a) / 2 + Lx * (xh - xl) / (2 * n)
    return min(vals) - pad, max(vals) + pad


def f_enclose(dl, dh, wl, wh, pl, ph, hl, hh, dml, dmh, V, xl, xh, Ld, Lx):
    Pl, Ph = P_enclose(dl, dh, V, xl, xh, Ld, Lx)
    dw = (dml * wl, dml * wh, dmh * wl, dmh * wh)
    num_lo = pl - Ph - max(dw); num_hi = ph - Pl - min(dw)
    c = (num_lo / (2 * hl), num_lo / (2 * hh), num_hi / (2 * hl), num_hi / (2 * hh))
    return W0 * wl, W0 * wh, min(c), max(c)


def potential_box(xl, xh, pl, ph):
    """Rigorous post-fault data for the (Xg, P0) box. Returns None if the bracket cannot be found."""
    n = NX_POT if xh > xl else 1
    xs = np.linspace(xl, xh, n + 1) if xh > xl else np.array([xl])
    Pn = np.array([power(S, 1.0, x)[0] for x in xs])          # [node, angle]
    Ld = lipschitz_bound(xl, 1.0); Lx = lip_x(xl)
    c4lo = np.minimum(Pn[:, :-1], Pn[:, 1:]); c4hi = np.maximum(Pn[:, :-1], Pn[:, 1:])
    if n > 1:
        c4lo = np.minimum(c4lo[:-1], c4lo[1:]); c4hi = np.maximum(c4hi[:-1], c4hi[1:])
    padx = Lx * (xh - xl) / (2 * n) if n > 1 else 0.0
    g = c4lo.min(axis=0) - Ld * DS_ / 2 - padx - ph          # lower bound of P - P0 on each angle interval
    gh = c4hi.max(axis=0) + Ld * DS_ / 2 + padx - pl         # upper bound
    a = int(np.searchsorted(S, -0.5)) - 1                      # interval containing -0.5
    if gh[a] >= 0:
        return None
    j = a
    while j < len(g) and gh[j] < 0:
        j += 1
    m = j
    while m < len(g) and not g[m] > 0:
        m += 1
    q = m
    while q < len(g) and g[q] > 0:
        q += 1
    if m >= len(g) or q == m:
        return None
    ds_lo, ds_hi = S[j], S[m]
    u = S[q]
    u_lo = -np.pi + np.floor((u + np.pi) / COARSE + 1e-9) * COARSE
    iu = int(np.floor((u_lo + np.pi) / DS_ + 1e-6))
    while S[iu] > u_lo:
        iu -= 1
    if iu <= m:
        return None
    # G at table points i <= iu: G[i] = -(1/W0) sum_{k=i}^{iu-1} g[k] DS_
    G = np.full(len(S), np.inf)
    tail = np.concatenate([np.cumsum(g[:iu][::-1])[::-1], [0.0]])
    G[:iu + 1] = -tail * DS_ / W0
    return dict(G=G, iu=iu, u_lo=float(S[iu]), ds_lo=float(ds_lo), ds_hi=float(ds_hi),
                d0_lo=float(ds_lo - COARSE - DS_), d0_hi=float(ds_hi))


def G_sup(pot, a, b):
    i0 = max(int(np.floor((a + np.pi) / DS_)), 0); i1 = int(np.ceil((b + np.pi) / DS_))
    if i1 > pot["iu"]:
        return np.inf
    return float(pot["G"][i0:i1 + 1].max())


def box_cct(hl, hh, dml, dmh, xl, xh, pl, ph, Vf, pot):
    """Proved ride-through time for every member of the box at sag depth Vf."""
    if pot is None:
        return 0.0
    Ld = lipschitz_bound(xl, Vf); Lx = lip_x(xl)
    dl, dh = pot["d0_lo"], pot["d0_hi"]; wl = wh = 0.0
    u_lo = pot["u_lo"]; low = pot["ds_lo"] - 2 * np.pi
    t = 0.0; k = 0
    while t < TMAX - 1e-12:
        fl = f_enclose(dl, dh, wl, wh, pl, ph, hl, hh, dml, dmh, Vf, xl, xh, Ld, Lx)
        Bdl, Bdh = dl + min(0, DT * fl[0]), dh + max(0, DT * fl[1])
        Bwl, Bwh = wl + min(0, DT * fl[2]), wh + max(0, DT * fl[3])
        for _ in range(30):
            g = f_enclose(Bdl, Bdh, Bwl, Bwh, pl, ph, hl, hh, dml, dmh, Vf, xl, xh, Ld, Lx)
            nd = (dl + min(0, DT * g[0]), dh + max(0, DT * g[1])); nw = (wl + min(0, DT * g[2]), wh + max(0, DT * g[3]))
            if nd[0] >= Bdl and nd[1] <= Bdh and nw[0] >= Bwl and nw[1] <= Bwh:
                break
            pd = 0.1 * (nd[1] - nd[0]) + 1e-12; pw_ = 0.1 * (nw[1] - nw[0]) + 1e-15
            Bdl, Bdh = min(Bdl, nd[0] - pd), max(Bdh, nd[1] + pd)
            Bwl, Bwh = min(Bwl, nw[0] - pw_), max(Bwh, nw[1] + pw_)
        else:
            return t
        if not (Bdl > low and Bdh < u_lo):
            return t
        Wsup = hh * max(Bwl ** 2, Bwh ** 2) + G_sup(pot, Bdl, Bdh)
        if not Wsup < 0.0:
            return t
        dl, dh = dl + DT * g[0], dh + DT * g[1]
        wl, wh = wl + DT * g[2], wh + DT * g[3]
        k += 1; t = k * DT
    return TMAX


_KERN = None


def kernel():
    """The C port of box_cct (cellkern.c), or None if it is not built."""
    global _KERN
    if _KERN is None:
        import ctypes, pathlib, sys as _sys
        here = pathlib.Path(__file__).parent
        lib = here / ("cellkern.dll" if _sys.platform == "win32" else "cellkern.so")
        if not lib.exists():
            _KERN = False
        else:
            k = ctypes.CDLL(str(lib))
            d, i = ctypes.c_double, ctypes.c_int
            k.box_cct.restype = d
            k.box_cct.argtypes = [d] * 9 + [ctypes.POINTER(d), i, d, d, d, d, d, d, d, i, d, d, d, d, d, d, d]
            _KERN = k
    return _KERN or None


def box_cct_c(hl, hh, dml, dmh, xl, xh, pl, ph, Vf, pot):
    """Same as box_cct, computed by cellkern.c."""
    import ctypes
    if pot is None:
        return 0.0
    k = kernel()
    if "Gc" not in pot:
        pot["Gc"] = np.ascontiguousarray(pot["G"], dtype=np.float64)
    Gp = pot["Gc"].ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    return k.box_cct(hl, hh, dml, dmh, xl, xh, pl, ph, Vf, Gp, pot["iu"], DS_, pot["u_lo"], pot["ds_lo"] - 2 * np.pi,
                     pot["d0_lo"], pot["d0_hi"], lipschitz_bound(xl, Vf), lip_x(xl), NX_FLT, DT, TMAX,
                     E, R, XV, IMAX, W0)


BOX = box_cct                      # set to box_cct_c by the driver when the kernel is built


def bab(hl, hh, dml, dmh, xl, xh, pl, ph, Vf, pot, max_depth, depth=0, c=None):
    """Split H and D in halves up to max_depth; the cell value is max(own bound, min over children)."""
    box_cct = BOX
    if c is None:
        c = box_cct(hl, hh, dml, dmh, xl, xh, pl, ph, Vf, pot)
    if depth >= max_depth or c >= TMAX - 1e-12:      # at the cap no child can do better
        return c, 1
    hm, dm = (hl + hh) / 2, (dml + dmh) / 2
    kids = [(a, b, e, f) for a, b in ((hl, hm), (hm, hh)) for e, f in ((dml, dm), (dm, dmh))]
    vals = [box_cct(a, b, e, f, xl, xh, pl, ph, Vf, pot) for a, b, e, f in kids]
    if min(vals) <= c + 1e-12:
        return c, 5
    res, n = [], 5
    for k, v in zip(kids, vals):
        r, m = bab(*k, xl, xh, pl, ph, Vf, pot, max_depth, depth + 1, v); res.append(r); n += m
    return max(c, min(res)), n


# ---------------------------------------------------------------------------------------------------------------
# Tables. SCR grid intervals [1.5, 2], [2, 3], [3, 5], [5, 10], [10, inf) are cut into sub-cells uniform in Xg.
# Each proof is run on the cell inflated by a relative 1e-6 in Xg (and 1e-6 absolute in P0), so float32 edges and the
# guard's float arithmetic stay inside the proved set.
SCR_GRID = [1.5, 2.0, 3.0, 5.0, 10.0]
H_ = [0.5, 1.0, 2.0, 4.0, 8.0]
D_ = [5.0, 10.0, 20.0, 40.0]
VF_ = [0.05, 0.3, 0.5]
INFL = 1e-6


def x_edges(nsub):
    xg = [1.0 / s for s in SCR_GRID] + [0.0]
    xg = xg[::-1]                                            # ascending: 0, 0.1, 0.2, 0.333, 0.5, 0.667
    out = [0.0]
    for a, b in zip(xg[:-1], xg[1:]):
        out += [a + (b - a) * k / nsub for k in range(1, nsub + 1)]
    return out


def task(args):
    """One (Xg cell, P0 cell): every (H, D) cell and every sag depth."""
    global BOX
    xl, xh, pl, ph, max_depth, impl = args
    BOX = box_cct_c if impl == "c" else box_cct
    xl_, xh_ = xl * (1 - INFL), xh * (1 + INFL)
    pl_, ph_ = (pl - INFL, ph + INFL) if ph > pl else (pl, ph)
    pot = potential_box(xl_, xh_, pl_, ph_)
    out = np.zeros((len(H_) - 1, len(D_) - 1, len(VF_))); boxes = 0
    for j in range(len(H_) - 1):
        for k in range(len(D_) - 1):
            for v, vf in enumerate(VF_):
                out[j, k, v], n = bab(H_[j], H_[j + 1], D_[k], D_[k + 1], xl_, xh_, pl_, ph_, vf, pot, max_depth)
                boxes += n
    bracket = None if pot is None else dict(d0_lo=pot["d0_lo"], d0_hi=pot["d0_hi"], u_lo=pot["u_lo"])
    return out.tolist(), boxes, bracket


if __name__ == "__main__":
    import json, pathlib, sys, time
    from multiprocessing import Pool
    HERE = pathlib.Path(__file__).parent
    which = sys.argv[1] if len(sys.argv) > 1 else "A"
    impl = "c" if kernel() is not None and "--python" not in sys.argv else "python"
    if which == "check":                   # C kernel vs Python reference on random boxes
        rng = np.random.default_rng(0); xe = x_edges(16); same = 0; n = 0; worst = 0.0; t0 = time.time()
        for _ in range(60):
            i = int(rng.integers(len(xe) - 1)); xl, xh = xe[i], xe[i + 1]
            pl, ph = (1.0, 1.0) if rng.random() < 0.5 else (lambda p: (p, p + 0.05))(float(rng.choice([0.2, 0.5, 0.75, 0.95])))
            pot = potential_box(xl, xh, pl, ph)
            for _k in range(6):
                j = int(rng.integers(4)); kk = int(rng.integers(3)); vf = float(rng.choice(VF_))
                h0, h1 = sorted(rng.uniform(H_[j], H_[j + 1], 2)); d0, d1 = sorted(rng.uniform(D_[kk], D_[kk + 1], 2))
                a = box_cct(h0, h1, d0, d1, xl, xh, pl, ph, vf, pot); b = box_cct_c(h0, h1, d0, d1, xl, xh, pl, ph, vf, pot)
                n += 1; same += int(a == b); worst = max(worst, abs(a - b))
        out = dict(boxes=n, identical=same, max_abs_diff=worst, seconds=time.time() - t0)
        json.dump(out, open(HERE / "cellkern_check.json", "w"), indent=1); print(out); sys.exit(0)
    if which == "A":                       # rated power P0 = 1.0, fine SCR cells
        nsub, depth, p_edges, name = 16, 3, None, "cells3d.json"
    else:                                  # P0 cells for the derating table
        nsub, depth, name = 16, 2, "cells3d_p0.json"
        p_edges = [0.2, 0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0]
    if "--out" in sys.argv:
        name = sys.argv[sys.argv.index("--out") + 1]
    xe = x_edges(nsub)
    pcells = [(1.0, 1.0)] if p_edges is None else list(zip(p_edges[:-1], p_edges[1:]))
    jobs = [(xe[i], xe[i + 1], pl, ph, depth, impl) for pl, ph in pcells for i in range(len(xe) - 1)]
    t0 = time.time()
    with Pool(8) as pool:
        res = []
        for r in pool.imap(task, jobs, chunksize=1):
            res.append(r)
            if len(res) % 20 == 0:
                print(f"{len(res)}/{len(jobs)} ({time.time() - t0:.0f}s)", flush=True)
    nx = len(xe) - 1
    cell = np.array([r[0] for r in res]).reshape(len(pcells), nx, len(H_) - 1, len(D_) - 1, len(VF_))
    out = dict(x_edges=xe, scr_edges=[(1.0 / x if x > 0 else None) for x in xe], H=H_, D=D_, VF=VF_,
               p_edges=p_edges, P0=(1.0 if p_edges is None else None), inflation=INFL, impl=impl, dt=DT, tmax=TMAX,
               max_depth=depth, nsub=nsub, boxes=int(sum(r[1] for r in res)), seconds=time.time() - t0,
               brackets=[r[2] for r in res],
               cell=(cell[0] if p_edges is None else cell).tolist(),
               env_cell=(cell[0].min(axis=-1) if p_edges is None else cell.min(axis=-1)).tolist())
    json.dump(out, open(HERE / name, "w"), indent=1)
    print(f"wrote {name}: {cell.size} values, {out['boxes']} boxes, {out['seconds']:.0f}s")
