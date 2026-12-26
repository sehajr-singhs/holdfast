"""Simulated critical clearing time on the full nonlinear fleet model (batched scan, then two refinements).

A case is a dict: P0 (N,), H (N,), D (N,), x0 (4N,) pre-fault equilibrium, fault (Zf, Vthf), post-fault (Zp, Vthp).
sim_cct() scans durations on a coarse grid, then refines the first failing bracket twice. Returned (lo, hi): lo rode
through and hi failed (hi = inf if every tested duration up to tmax rode through). Ride-through criterion: see
fleet_model.simulate (no angle deviation above pi, every angle deviation below 0.3 rad over the last second).
"""
import os
import numpy as np
import fleet_model as fm
T_SIM = float(os.environ.get('FLEET_T', '8.0'))


def run_pairs(cases, pairs, T=None, dt=2.5e-4):
    """pairs: list of (case index, fault duration). Returns ok (bool array) in the same order."""
    T = T_SIM if T is None else T
    B = len(pairs); N = cases[0]["H"].shape[0]
    xs = np.zeros((B, 4 * N)); P0 = np.zeros((B, N)); H = np.zeros((B, N)); D = np.zeros((B, N))
    Zf = np.zeros((B, N, N), complex); Vf = np.zeros((B, N), complex); Zp = np.zeros((B, N, N), complex); Vp = np.zeros((B, N), complex)
    Tf = np.zeros(B)
    for b, (i, t) in enumerate(pairs):
        c = cases[i]
        xs[b] = c["x0"]; P0[b] = c["P0"]; H[b] = c["H"]; D[b] = c["D"]
        Zf[b] = c["Zf"]; Vf[b] = c["Vthf"]; Zp[b] = c["Zp"]; Vp[b] = c["Vthp"]; Tf[b] = t
    ok, mx, last = fm.simulate(xs, P0, H, D, Zf, Vf, Zp, Vp, Tf, T=T, dt=dt)
    return ok


def sim_cct(cases, tmax=0.4, coarse=0.02, res=0.001, T=None, dt=2.5e-4, chunk=2000):
    def run(pairs):
        out = []
        for s in range(0, len(pairs), chunk):
            out.append(run_pairs(cases, pairs[s:s + chunk], T, dt))
        return np.concatenate(out) if out else np.zeros(0, bool)
    nc = len(cases)
    durs = np.arange(coarse, tmax + 1e-9, coarse)
    pairs = [(i, t) for i in range(nc) for t in durs]
    ok = run(pairs).reshape(nc, len(durs))
    lo = np.zeros(nc); hi = np.full(nc, np.inf)
    for i in range(nc):
        bad = np.where(~ok[i])[0]
        if len(bad) == 0:
            lo[i] = durs[-1]
        else:
            lo[i] = durs[bad[0] - 1] if bad[0] > 0 else 0.0; hi[i] = durs[bad[0]]
    for step in (coarse / 10, res):
        todo = [i for i in range(nc) if np.isfinite(hi[i]) and hi[i] - lo[i] > step + 1e-12]
        if not todo: continue
        K = int(round((hi[todo[0]] - lo[todo[0]]) / step)) - 1
        cand = np.arange(1, K + 1) * step
        pairs = [(i, lo[i] + c) for i in todo for c in cand]
        okm = run(pairs).reshape(len(todo), K)
        for j, i in enumerate(todo):
            bad = np.where(~okm[j])[0]
            if len(bad) == 0:
                lo[i] = lo[i] + cand[-1]
            else:
                hi[i] = lo[i] + cand[bad[0]]; lo[i] = lo[i] + (cand[bad[0] - 1] if bad[0] > 0 else 0.0)
    return lo, hi
