"""Soundness check of the 3-D cell proofs (verify/cells3d.py) through the real C guard.

1. Point SCR: random (H, D, SCR) strictly inside proved cells (SCR off grid, Xg = 1/SCR uniform inside a random
   Xg cell), rated power. Guard: hf_guard_admit_range(SCR, SCR, H, D). Simulate at the proved time minus 1 ms, all sags.
2. SCR interval: random SCR estimate and error bound e in [0.02, 0.3]; guard gets [SCR (1 - e), SCR (1 + e)]. The fault
   is simulated at 5 SCR values inside the interval (both ends and 3 random), proved time minus 1 ms, all sags.
3. Derating: random SCR interval and t_req; hf_guard_derate (any (H, D), and a random fixed (H, D)). Simulate at
   random P0 in [p_cell_lo, p_max] and random SCR in the interval, at the proved time minus 1 ms, all sags.
4. Bracket assumption of cells3d.py: at every simulated parameter point, the model's own ds lies in the box's
   initial angle interval and its du is at or above the box's u_lo.
Any slip is a soundness failure. Saved to bench/cell3d_soundness.json.
"""
import ctypes, json, math, pathlib, sys, time
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "verify"))
from model import simulate, equilibria

A = json.load(open(HERE.parent / "verify" / "cells3d.json"))
B = json.load(open(HERE.parent / "verify" / "cells3d_p0.json"))
H_, D_, VF = A["H"], A["D"], A["VF"]
XA, XB, PE = np.array(A["x_edges"]), np.array(B["x_edges"]), np.array(B["p_edges"])


class Dec(ctypes.Structure):
    _fields_ = [("admitted", ctypes.c_int), ("cct_lb", ctypes.c_float), ("proved", ctypes.c_int)]


class Der(ctypes.Structure):
    _fields_ = [("proved", ctypes.c_int), ("p_max", ctypes.c_float), ("p_cell_lo", ctypes.c_float),
                ("H", ctypes.c_float), ("D", ctypes.c_float), ("cct_lb", ctypes.c_float)]


lib = ctypes.CDLL(str(HERE.parent / "guard" / "holdfast_guard.dll"))
f = ctypes.c_float
lib.hf_guard_admit_range.restype = Dec; lib.hf_guard_admit_range.argtypes = [f, f, f, f, f]
lib.hf_guard_derate.restype = Der; lib.hf_guard_derate.argtypes = [f, f, f, f, f, f]
rng = np.random.default_rng(0)


def interior(lo, hi, frac=0.98):
    m = (lo + hi) / 2; h = (hi - lo) / 2 * frac
    return float(rng.uniform(m - h, m + h))


def brackets_ok(P0, scr, table, edges, pidx=None):
    """Model ds in [d0_lo, d0_hi] and model du >= u_lo of the Xg cell (and P0 cell) that contains the point."""
    ds, du = equilibria(P0, 1.0 / scr)
    bad = 0
    nx = len(edges) - 1
    for n in range(len(scr)):
        x = 1.0 / scr[n]
        i = int(np.clip(np.searchsorted(edges, x) - 1, 0, nx - 1))
        b = table["brackets"][(0 if pidx is None else pidx[n]) * nx + i]
        if b is None or not (b["d0_lo"] <= ds[n] <= b["d0_hi"] and du[n] >= b["u_lo"]):
            bad += 1
    return bad


def sim_check(P0, H, D, scr, cct):
    """Simulate every sag at cct - 1 ms. Returns (tested, slipped)."""
    tf = np.maximum(np.asarray(cct) - 1e-3, 0.0)
    tested = slipped = 0
    for vf in VF:
        ok, _ = simulate(P0, H, D, scr, np.full(len(H), vf), tf, T=4.0)
        m = tf > 0
        tested += int(m.sum()); slipped += int((~ok & m).sum())
    return tested, slipped


t0 = time.time()
out = {}

# 1. point SCR, rated power
N1 = 1000
rows = []
for _ in range(N1):
    i = int(rng.integers(len(XA) - 1))
    x = interior(XA[i], XA[i + 1]); s = 1.0 / x
    h = interior(H_[0], H_[-1], 1.0); d = interior(D_[0], D_[-1], 1.0)
    dec = lib.hf_guard_admit_range(s, s, h, d, 0.0)
    rows.append((s, h, d, dec.cct_lb, dec.proved))
P = np.array(rows)
te, sl = sim_check(1.0, P[:, 1], P[:, 2], P[:, 0], P[:, 3])
out["point_scr"] = dict(samples=N1, all_proved=bool(P[:, 4].all()), faults_simulated=te, slipped=sl,
                        median_proved_cct_ms=float(np.median(P[:, 3]) * 1e3),
                        scr_min=float(P[:, 0].min()), scr_max=float(P[:, 0].max()),
                        bracket_violations=brackets_ok(np.ones(N1), P[:, 0], A, XA))
print("point", out["point_scr"], f"{time.time() - t0:.0f}s", flush=True)

# 2. SCR interval
N2 = 300
rows = []; sims = []
for _ in range(N2):
    s = float(np.exp(rng.uniform(np.log(1.6), np.log(30.0)))); e = float(rng.uniform(0.02, 0.3))
    lo, hi = s * (1 - e), s * (1 + e)
    h = interior(H_[0], H_[-1], 1.0); d = interior(D_[0], D_[-1], 1.0)
    dec = lib.hf_guard_admit_range(lo, hi, h, d, 0.0)
    rows.append((s, e, lo, hi, h, d, dec.cct_lb, dec.proved))
    if dec.proved:
        for sv in [lo, hi] + list(rng.uniform(lo, hi, 3)):
            sims.append((float(sv), h, d, dec.cct_lb))
R2 = np.array(rows); S2 = np.array(sims)
te, sl = sim_check(1.0, S2[:, 1], S2[:, 2], S2[:, 0], S2[:, 3])
out["scr_interval"] = dict(samples=N2, proved=int(R2[:, 7].sum()), rejected_below_table=int((R2[:, 2] < 1.5).sum()),
                           faults_simulated=te, slipped=sl, median_proved_cct_ms=float(np.median(R2[R2[:, 7] > 0, 6]) * 1e3),
                           bracket_violations=brackets_ok(np.ones(len(S2)), S2[:, 0], A, XA))
print("interval", out["scr_interval"], f"{time.time() - t0:.0f}s", flush=True)

# 3. derating
N3 = 300
res = {}
for mode in ("any_HD", "fixed_HD"):
    rows = []; sims = []
    for _ in range(N3):
        s = float(np.exp(rng.uniform(np.log(1.6), np.log(30.0)))); e = float(rng.uniform(0.0, 0.2))
        lo, hi = max(s * (1 - e), 1.5), s * (1 + e)
        t_req = float(rng.uniform(0.01, 0.15))
        hq, dq = (0.0, 0.0) if mode == "any_HD" else (interior(H_[0], H_[-1], 1.0), interior(D_[0], D_[-1], 1.0))
        r = lib.hf_guard_derate(lo, hi, 1.0, hq, dq, t_req)
        rows.append((lo, hi, t_req, r.proved, r.p_max, r.p_cell_lo, r.H, r.D, r.cct_lb))
        if r.proved:
            for _k in range(3):
                pv = float(rng.uniform(r.p_cell_lo, r.p_max)); sv = float(rng.uniform(lo, hi))
                sims.append((pv, r.H, r.D, sv, r.cct_lb, r.p_cell_lo))
    R3 = np.array(rows); S3 = np.array(sims)
    te, sl = sim_check(S3[:, 0], S3[:, 1], S3[:, 2], S3[:, 3], S3[:, 4])
    pidx = [int(np.searchsorted(PE, pl + 1e-6) - 1) for pl in S3[:, 5]]
    pm = R3[R3[:, 3] > 0, 4]
    res[mode] = dict(requests=N3, proved=int(R3[:, 3].sum()), derated_below_1=int((pm < 1.0).sum()),
                     p_max_median=float(np.median(pm)) if len(pm) else None, p_max_min=float(pm.min()) if len(pm) else None,
                     faults_simulated=te, slipped=sl, bracket_violations=brackets_ok(S3[:, 0], S3[:, 3], B, XB, pidx))
    print("derate", mode, res[mode], f"{time.time() - t0:.0f}s", flush=True)
out["derate"] = res

# 4. P0 table directly: random (P0, SCR, H, D) strictly inside table-B cells, table value from the JSON
N4 = 1000
cb = np.array(B["env_cell"])                       # [p][x][H-1][D-1]
rows = []
for _ in range(N4):
    pc = int(rng.integers(len(PE) - 1)); xi = int(rng.integers(len(XB) - 1))
    j = int(rng.integers(len(H_) - 1)); k = int(rng.integers(len(D_) - 1))
    rows.append((interior(PE[pc], PE[pc + 1]), 1.0 / interior(XB[xi], XB[xi + 1]), interior(H_[j], H_[j + 1]),
                 interior(D_[k], D_[k + 1]), cb[pc, xi, j, k], pc))
R4 = np.array(rows)
te, sl = sim_check(R4[:, 0], R4[:, 2], R4[:, 3], R4[:, 1], R4[:, 4])
out["p0_table"] = dict(samples=N4, faults_simulated=te, slipped=sl, median_proved_cct_ms=float(np.median(R4[:, 4]) * 1e3),
                       bracket_violations=brackets_ok(R4[:, 0], R4[:, 1], B, XB, R4[:, 5].astype(int)))
print("p0 table", out["p0_table"], flush=True)

out["total_faults_simulated"] = int(out["point_scr"]["faults_simulated"] + out["scr_interval"]["faults_simulated"]
                                    + sum(v["faults_simulated"] for v in res.values()) + out["p0_table"]["faults_simulated"])
out["total_slipped"] = int(out["point_scr"]["slipped"] + out["scr_interval"]["slipped"]
                           + sum(v["slipped"] for v in res.values()) + out["p0_table"]["slipped"])
out["seconds"] = time.time() - t0
json.dump(out, open(HERE / "cell3d_soundness.json", "w"), indent=1)
print(json.dumps(dict(total_faults_simulated=out["total_faults_simulated"], total_slipped=out["total_slipped"])))
