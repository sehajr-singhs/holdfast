"""How conservative the 3-D cell proof is: proved time (C guard, one SCR value, rated power) against the simulated
critical clearing time (scan of fault durations in 5 ms steps, all three sags, minimum over sags).
300 random off-grid (SCR, H, D). Saved to bench/cell3d_tightness.json."""
import ctypes, json, pathlib, sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "verify"))
from model import simulate

A = json.load(open(HERE.parent / "verify" / "cells3d.json"))
XA, VF = np.array(A["x_edges"]), A["VF"]


class Dec(ctypes.Structure):
    _fields_ = [("admitted", ctypes.c_int), ("cct_lb", ctypes.c_float), ("proved", ctypes.c_int)]


lib = ctypes.CDLL(str(HERE.parent / "guard" / "holdfast_guard.dll"))
f = ctypes.c_float
lib.hf_guard_admit_range.restype = Dec; lib.hf_guard_admit_range.argtypes = [f, f, f, f, f]
rng = np.random.default_rng(2)
N = 300
X = np.array([rng.uniform(XA[i], XA[i + 1]) for i in rng.integers(len(XA) - 1, size=N)])
S, Hs, Ds = 1.0 / X, rng.uniform(0.5, 8.0, N), rng.uniform(5.0, 40.0, N)
proved = np.array([lib.hf_guard_admit_range(s, s, h, d, 0.0).cct_lb for s, h, d in zip(S, Hs, Ds)])
G = [np.repeat(a[:, None], len(VF), 1) for a in (S, Hs, Ds)]
V = np.tile(np.array(VF), (N, 1))
alive = np.ones((N, len(VF)), bool); true = np.zeros((N, len(VF)))
STEP, TOP = 0.005, 0.4
for T_ in np.arange(STEP, TOP + 1e-9, STEP):
    ok, _ = simulate(1.0, G[1], G[2], G[0], V, np.full(V.shape, T_))
    alive &= ok
    true = np.where(alive, T_, true)
    if not alive.any():
        break
tmin = true.min(axis=1)
m = tmin >= 0.05
ratio = proved / np.maximum(tmin, 1e-9)
out = dict(samples=N, scan_step_s=STEP, scan_top_s=TOP, proved_over_true_median=float(np.median(ratio[tmin > 0])),
           proved_over_true_min=float(ratio[tmin > 0].min()), proved_over_true_max=float(ratio[tmin > 0].max()),
           where_true_at_least_50ms=dict(count=int(m.sum()), median=float(np.median(ratio[m])) if m.any() else None),
           true_cct_zero=int((tmin == 0).sum()), proved_above_true=int((proved > tmin + STEP).sum()))
json.dump(out, open(HERE / "cell3d_tightness.json", "w"), indent=1)
print(out)
