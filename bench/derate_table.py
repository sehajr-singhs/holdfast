"""Query the compiled guard for the certified active-power ceiling and the rated-power coverage.

For each SCR interval (the grid intervals and +-10% / +-20% bands around the grid values) and each required
ride-through time, record what hf_guard_admit_range (rated power, cheapest admitted (H, D)) and hf_guard_derate
(any (H, D)) return. Saved to bench/derate_table.json.
"""
import ctypes, json, pathlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
env = json.load(open(HERE.parent / "verify" / "envelope.json"))
H_, D_ = env["H"], env["D"]


class Dec(ctypes.Structure):
    _fields_ = [("admitted", ctypes.c_int), ("cct_lb", ctypes.c_float), ("proved", ctypes.c_int)]


class Der(ctypes.Structure):
    _fields_ = [("proved", ctypes.c_int), ("p_max", ctypes.c_float), ("p_cell_lo", ctypes.c_float),
                ("H", ctypes.c_float), ("D", ctypes.c_float), ("cct_lb", ctypes.c_float)]


lib = ctypes.CDLL(str(HERE.parent / "guard" / "holdfast_guard.dll"))
f = ctypes.c_float
lib.hf_guard_admit_range.restype = Dec; lib.hf_guard_admit_range.argtypes = [f, f, f, f, f]
lib.hf_guard_derate.restype = Der; lib.hf_guard_derate.argtypes = [f, f, f, f, f, f]

T_REQ = [0.02, 0.04, 0.08, 0.15]
INTERVALS = [(1.5, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 10.0), (10.0, float("inf"))]
for s in (2.0, 3.0, 5.0, 10.0):
    INTERVALS += [(s * 0.9, s * 1.1), (s * 0.8, s * 1.2)]

rows = []
for lo, hi in INTERVALS:
    for t in T_REQ:
        best = None
        for h in H_:                       # cheapest grid (H, D) admitted at rated power over the whole interval
            for d in D_:
                r = lib.hf_guard_admit_range(lo, hi, h, d, t)
                if r.admitted and best is None:
                    best = dict(H=h, D=d, cct_lb=float(r.cct_lb))
        der = lib.hf_guard_derate(lo, hi, 1.0, 0.0, 0.0, t)
        rows.append(dict(scr_lo=lo, scr_hi=(None if hi == float("inf") else hi), t_req=t, rated_admitted=best,
                         derate=dict(proved=bool(der.proved), p_max=float(der.p_max), p_cell_lo=float(der.p_cell_lo),
                                     H=float(der.H), D=float(der.D), cct_lb=float(der.cct_lb))))
        print(lo, hi, t, best, rows[-1]["derate"])

# proved 3-D value vs the legacy snap-down value (not proved) at off-grid SCR, rated power
class Prop(ctypes.Structure):
    _fields_ = [("scr_est", ctypes.c_float), ("scr_rel_err", ctypes.c_float), ("H", ctypes.c_float), ("D", ctypes.c_float)]


lib.hf_guard_admit_snap.restype = Dec; lib.hf_guard_admit_snap.argtypes = [ctypes.POINTER(Prop), ctypes.c_float]
rng = np.random.default_rng(1)
ratio = []
lower = 0
above_by_band = {"1.5-2": 0, "2-10": 0}
for _ in range(2000):
    s = float(np.exp(rng.uniform(np.log(1.5), np.log(10.0)))); h = float(rng.uniform(0.5, 8.0)); d = float(rng.uniform(5.0, 40.0))
    a = lib.hf_guard_admit_snap(ctypes.byref(Prop(s, 0.0, h, d)), 0.0).cct_lb
    b = lib.hf_guard_admit_range(s, s, h, d, 0.0).cct_lb
    ratio.append(b / a); lower += int(b < a)
    if b > a:
        above_by_band["1.5-2" if s < 2.0 else "2-10"] += 1
ratio = np.array(ratio)
cmp = dict(samples=2000, scr_range=[1.5, 10.0], proved_over_snap_median=float(np.median(ratio)),
           proved_over_snap_min=float(ratio.min()), proved_over_snap_max=float(ratio.max()), proved_below_snap=int(lower), proved_above_snap_by_scr_band=above_by_band)
print(cmp)
json.dump(dict(t_req=T_REQ, rows=rows, proved_vs_snap=cmp), open(HERE / "derate_table.json", "w"), indent=1)
