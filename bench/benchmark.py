"""Closed-loop benchmark: fixed tuning vs adaptive tuning without a guard vs adaptive tuning with the Holdfast guard.

Setting (illustrative): each site has a grid strength SCR. A setting (H, D) must ride through a required time T_REQ
for grid sags to 0.05, 0.3 and 0.5 pu at rated power. Inertia costs energy headroom, so lower H is better if safe.

  fixed       one setting for every site: the smallest H (D = 20) certified at the weakest grid
  adaptive    per site, the smallest H that passes a TEST LIST (the shallow 0.5 pu sag only), the way settings are
              often tuned against a short list of cases
  guarded     the same adaptive proposals, checked by the C guard (guard/holdfast_guard.dll); a rejected proposal
              steps up to the next H until the guard admits one
Every resulting setting is then simulated on the full fault set (all three sags at T_REQ).
Proposals are grid values only: the guard is sound exactly at grid points (see README, limits).
"""
import ctypes, json, pathlib, sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "verify"))
from model import simulate

env = json.load(open(HERE.parent / "verify" / "envelope.json"))
SCR_, H_, D_, VF_ = env["SCR"], env["H"], env["D"], env["VF"]
T_REQ = 0.04
D_SET = 20.0


class Prop(ctypes.Structure):
    _fields_ = [("scr_est", ctypes.c_float), ("scr_rel_err", ctypes.c_float), ("H", ctypes.c_float), ("D", ctypes.c_float)]


class Dec(ctypes.Structure):
    _fields_ = [("admitted", ctypes.c_int), ("cct_lb", ctypes.c_float), ("proved", ctypes.c_int)]


lib = ctypes.CDLL(str(HERE.parent / "guard" / "holdfast_guard.dll"))
lib.hf_guard_admit.restype = Dec
lib.hf_guard_admit.argtypes = [ctypes.POINTER(Prop), ctypes.c_float]


def guard(scr, H, D):
    d = lib.hf_guard_admit(ctypes.byref(Prop(scr, 0.0, H, D)), T_REQ)
    return bool(d.admitted), float(d.cct_lb)


def passes(scr, H, D, vfs):
    ok, _ = simulate(1.0, H, D, scr, np.array(vfs), np.full(len(vfs), T_REQ))
    return bool(ok.all())


if __name__ == "__main__":
    rows = []
    # fixed: smallest H certified by the guard at the weakest grid
    pairs = [(h, d) for h in H_ for d in D_]                     # cheapest first: lowest H, then lowest D
    weakest = next(s_ for s_ in SCR_ if any(guard(s_, h, d)[0] for h, d in pairs))
    fixed = next((h, d) for h, d in pairs if guard(weakest, h, d)[0])   # one setting, certified at the weakest grid that has any
    for scr in SCR_:
        adaptive = next(((h, D_SET) for h in H_ if passes(scr, h, D_SET, [0.5])), (H_[-1], D_SET))
        guarded = None; rejected = []
        for h, d in [(h, d) for h, d in pairs if h >= adaptive[0]]:
            if guard(scr, h, d)[0]:
                guarded = (h, d); break
            rejected.append((h, d))
        res = {}
        for name, hd in (("fixed", fixed), ("adaptive", adaptive), ("guarded", guarded)):
            if hd is None:
                res[name] = dict(H=None, D=None, rides_all=None, failed_sags=[]); continue
            ok, _ = simulate(1.0, hd[0], hd[1], scr, np.array(VF_), np.full(len(VF_), T_REQ))
            res[name] = dict(H=hd[0], D=hd[1], rides_all=bool(ok.all()), failed_sags=[v for v, o in zip(VF_, ok) if not o])
        rows.append(dict(SCR=scr, guard_rejected=rejected, **res))
        def show(r):
            if r["H"] is None: return "no certified setting (needs curtailment or a different mode)"
            return f"H={r['H']} D={r['D']} " + ("ok" if r["rides_all"] else f"FAIL on sags {r['failed_sags']}")
        print(f"SCR {scr:>4}: fixed {show(res['fixed'])} | adaptive {show(res['adaptive'])} | guarded {show(res['guarded'])} ({len(rejected)} proposals rejected)")
    print(f"fixed setting (certified at SCR {weakest}): H={fixed[0]} D={fixed[1]}")
    for name in ("fixed", "adaptive", "guarded"):
        Hs = [r[name]["H"] for r in rows if r[name]["H"] is not None]
        fails = sum(1 for r in rows if r[name]["rides_all"] is False)
        none = sum(1 for r in rows if r[name]["H"] is None)
        print(f"{name:9s}: sites that FAIL a required sag {fails}/{len(rows)}, sites flagged as no certified setting {none}, mean H over the rest {np.mean(Hs):.2f} s")
    json.dump(dict(T_REQ=T_REQ, D=D_SET, rows=rows), open(HERE / "benchmark.json", "w"), indent=1)
