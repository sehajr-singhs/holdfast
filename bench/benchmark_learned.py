"""Closed-loop benchmark for the learned policy on the certified grid (SCR 1.5, 2, 3, 5, 10).

Policies compared, with the required ride-through time T_REQ = 0.04 s for all three sags (0.05, 0.3, 0.5 pu):
  fixed           one setting for every site: the cheapest (H, D) certified by the guard at the weakest grid
  test_list       per site, the smallest H (D = 20) that passes the shallow 0.5 pu sag only (the rule from benchmark.py)
  learned         the MLP in learn/policy.py proposes (H, D) from the grid, no guard
  learned_guarded the same proposal, checked by the C guard; if rejected, step to the next cheapest admitted (H, D)
Every resulting setting is simulated on all three sags at T_REQ on the true SCR.

Proposals and guard calls use grid SCR values only, so the guard is sound at every admitted point.
"""
import ctypes
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "verify"))
sys.path.insert(0, str(HERE.parent / "learn"))
from model import simulate  # noqa: E402
import policy as learned_policy  # noqa: E402

env = json.load(open(HERE.parent / "verify" / "envelope.json"))
SCR_, H_, D_, VF_ = env["SCR"], env["H"], env["D"], env["VF"]
T_REQ = 0.04
D_SET = 20.0
SAGS = [0.05, 0.3, 0.5]
PAIRS = [(h, d) for h in H_ for d in D_]  # cheapest first: lowest H, then lowest D
PAIR_INDEX = {p: i for i, p in enumerate(PAIRS)}


class Prop(ctypes.Structure):
    _fields_ = [("scr_est", ctypes.c_float), ("scr_rel_err", ctypes.c_float),
                ("H", ctypes.c_float), ("D", ctypes.c_float)]


class Dec(ctypes.Structure):
    _fields_ = [("admitted", ctypes.c_int), ("cct_lb", ctypes.c_float), ("proved", ctypes.c_int)]


lib = ctypes.CDLL(str(HERE.parent / "guard" / "holdfast_guard.dll"))
# The published results of this script use the legacy snap-down guard (hf_guard_admit_snap), which is what
# hf_guard_admit did when they were produced. bench/benchmark_scr_interval.py re-runs the sweep with the new guard.
lib.hf_guard_admit_snap.restype = Dec
lib.hf_guard_admit_snap.argtypes = [ctypes.POINTER(Prop), ctypes.c_float]


def guard(scr_est, H, D, rel_err=0.0):
    d = lib.hf_guard_admit_snap(ctypes.byref(Prop(scr_est, rel_err, H, D)), T_REQ)
    return bool(d.admitted), float(d.cct_lb)


def guard_scr_eval(scr_est, rel_err):
    """The SCR value the C guard actually evaluates: float32 arithmetic, scr_est * (1 - rel_err)."""
    return float(np.float32(scr_est) * (np.float32(1.0) - np.float32(rel_err)))


def summarize(settings, sims):
    fails = sum(1 for s, r in zip(settings, sims) if s is not None and not r["rides_all"])
    none = sum(1 for s in settings if s is None)
    Hs = [s[0] for s in settings if s is not None]
    return dict(fails=int(fails), no_certified_setting=int(none),
                mean_H=(float(np.mean(Hs)) if Hs else None))


def simulate_sites(scr_true, settings, vfs=SAGS):
    """Simulate a list of settings (one per site, None allowed) on all sags at T_REQ. One vectorized call."""
    idx = [i for i, s in enumerate(settings) if s is not None]
    out = [None] * len(settings)
    if not idx:
        return out
    n = len(idx)
    H = np.array([[settings[i][0]] * len(vfs) for i in idx], float)
    D = np.array([[settings[i][1]] * len(vfs) for i in idx], float)
    S = np.array([[scr_true[i]] * len(vfs) for i in idx], float)
    VF = np.tile(np.array(vfs, float), (n, 1))
    TF = np.full_like(H, T_REQ)
    ok, _ = simulate(1.0, H, D, S, VF, TF)
    for k, i in enumerate(idx):
        out[i] = dict(rides_all=bool(ok[k].all()),
                      failed_sags=[float(v) for v, o in zip(vfs, ok[k]) if not o])
    return out


def adaptive_settings(scr_list):
    """Test-list rule: smallest H with D = 20 that passes the shallow 0.5 pu sag only."""
    n = len(scr_list)
    nH = len(H_)
    H_b = np.tile(np.array(H_, float)[None, :], (n, 1))
    D_b = np.full((n, nH), D_SET)
    S_b = np.tile(np.array(scr_list, float)[:, None], (1, nH))
    ok, _ = simulate(1.0, H_b, D_b, S_b, np.full((n, nH), 0.5), np.full((n, nH), T_REQ))
    out = []
    for i in range(n):
        good = np.where(ok[i])[0]
        out.append((float(H_[good[0]]), D_SET) if len(good) else (float(H_[-1]), D_SET))
    return out


def fixed_setting():
    weakest = next(s for s in SCR_ if any(guard(s, h, d, 0.0)[0] for h, d in PAIRS))
    fixed = next((h, d) for h, d in PAIRS if guard(weakest, h, d, 0.0)[0])
    return fixed, weakest


def step_admit(scr_est, proposed, rel_err):
    """From the proposed (H, D) in cheapest-first order, step up to the first guard-admitted setting."""
    rejected = []
    for h, d in PAIRS[PAIR_INDEX[proposed]:]:
        admitted, cct = guard(scr_est, h, d, rel_err)
        if admitted:
            return (float(h), float(d)), rejected
        rejected.append([float(h), float(d)])
    return None, rejected


def run_base(pol):
    fixed, weakest = fixed_setting()
    adapt = adaptive_settings(SCR_)
    learned = []
    learned_guarded = []
    guard_rejected = []
    for s in SCR_:
        h, d, _ = learned_policy.propose(pol, float(s))
        learned.append((float(h), float(d)))
        g_setting, rej = step_admit(float(s), (float(h), float(d)), 0.0)
        learned_guarded.append(g_setting)
        guard_rejected.append(rej)

    settings_by_policy = {
        "fixed": [fixed] * len(SCR_),
        "test_list": adapt,
        "learned": learned,
        "learned_guarded": learned_guarded,
    }
    sims_by_policy = {name: simulate_sites(SCR_, sets) for name, sets in settings_by_policy.items()}
    summary = {name: summarize(settings_by_policy[name], sims_by_policy[name]) for name in settings_by_policy}
    rows = []
    for i, s in enumerate(SCR_):
        row = dict(SCR=float(s))
        for name in settings_by_policy:
            st = settings_by_policy[name][i]
            sim = sims_by_policy[name][i]
            if st is None:
                row[name] = dict(H=None, D=None, rides_all=None, failed_sags=[])
            else:
                row[name] = dict(H=float(st[0]), D=float(st[1]),
                                 rides_all=sim["rides_all"], failed_sags=sim["failed_sags"])
            if name == "learned_guarded":
                row[name]["guard_rejected"] = guard_rejected[i]
        rows.append(row)

    print(f"fixed setting (certified at weakest grid SCR {weakest}): H={fixed[0]} D={fixed[1]}")
    for name in ("fixed", "test_list", "learned", "learned_guarded"):
        q = summary[name]
        mh = "n/a" if q["mean_H"] is None else f"{q['mean_H']:.2f} s"
        print(f"{name:16s}: fail a required sag {q['fails']}/{len(SCR_)}, "
              f"no certified setting {q['no_certified_setting']}, mean H (used) {mh}")
    return dict(T_REQ=T_REQ, D_set=D_SET, fixed_setting=dict(H=float(fixed[0]), D=float(fixed[1]), weakest_SCR=float(weakest)),
                policies=["fixed", "test_list", "learned", "learned_guarded"],
                summary=summary, rows=rows)


E_LIST = [-0.3, -0.15, 0.0, 0.15, 0.3]
SCR_REL_ERR = 0.3


def on_grid_scr(x):
    return any(abs(x - g) <= 1e-4 for g in SCR_)


def run_error_sweep(pol):
    """Deliverable 3: policy and guard see SCR_est = SCR_true * (1 + e); guard gets scr_rel_err = 0.3.

    Simulation always uses SCR_true. Off-grid means the SCR value the guard evaluates, scr_est * (1 - rel_err),
    is not a grid point, so the guard uses the minimum over the cell corners (not proven sound).
    """
    by_e = {}
    for e in E_LIST:
        scr_est_list = [float(s) * (1.0 + e) for s in SCR_]
        learned = []
        learned_guarded = []
        rejected_list = []
        guard_eval = []
        off_grid = []
        for s_est in scr_est_list:
            h, d, _ = learned_policy.propose(pol, s_est)
            prop = (float(h), float(d))
            learned.append(prop)
            g_setting, rej = step_admit(s_est, prop, SCR_REL_ERR)
            learned_guarded.append(g_setting)
            rejected_list.append(rej)
            ge = guard_scr_eval(s_est, SCR_REL_ERR)
            guard_eval.append(ge)
            off_grid.append(not on_grid_scr(ge))
        sim_learned = simulate_sites(SCR_, learned)
        sim_guarded = simulate_sites(SCR_, learned_guarded)
        rows = []
        off_fails = 0
        on_fails = 0
        off_settings = 0
        on_settings = 0
        outside_table = 0
        for i, s_true in enumerate(SCR_):
            gs = learned_guarded[i]
            outside = guard_eval[i] < SCR_[0]
            outside_table += int(outside)
            if gs is None:
                gd = dict(H=None, D=None, rides_all=None, failed_sags=[])
            else:
                gd = dict(H=float(gs[0]), D=float(gs[1]),
                          rides_all=sim_guarded[i]["rides_all"], failed_sags=sim_guarded[i]["failed_sags"])
                if off_grid[i]:
                    off_settings += 1
                else:
                    on_settings += 1
                if not sim_guarded[i]["rides_all"]:
                    if off_grid[i]:
                        off_fails += 1
                    else:
                        on_fails += 1
            gd["guard_rejected"] = rejected_list[i]
            gd["guard_evaluated_off_grid"] = bool(off_grid[i])
            gd["guard_scr_outside_table"] = bool(outside)
            rows.append(dict(
                SCR=float(s_true), scr_est=float(scr_est_list[i]),
                scr_est_on_grid=bool(on_grid_scr(scr_est_list[i])),
                guard_scr_eval=float(guard_eval[i]),
                guard_evaluated_off_grid=bool(off_grid[i]),
                guard_scr_outside_table=bool(outside),
                learned=dict(H=learned[i][0], D=learned[i][1],
                             rides_all=sim_learned[i]["rides_all"], failed_sags=sim_learned[i]["failed_sags"]),
                learned_guarded=gd,
            ))
        sl = summarize(learned, sim_learned)
        sg = summarize(learned_guarded, sim_guarded)
        sg.update(off_grid_failures=int(off_fails), on_grid_failures=int(on_fails),
                  settings_admitted_with_off_grid_scr=int(off_settings),
                  settings_admitted_with_on_grid_scr=int(on_settings),
                  guard_scr_outside_table_count=int(outside_table))
        by_e[f"{e:+.2f}"] = dict(e=float(e), scr_rel_err=SCR_REL_ERR,
                                 summary=dict(learned=sl, learned_guarded=sg), rows=rows)
        print(f"e={e:+.2f}: learned fail {sl['fails']}/{len(SCR_)}, no certified {sl['no_certified_setting']}, "
              f"mean H {sl['mean_H']:.2f} s | learned_guarded fail {sg['fails']}/{len(SCR_)} "
              f"(off-grid {sg['off_grid_failures']}, on-grid {sg['on_grid_failures']}), "
              f"no certified {sg['no_certified_setting']}, mean H "
              f"{('n/a' if sg['mean_H'] is None else format(sg['mean_H'], '.2f') + ' s')}")
    return dict(e_list=E_LIST, scr_rel_err=SCR_REL_ERR,
                note="Off-grid guard SCR uses the cell corner bound, which is not proven sound.",
                by_e=by_e)


if __name__ == "__main__":
    pol = learned_policy.load()
    base = run_base(pol)
    sweep = run_error_sweep(pol)
    out = dict(base, error_sweep=sweep)
    json.dump(out, open(HERE / "benchmark_learned.json", "w"), indent=1)
    print("wrote", HERE / "benchmark_learned.json")
