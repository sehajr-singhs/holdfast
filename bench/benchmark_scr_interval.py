"""SCR estimation error sweep of bench/benchmark_learned.py, re-run with the new interval guard and derating.

Same policy, sites, errors and T_REQ as benchmark_learned.run_error_sweep. The only change: the guard is
hf_guard_admit_range over [scr_est (1 - 0.3), scr_est (1 + 0.3)] (every SCR in the interval must be covered by
proved 3-D cells) instead of the legacy snap-down at scr_est (1 - 0.3). Where no (H, D) is admitted at rated
power, hf_guard_derate gives the largest proved pre-fault power for T_REQ, and that setting is simulated at that
power on the true SCR for every sag. Saved to bench/benchmark_scr_interval.json.
"""
import ctypes, json, pathlib, sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import benchmark_learned as bl  # noqa: E402
from model import simulate  # noqa: E402

f = ctypes.c_float
bl.lib.hf_guard_admit_range.restype = bl.Dec
bl.lib.hf_guard_admit_range.argtypes = [f, f, f, f, f]


class Der(ctypes.Structure):
    _fields_ = [("proved", ctypes.c_int), ("p_max", ctypes.c_float), ("p_cell_lo", ctypes.c_float),
                ("H", ctypes.c_float), ("D", ctypes.c_float), ("cct_lb", ctypes.c_float)]


bl.lib.hf_guard_derate.restype = Der
bl.lib.hf_guard_derate.argtypes = [f, f, f, f, f, f]


def guard_range(scr_est, H, D, rel_err=0.0):
    d = bl.lib.hf_guard_admit_range(scr_est * (1 - rel_err), scr_est * (1 + rel_err), H, D, bl.T_REQ)
    return bool(d.admitted), float(d.cct_lb)


bl.guard = guard_range        # step_admit and run_error_sweep call bl.guard

if __name__ == "__main__":
    pol = bl.learned_policy.load()
    sweep = bl.run_error_sweep(pol)
    E = bl.SCR_REL_ERR
    for key, blk in sweep["by_e"].items():
        der_rows = []
        for row in blk["rows"]:
            s_true, s_est = row["SCR"], row["scr_est"]
            lo, hi = s_est * (1 - E), s_est * (1 + E)
            row["true_scr_inside_guard_interval"] = bool(lo <= s_true <= hi)
            row["learned_guarded"].pop("guard_evaluated_off_grid", None)
            row.pop("guard_evaluated_off_grid", None); row.pop("guard_scr_eval", None)
            if row["learned_guarded"]["H"] is not None:
                continue
            r = bl.lib.hf_guard_derate(lo, hi, 1.0, 0.0, 0.0, bl.T_REQ)
            dr = dict(SCR=s_true, proved=bool(r.proved))
            if r.proved:
                ok, _ = simulate(float(r.p_max), float(r.H), float(r.D), s_true, np.array(bl.SAGS), np.full(3, bl.T_REQ))
                dr.update(p_max=float(r.p_max), p_cell_lo=float(r.p_cell_lo), H=float(r.H), D=float(r.D),
                          cct_lb=float(r.cct_lb), rides_all=bool(ok.all()))
            row["derate"] = dr; der_rows.append(dr)
        sg = blk["summary"]["learned_guarded"]
        for k in ("off_grid_failures", "on_grid_failures", "settings_admitted_with_off_grid_scr",
                  "settings_admitted_with_on_grid_scr", "guard_scr_outside_table_count"):
            sg.pop(k, None)
        sg["sites_true_scr_outside_interval"] = sum(not r["true_scr_inside_guard_interval"] for r in blk["rows"])
        sg["derated_sites"] = sum(1 for d in der_rows if d["proved"])
        sg["derate_failures"] = sum(1 for d in der_rows if d["proved"] and not d["rides_all"])
        sg["tripped_sites"] = sum(1 for d in der_rows if not d["proved"])
        print(key, sg, [(d["SCR"], d.get("p_max")) for d in der_rows])
    sweep["note"] = ("Guard: hf_guard_admit_range over [scr_est (1 - rel_err), scr_est (1 + rel_err)], proved for every "
                     "SCR in that interval. Where the true SCR is outside the interval the estimate's bound is wrong, "
                     "and the proof does not apply to the true grid.")
    json.dump(sweep, open(HERE / "benchmark_scr_interval.json", "w"), indent=1)
    print("wrote", HERE / "benchmark_scr_interval.json")
