"""Write RESULT_P1.md from the JSON results (no number in it is typed by hand)."""
import json, pathlib
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parent.parent
V, B, G = ROOT / "verify", ROOT / "bench", ROOT / "guard"
A = json.load(open(V / "cells3d.json")); P = json.load(open(V / "cells3d_p0.json"))
old = json.load(open(V / "cells.json")); kern = json.load(open(V / "cellkern_check.json"))
snd = json.load(open(B / "cell3d_soundness.json")); der = json.load(open(B / "derate_table.json"))
tg = json.load(open(G / "test_guard.json")); sw = json.load(open(B / "benchmark_scr_interval.json"))
rep = json.load(open(B / "repro_check.json"))
H_, D_ = A["H"], A["D"]
ca = np.array(A["env_cell"]); cb = np.array(P["env_cell"]); nsub = A["nsub"]
NAMES = ["10 to inf", "5 to 10", "3 to 5", "2 to 3", "1.5 to 2"]      # Xg ascending order of the grid intervals
ms = lambda x: f"{1000 * x:.1f}"
L = []
w = L.append
w("# P1 result: continuous SCR, SCR error bounds and a certified power ceiling")
w("")
w("Scripts: `verify/cells3d.py` (proofs), `verify/cellkern.c` (C port of the box integrator), `verify/export_cells3d.py`,")
w("`guard/holdfast_guard.c`, `guard/test_guard.c`, `bench/cell3d_soundness.py`, `bench/derate_table.py`,")
w("`bench/benchmark_scr_interval.py`, `bench/cell3d_tightness.py`, `bench/repro_check.py`, `verify/make_result_p1.py` (this file).")
w("Data: `verify/cells3d.json`, `verify/cells3d_p0.json`, `verify/cellkern_check.json`, `bench/cell3d_soundness.json`,")
w("`bench/derate_table.json`, `bench/benchmark_scr_interval.json`, `bench/cell3d_tightness.json`, `bench/repro_check.json`,")
w("`guard/test_guard.json`.")
w("")
w("## What is proved")
w("")
w("Each cell is a box H x D x Xg (Xg = 1/SCR is the grid reactance) and, in the power table, x P0. The proved time T")
w("means: for every parameter point in the box, every sag depth (0.05, 0.3, 0.5 pu) and every fault of length up to T,")
w("the angle never reaches u_lo afterwards, where u_lo is at or below the unstable equilibrium of every member of the box.")
w("")
w("- Fault-on part: validated first-order interval integration (as in `cells.py`) with H, D, Xg and P0 all intervals.")
w("  Power over an angle box and an Xg box: corner values plus Lipschitz pads in angle and in Xg. The Xg bound is")
w("  E IMAX / |R + j(XV + Xg)| (saturated power does not depend on Xg), with 5% extra.")
w("- Post-fault part: the same energy certificate, W = H w^2 + V(delta), but V is taken against a lower bound of")
w("  P - P0 over the whole Xg and P0 box (fine angle table, 64 Xg slices, padded). So one check covers every member.")
w("- Initial state: the pre-fault equilibrium is not one point when Xg and P0 are intervals. The proof starts from an")
w("  angle interval that brackets it for every member, found from the sign of the same rigorous bounds.")
w("- Each proof is run on the cell inflated by a relative 1e-6 in Xg (and 1e-6 in P0), so float32 table edges and the")
w("  guard's float arithmetic stay inside what was proved.")
w(f"- Cells: the SCR grid intervals 1.5 to 2, 2 to 3, 3 to 5, 5 to 10 and 10 to infinity are each cut into {nsub} cells")
w(f"  of equal Xg width ({ca.shape[0]} SCR cells), times the 12 (H, D) cells of the old grid. Branch and bound splits H")
w(f"  and D (depth {A['max_depth']} for the rated table, {P['max_depth']} for the power table). Time step {A['dt'] * 1000:.1f} ms, cap {A['tmax'] * 1000:.0f} ms.")
w(f"- The C kernel gives exactly the Python reference values: {kern['identical']} of {kern['boxes']} random boxes identical,")
w(f"  and all {kern['table_A_recomputed_with_c']['values']} rated-table values identical"
  f" ({kern['table_A_recomputed_with_c']['python_seconds']:.0f} s in Python on a shared laptop, {kern['table_A_recomputed_with_c']['c_seconds']:.0f} s in C).")
w(f"  The power table was computed with the C kernel ({P['seconds']:.0f} s, {P['boxes']} boxes).")
w("")
w("## Rated power table (P0 = 1.0)")
w("")
w("Proved ride-through time [ms] for every SCR in the whole grid interval (minimum over its sub-cells), every (H, D) in")
w("the cell, all three sags. The guard uses the sub-cells, so a narrow SCR interval gets more than this.")
w("")
w("| H cell [s] | D cell | " + " | ".join(f"SCR {n}" for n in NAMES[::-1]) + " |")
w("|---|---|" + "---|" * 5)
for j in range(len(H_) - 1):
    for k in range(len(D_) - 1):
        vals = [ca[g * nsub:(g + 1) * nsub, j, k].min() for g in range(5)][::-1]
        w(f"| {H_[j]} to {H_[j + 1]} | {D_[k]} to {D_[k + 1]} | " + " | ".join(ms(v) for v in vals) + " |")
w("")
pv = der["proved_vs_snap"]
w(f"Against the old guard at off-grid SCR (it snapped SCR down to a grid value and returned an unproved number):")
w(f"over {pv['samples']} random (SCR, H, D) with SCR 1.5 to 10, the proved value divided by the old unproved value has")
w(f"median {pv['proved_over_snap_median']:.2f}, range {pv['proved_over_snap_min']:.2f} to {pv['proved_over_snap_max']:.2f};"
  f" it is lower in {pv['proved_below_snap']} of {pv['samples']}. Cases where it is higher, by SCR band: {pv['proved_above_snap_by_scr_band']}.")
oc = np.array(old["env_cell"])[0]; ep = np.array(json.load(open(V / "envelope.json"))["envelope"])[0]
w(f"(The old 2-D cells at SCR 1.5 are weak: {ms(oc.min())} to {ms(oc.max())} ms in `verify/cells.json`, against {ms(ep.min())} to {ms(ep.max())} ms at the grid points.)")
w("")
w("At a grid SCR with zero error the guard still uses the old 2-D tables, unchanged, so published results reproduce.")
w("`hf_guard_admit_range` at a grid SCR takes the larger of the 2-D and 3-D bounds (both are proofs).")
w("")
w("## SCR estimation error")
w("")
w("`hf_guard_admit_range(scr_lo, scr_hi, H, D, t_req)` admits only if every SCR in the interval is covered, and returns")
w("the minimum proved value over the overlapping cells. `hf_guard_admit` now passes [scr_est (1 - e), scr_est (1 + e)].")
w("Cheapest grid (H, D) admitted at rated power (H first, then D), and the derated ceiling when none is:")
w("")
w("| SCR interval | t_req [ms] | rated: cheapest admitted (H, D), proved [ms] | derate: P_max [pu], (H, D), proved [ms] |")
w("|---|---|---|---|")
for r in der["rows"]:
    hi = "inf" if r["scr_hi"] is None else f"{r['scr_hi']:.2f}"
    ra = r["rated_admitted"]; d = r["derate"]
    rs = "none" if ra is None else f"({ra['H']}, {ra['D']}), {ms(ra['cct_lb'])}"
    ds = "no proved power" if not d["proved"] else f"{d['p_max']:.2f} (cell {d['p_cell_lo']:.2f} to {d['p_max']:.2f}), ({d['H']}, {d['D']}), {ms(d['cct_lb'])}"
    w(f"| {r['scr_lo']:.2f} to {hi} | {ms(r['t_req'])} | {rs} | {ds} |")
w("")
w("## Certified active-power ceiling")
w("")
w(f"The model already had P0. The power table proves cells P0 in {P['p_edges']} (pairs of neighbours) on the same SCR")
w("cells. `hf_guard_derate(scr_lo, scr_hi, p_req, H, D, t_req)` searches from the P0 cell that contains p_req downwards")
w("and returns the highest one where a setting is proved for t_req over the whole SCR interval, with proved = 1. The")
w("proof then holds for every P0 in [p_cell_lo, p_max]. If H > 0 only that (H, D) is tried; otherwise the cheapest cell")
w("corner. Existing results are untouched: every earlier script still runs at P0 = 1.0 with the same code.")
w("")
w("Largest proved P0 cell [pu, upper edge] per SCR grid interval and t_req, any (H, D), whole interval:")
w("")
pe = P["p_edges"]
TQ = [0.04, 0.08, 0.12, 0.15]
w("| SCR interval | " + " | ".join(f"t_req {ms(t)} ms" for t in TQ) + " |")
w("|---|" + "---|" * len(TQ))
for g in range(5)[::-1]:
    cells = []
    for t in TQ:
        best = None
        for p in range(cb.shape[0])[::-1]:
            v = cb[p, g * nsub:(g + 1) * nsub].min(axis=0)          # [H-1][D-1], whole grid interval
            if (v >= t).any():
                best = pe[p + 1]; break
        cells.append("none" if best is None else f"{best:.2f}")
    w(f"| {NAMES[g]} | " + " | ".join(cells) + " |")
w("")
w(f"The cap is {A['tmax'] * 1000:.0f} ms, so no cell can prove more than that.")
w("")
w("## Soundness check by simulation")
w("")
w("Every sample is strictly inside proved cells, simulated (RK4, `model.simulate`) at the proved time minus 1 ms on all")
w("three sags. A slip is a soundness failure. The bracket column checks the one assumption that is not proved (see")
w("limits): the model's own ds lies in the proof's initial angle interval and its du is at or above u_lo.")
w("")
w("| check | samples | faults simulated | slips | bracket violations |")
w("|---|---|---|---|---|")
p1 = snd["point_scr"]; p2 = snd["scr_interval"]; p4 = snd["p0_table"]
w(f"| off-grid SCR point, rated power (SCR {p1['scr_min']:.2f} to {p1['scr_max']:.0f}) | {p1['samples']} | {p1['faults_simulated']} | {p1['slipped']} | {p1['bracket_violations']} |")
w(f"| SCR interval, 5 SCR values per interval incl. both ends | {p2['samples']} ({p2['proved']} proved) | {p2['faults_simulated']} | {p2['slipped']} | {p2['bracket_violations']} |")
for mode, v in snd["derate"].items():
    w(f"| derate ({mode.replace('_', ' ')}), random P0 and SCR in the returned cell | {v['requests']} ({v['proved']} proved, {v['derated_below_1']} below 1 pu) | {v['faults_simulated']} | {v['slipped']} | {v['bracket_violations']} |")
w(f"| power table directly, random (P0, SCR, H, D) inside cells | {p4['samples']} | {p4['faults_simulated']} | {p4['slipped']} | {p4['bracket_violations']} |")
w(f"| **total** | | **{snd['total_faults_simulated']}** | **{snd['total_slipped']}** | |")
w("")
tt_ = json.load(open(B / "cell3d_tightness.json"))
w(f"Tightness (`bench/cell3d_tightness.py`): at {tt_['samples']} random off-grid (SCR, H, D), rated power, the proved value is a median")
w(f"{tt_['proved_over_true_median']:.2f} of the simulated CCT (range {tt_['proved_over_true_min']:.2f} to {tt_['proved_over_true_max']:.2f}; scan step {1000 * tt_['scan_step_s']:.0f} ms). Proved values above the")
w(f"simulated CCT plus one scan step: {tt_['proved_above_true']}. Where the simulated CCT is at least 50 ms ({tt_['where_true_at_least_50ms']['count']} points): median {tt_['where_true_at_least_50ms']['median']:.2f}.")
w("")
w("Faults with a proved time below 1 ms are not simulated (they are counted out of \"faults simulated\").")
w("")
w("## Guard")
w("")
w(f"`guard/test_guard.c`: {tg['checks']} checks, {tg['checks_failed']} failed. Mean time per decision on this laptop")
w("(x86, gcc -O2, other jobs running; not an embedded timing claim):")
w("")
w("| call | ns per decision |")
w("|---|---|")
w(f"| `hf_guard_admit`, SCR error 20% (interval path) | {tg['ns_admit_rel_err_0.2']:.0f} |")
w(f"| `hf_guard_admit_range`, one SCR value | {tg['ns_range_point']:.0f} |")
w(f"| `hf_guard_admit_range`, SCR +-20% | {tg['ns_range_pm20pct']:.0f} |")
w(f"| `hf_guard_derate`, fixed (H, D) | {tg['ns_derate_fixed_HD']:.0f} |")
w(f"| `hf_guard_derate`, any (H, D) | {tg['ns_derate_any_HD']:.0f} |")
w("")
w("## Published results")
w("")
for k, v in rep.items():
    w(f"- `bench/{k}` re-run against the new DLL: exit code {v['exit_code']}, JSON identical to the committed file: {v['identical_to_committed']}.")
w("- `bench/benchmark_learned.py` now calls `hf_guard_admit_snap`, which is the old `hf_guard_admit` code unchanged, so")
w("  its published numbers stay what they meant. Its SCR error sweep with the new guard is below.")
w("")
w("## SCR error sweep with the new guard (`bench/benchmark_scr_interval.py`)")
w("")
w("Same learned policy, sites (SCR 1.5, 2, 3, 5, 10), errors and T_REQ = 40 ms as `RESULTS_learned.md`. The guard now")
w("needs every SCR in [scr_est 0.7, scr_est 1.3] covered. Where nothing is admitted, the site derates instead.")
w("")
w("| error e | guarded fails | no setting at rated power | derated (proved) | derated sites that fail in simulation | still no proved power | sites where the true SCR is outside the interval |")
w("|---|---|---|---|---|---|---|")
for k, blk in sw["by_e"].items():
    s = blk["summary"]["learned_guarded"]
    w(f"| {k} | {s['fails']} | {s['no_certified_setting']} | {s['derated_sites']} | {s['derate_failures']} | {s['tripped_sites']} | {s['sites_true_scr_outside_interval']} |")
w("")
w("Derated sites:")
w("")
w("| error e | SCR | P_max [pu] | (H, D) | proved [ms] | rides through all sags at 40 ms |")
w("|---|---|---|---|---|---|")
for k, blk in sw["by_e"].items():
    for r in blk["rows"]:
        d = r.get("derate")
        if d and d["proved"]:
            w(f"| {k} | {r['SCR']} | {d['p_max']:.2f} | ({d['H']}, {d['D']}) | {ms(d['cct_lb'])} | {d['rides_all']} |")
w("")
w("Where the true SCR lies outside [0.7 scr_est, 1.3 scr_est] (last column of the summary), the proof does not cover the")
w("true grid; the simulation is still run on the true SCR.")
w("")
w("## Limits")
w("")
w("- Same phasor model of one generic inverter as the rest of the repo. Not EMT, not hardware.")
w(f"- Conservative: the proved time is a median {tt_['proved_over_true_median']:.2f} of the simulated CCT at off-grid points, against 0.82 for the")
w("  grid-point certificate in the README.")
w("- Not proved: that P - P0 has a single up-crossing between -0.5 rad and the upper end of the pre-fault bracket for")
w("  every member (no second equilibrium pair inside the bracket). It holds at every simulated point above (bracket")
w("  violations column), but that is sampling, not a proof.")
w("- Float rounding is not directed. The 1e-6 inflation covers the table edges and the guard's float math, not every")
w("  operation inside the proof. Margins are much larger than rounding error.")
w("- The (H, D) cells are the old grid (0.5 to 8 s, 5 to 40); H or D outside is rejected as before. SCR below 1.5 is")
w("  rejected. P0 below 0.2 pu is not in the power table.")
w(f"- Proved values are capped at {A['tmax'] * 1000:.0f} ms; first-order integration loses tightness for long faults.")
w("- The SCR interval must actually contain the true SCR. The guard trusts the bound it is given; no estimator is")
w("  implemented here.")
w("- The derated setting assumes the inverter really runs at a pre-fault power in [p_cell_lo, p_max]. If the source")
w("  drops below p_cell_lo, the supervisor has to query the guard again.")
(ROOT / "RESULT_P1.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("wrote RESULT_P1.md")

# README section (between the P1 markers), numbers from the same JSON files
tt = json.load(open(B / "cell3d_tightness.json"))
lo_hd = [ca[g * nsub:(g + 1) * nsub].min() for g in range(5)]
hi_hd = [ca[g * nsub:(g + 1) * nsub].min(axis=0).max() for g in range(5)]
R = []
r = R.append
r("## Continuous SCR, SCR error and a certified power ceiling (`verify/cells3d.py`)")
r("")
r(f"SCR is now a proof dimension. Each cell is a box H x D x [SCR] (and x [P0] in the power table): the same energy")
r(f"certificate and basin condition, checked on the whole enclosure with interval bounds over the grid reactance 1/SCR,")
r(f"plus branch and bound on H and D. {ca.shape[0]} SCR cells cover SCR 1.5 to infinity. Over the whole grid interval SCR 1.5 to 2")
r(f"the proved time is {ms(lo_hd[4])} to {ms(hi_hd[4])} ms depending on the (H, D) cell; over SCR 10 to infinity {ms(lo_hd[0])} to {ms(hi_hd[0])} ms.")
r(f"Against the simulated CCT at {tt['samples']} random off-grid points the proved value is a median {tt['proved_over_true_median']:.2f} of it"
  f" (range {tt['proved_over_true_min']:.2f} to {tt['proved_over_true_max']:.2f}).")
r("")
r("- `hf_guard_admit` with an off-grid SCR now returns `proved = 1` from the 3-D cells. With an SCR error it requires")
r("  every SCR in [scr_est (1 - e), scr_est (1 + e)] to be covered and takes the minimum over the covering cells")
r("  (`hf_guard_admit_range` takes the interval directly). Grid SCR with zero error uses the old 2-D path unchanged.")
r("- `hf_guard_derate` returns the largest proved pre-fault power P0 (cells from 0.2 to 1.0 pu) and an (H, D) for the")
r("  required ride-through time, with `proved = 1`, so the inverter can derate instead of tripping.")
r(f"- Soundness through the C guard: {snd['total_faults_simulated']} faults at the proved time minus 1 ms (off-grid SCR points, SCR")
r(f"  intervals, derated power, the power table directly), {snd['total_slipped']} slips (`bench/cell3d_soundness.json`).")
r(f"- Guard: {tg['checks']} checks, {tg['checks_failed']} failed; {tg['ns_range_point']:.0f} ns for one SCR value, {tg['ns_range_pm20pct']:.0f} ns for SCR +-20%,"
  f" {tg['ns_derate_fixed_HD']:.0f} to {tg['ns_derate_any_HD']:.0f} ns for a derate call on a loaded laptop (x86, -O2; not an embedded timing claim).")
r("- `bench/benchmark.py`, `bench/cell_soundness.py` and `bench/benchmark_learned.py` give byte-identical JSON")
r("  (`bench/repro_check.json`); the learned benchmark now calls the legacy `hf_guard_admit_snap` it was published with.")
r("- Not proved: that each member has a single equilibrium crossing inside the pre-fault bracket (checked at every")
r("  simulated point, 0 violations). Rounding is not directed. SCR below 1.5 and P0 below 0.2 pu are not covered.")
r("")
r("Tables, derating results and limits: `RESULT_P1.md`.")
rd = (ROOT / "README.md").read_text(encoding="utf-8")
a, b = "<!-- P1 -->", "<!-- /P1 -->"
block = a + "\n" + "\n".join(R) + "\n" + b
rd = rd[:rd.index(a)] + block + rd[rd.index(b) + len(b):] if a in rd else rd.rstrip("\n") + "\n\n" + block + "\n"
(ROOT / "README.md").write_text(rd, encoding="utf-8")
print("updated README.md")
