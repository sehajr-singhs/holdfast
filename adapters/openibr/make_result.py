"""Build RESULT_openibr.md from envelope_openibr.json and replay.json (every number comes from those JSONs)."""
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent


def main():
    env = json.load(open(HERE / "envelope_openibr.json"))
    rep = json.load(open(HERE / "replay.json"))
    P_, SCR_, H_, D_, VF_ = env["P"], env["SCR"], env["H"], env["D"], env["VF"]
    import numpy as np
    cct = np.array(env["cct"])
    L = []
    L.append("# Holdfast adapter for OpenIBR: certified boundary replayed in OpenIBR's own EMT harness")
    L.append("")
    L.append("## Setup")
    L.append(f"- Machine model: OpenIBR `machine_model_A`, phasor model `openibr_smib_v2.py` "
             f"(rotor power taken before the current limiter) and its `certify_classical` energy certificate "
             f"with basin check.")
    L.append(f"- Fixed parameters: kDroop = {env['kDroop']}, Xs = {env['Xs']}, Ilim = {env['Ilim']}, f0 = 60 Hz.")
    L.append(f"- Grid: P in {P_} pu, SCR in {SCR_}, H in {H_} s, D in {D_}, sag depth VF in {VF_} pu. "
             f"{env['n_points']} points.")
    L.append(f"- Certified CCT: longest Tf on a {env['tf_scan'][1] - env['tf_scan'][0]:.2f} s scan from "
             f"{env['tf_scan'][0]:.2f} s to {env['tf_scan'][-1]:.2f} s where certify_classical is True. "
             f"A CCT equal to the top of the scan is capped by the scan.")
    L.append(f"- Certified CCT range over the grid: {cct.min():.2f} s to {cct.max():.2f} s. "
             f"Points with certified CCT > 0: {env['n_points_cct_gt_0']} of {env['n_points']}.")
    L.append(f"- CCT capped at the top of the scan ({env['tf_scan'][-1]:.2f} s) at "
             f"{int((cct >= env['tf_scan'][-1]).sum())} points.")
    L.append("")
    L.append("## EMT replay at the certified boundary")
    L.append(f"- Harness: OpenIBR controller DLL (`ieee_cigre_dll/build`, branch emt-sweep) in OpenIBR's C test "
             f"harness via `holdfast-gfm/emt/run_emt.py`, 80 kHz converter and network, grid EMF sag.")
    L.append(f"- Point settings sent to the DLL: HF_H = H, HF_D = D, HF_KDROOP = {rep['settings']['kDroop']}, "
             f"HF_XS = {rep['settings']['Xs']}, HF_ILIM = {rep['settings']['Ilim']}; HF_P = P, HF_SCR = SCR, "
             f"HF_VF = VF, HF_TF = Tf.")
    L.append(f"- Points with certified CCT > 0: {rep['n_points_with_cct_gt_0']}. Replayed: "
             f"{rep['n_points_replayed']} points. Subsample: {rep['subsample_note']} "
             f"({rep['runs']} EMT runs, max {rep['max_runs']}).")
    L.append("- Ride-through = no pole slip (angle swing below pi) and settled rotor frequency at the end.")
    L.append("")
    s = rep["soundness"]
    m = rep["margin"]
    L.append("## Soundness (EMT at Tf = certified CCT)")
    L.append(f"- EMT ride-throughs: {s['riding_through']} of {s['n']}.")
    L.append(f"- Failures: {s['failed']}.")
    if s["failures"]:
        L.append("")
        L.append("Failures listed explicitly:")
        L.append("")
        L.append("| P | SCR | H | D | VF | certified CCT [s] | slipped | settled | max swing [deg] | f_min [Hz] | f_max [Hz] |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|")
        for f in s["failures"]:
            L.append(f"| {f['P']} | {f['SCR']} | {f['H']} | {f['D']} | {f['VF']} | {f['certified_cct']:.2f} | "
                     f"{f['slipped']} | {f['settled']} | {f['max_swing_deg']:.1f} | {f['f_min']:.3f} | {f['f_max']:.3f} |")
    else:
        L.append("- No EMT failure at a certified CCT on the replayed points.")
    L.append(f"- Max swing at the certified CCT over the replayed points: max "
             f"{rep['soundness_max_swing_deg_max']:.1f} deg, median {rep['soundness_max_swing_deg_median']:.1f} deg.")
    L.append("")
    L.append("## Margin (EMT at Tf = certified CCT + 0.1 s)")
    L.append(f"- EMT ride-throughs: {m['riding_through']} of {m['n']}; slipped or not settled: "
             f"{m['slipped_or_unsettled']}.")
    L.append(f"- Max swing at CCT + 0.1 s: max {m['max_swing_deg_max']:.1f} deg, median "
             f"{m['max_swing_deg_median']:.1f} deg.")
    L.append("")
    L.append("## Per-point results (replayed points)")
    L.append("")
    L.append("| P | SCR | H | D | VF | certified CCT [s] | EMT @ CCT ok | EMT @ CCT+0.1 ok | max swing @ CCT [deg] | max swing @ CCT+0.1 [deg] |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    rows = rep["rows"]
    by = {}
    for r in rows:
        key = tuple(r["index"])
        by.setdefault(key, {})[r["kind"]] = r
    for key in rep["replayed_indices"]:
        a = by[tuple(key)]["certified"]
        b = by[tuple(key)]["plus_0.1"]
        L.append(f"| {a['P']} | {a['SCR']} | {a['H']} | {a['D']} | {a['VF']} | {a['certified_cct']:.2f} | "
                 f"{a['ride_through']} | {b['ride_through']} | {a['max_swing_deg']:.1f} | {b['max_swing_deg']:.1f} |")
    L.append("")
    L.append("## Honest limits")
    L.append("- The certificate is phasor (RMS), not EMT.")
    L.append("- Only balanced grid EMF sags are checked; no unbalanced faults, no phase jumps.")
    L.append("- Single inverter (one machine against a Thevenin grid), not a multi-machine plant.")
    L.append("- The harness network is OpenIBR's test network, not a real plant.")
    L.append("- The EMT replay covers an even subsample of the certified points, not all of them; see the list above.")
    L.append("- A certified CCT equal to the top of the scan (0.60 s) is limited by the scan range.")
    L.append("")
    L.append("## Reproduce")
    L.append("```")
    L.append("python adapters/openibr/envelope_openibr.py")
    L.append("python adapters/openibr/replay.py")
    L.append("python adapters/openibr/make_result.py")
    L.append("```")
    (HERE / "RESULT_openibr.md").write_text("\n".join(L) + "\n")
    print("wrote", HERE / "RESULT_openibr.md")


if __name__ == "__main__":
    main()
