"""Build RESULT_H3.md (and RESULT.md) from the saved H3 JSON files.

Every number in the output comes from verify/phasejump.json, verify/phasejump_ieee.json and
verify/freq_event.json, which were written by the scripts that computed them.
"""
import json, pathlib
import numpy as np

HERE = pathlib.Path(__file__).parent
ROOT = HERE.parent


def fmt(x, nd=1):
    return f"{x:.{nd}f}"


def main():
    pj = json.load(open(HERE / "phasejump.json"))
    ieee = json.load(open(HERE / "phasejump_ieee.json"))
    fe = json.load(open(HERE / "freq_event.json"))

    L = []
    A = L.append
    A("# H3 result: Holdfast phase jumps and frequency events")
    A("")
    A("Scripts: `verify/phasejump.py`, `verify/phasejump_ieee.py`, `verify/freq_event.py`, "
      "`verify/make_result_h3.py`. Raw data: `verify/phasejump.json`, "
      "`verify/phasejump_ieee.json`, `verify/freq_event.json`.")
    A("")
    A("## Phase jump certificate (`verify/phasejump.py`)")
    A("")
    A("A grid phase jump of size theta is an instant shift of the rotor angle "
      "delta -> delta + theta with w unchanged, and the post-event grid is healthy. "
      "With w = 0, the energy is W(ds + theta, 0) = U(ds + theta), with U built by the "
      "same potential table approach as `verify/certify.py`. The jump is certified iff "
      "W(ds + theta, 0) < W(du, 0) and ds - 2 pi < ds + theta < du. The certified maximum "
      "is computed separately for the positive and negative directions.")
    A("")
    A("The energy check for an instant jump does not depend on H or D, because w = 0 at the "
      "jump and only the post-event potential curve enters W. This was verified numerically "
      "over the full H x D grid: the maximum spread across all points is "
      f"{fmt(pj['hd_independence_max_spread_deg'], 3)} deg "
      f"(independent = {pj['hd_independent']}).")
    A("")
    A("Certified maximum positive phase jump [deg], rows P0, columns SCR:")
    A("")
    A("| P0 | " + " | ".join(f"SCR {s}" for s in pj["SCR"]) + " |")
    A("|---|" + "---|" * len(pj["SCR"]))
    for i, p in enumerate(pj["P0"]):
        A(f"| {p} | " + " | ".join(fmt(pj["theta_pos_deg"][i][j]) for j in range(len(pj["SCR"]))) + " |")
    A("")
    A("Certified maximum negative phase jump [deg], rows P0, columns SCR:")
    A("")
    A("| P0 | " + " | ".join(f"SCR {s}" for s in pj["SCR"]) + " |")
    A("|---|" + "---|" * len(pj["SCR"]))
    for i, p in enumerate(pj["P0"]):
        A(f"| {p} | " + " | ".join(fmt(pj["theta_neg_deg"][i][j]) for j in range(len(pj["SCR"]))) + " |")
    A("")
    A("Soundness: at every grid point (P0 x SCR x H x D) the script simulated a jump of "
      "(certified maximum minus the margin), starting at delta = ds + theta, w = 0 on the "
      "healthy grid, and checked that delta never leaves the basin boundaries.")
    A("")
    A("| direction | margin [deg] | points simulated | slips | max swing up [deg] | max swing down [deg] |")
    A("|---|---|---|---|---|---|")
    for name in ("positive", "negative"):
        s = pj["soundness"][name]
        A(f"| {name} | {s['margin_deg']} | {s['simulated']} | {s['slips']} | "
          f"{fmt(s['max_swing_up_deg'])} | {fmt(s['max_swing_down_deg'])} |")
    A("")
    A("## IEEE 2800-2022 phase jump requirement (`verify/phasejump_ieee.py`)")
    A("")
    A(ieee["statement"] + ". The comparison below marks a (SCR, P0) point when the certified "
      "maximum in that direction is below the requirement.")
    A("")
    below_p = {(r["P0"], r["SCR"]) for r in ieee["positive_below_25"]}
    below_n = {(r["P0"], r["SCR"]) for r in ieee["negative_below_25"]}
    A("| P0 | SCR | certified positive [deg] | positive below requirement | certified negative [deg] | negative below requirement |")
    A("|---|---|---|---|---|---|")
    for r in ieee["points"]:
        bp = "yes" if (r["P0"], r["SCR"]) in below_p else "no"
        bn = "yes" if (r["P0"], r["SCR"]) in below_n else "no"
        A(f"| {r['P0']} | {r['SCR']} | {fmt(r['theta_pos_deg'])} | {bp} | "
          f"{fmt(r['theta_neg_deg'])} | {bn} |")
    A("")
    A(f"Points below the requirement in the positive direction: {len(ieee['positive_below_25'])} of "
      f"{ieee['points_total']}: " + ", ".join(
          f"(SCR {r['SCR']}, P0 {r['P0']})" for r in ieee["positive_below_25"]) + ".")
    A("")
    A(f"Points below the requirement in the negative direction: {len(ieee['negative_below_25'])} of "
      f"{ieee['points_total']}: " + ", ".join(
          f"(SCR {r['SCR']}, P0 {r['P0']})" for r in ieee["negative_below_25"]) + ".")
    A("")
    A("## Frequency events (simulation, not a certificate) (`verify/freq_event.py`)")
    A("")
    A(f"Label: {fe['label']}. Model: grid frequency deviation df(t) adds -2 pi df(t) to "
      "delta' in the rotor frame. Events: frequency steps of 0.5, 1 and 2 Hz (both signs), "
      "and frequency ramps of 1 and 5 Hz/s from nominal to a 1 Hz shift then held (both signs). "
      f"Run time T = {fe['T']} s, step dt = {fe['dt']} s. Slip rule: "
      f"{fe['slip_rule']}.")
    A("")
    A("Overall ride-through counts:")
    A("")
    A("| event | rides through / total |")
    A("|---|---|")
    for ev in fe["events"]:
        A(f"| {ev['name']} | {ev['passed']} / {ev['total']} |")
    A("")
    n_cell = len(fe["H"]) * len(fe["D"])
    A("Which settings ride through: each cell is the number of (H, D) settings that ride "
      f"through out of {n_cell} for that (P0, SCR). Full per-setting booleans are in "
      "`verify/freq_event.json`.")
    A("")
    for ev in fe["events"]:
        a = np.array(ev["rides_through"])
        A(f"### {ev['name']}")
        A("")
        A("| P0 | " + " | ".join(f"SCR {s}" for s in fe["SCR"]) + " |")
        A("|---|" + "---|" * len(fe["SCR"]))
        for i, p in enumerate(fe["P0"]):
            A(f"| {p} | " + " | ".join(str(int(a[i, j].sum())) for j in range(len(fe["SCR"]))) + " |")
        A("")
    A("## Honest limits")
    A("")
    A("- Phasor (RMS) model of one grid-forming inverter on a Thevenin grid. Not EMT, not hardware.")
    A("- Single inverter; no inverter to inverter interaction and no network dynamics.")
    A("- Phase jump is an instant idealization: delta jumps by theta with w unchanged, grid healthy "
      "after the event. A real phase jump has a finite rise time and may coincide with a fault or "
      "a frequency event; combined events are not covered.")
    A("- The phase jump certificate is the post-event energy certificate at w = 0. It proves "
      "entry into the basin at the instant of the jump, not a time-domain trajectory margin.")
    A("- IEEE 2800-2022 comparison uses only the stated requirement and the two jump directions "
      "separately; no other clause of the standard is claimed.")
    A("- Frequency events are simulated only, not certified. Ride-through is a 10 s "
      "time-domain simulation at the stated step, using the stated basin slip rule. A different "
      "window or slip rule can change borderline points.")
    A("- The frequency ramps are defined here as a ramp from nominal to a 1 Hz shift then hold. "
      "The 5 Hz/s ramp is the IEEE 2800 mention; no other ROCOF claim is made.")
    A("- Results are only at the listed grid points (SCR, H, D, P0). No interpolation between "
      "points is claimed.")
    A("")
    A("## Reproduce")
    A("")
    A("```")
    A("cd verify")
    A("python phasejump.py")
    A("python phasejump_ieee.py")
    A("python freq_event.py")
    A("python make_result_h3.py")
    A("```")
    A("")
    text = "\n".join(L)
    (ROOT / "RESULT_H3.md").write_text(text, encoding="utf-8")
    (ROOT / "RESULT.md").write_text(text, encoding="utf-8")
    print("wrote RESULT_H3.md and RESULT.md")


if __name__ == "__main__":
    main()
