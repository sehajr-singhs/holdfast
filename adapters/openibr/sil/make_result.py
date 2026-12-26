"""Write RESULT_SIL.md (repo root) and sil_summary.json from the SIL result files. Only counts and formats."""
import json
import pathlib
from collections import defaultdict

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]
L = lambda f: json.load(open(HERE / f))

env = json.load(open(HERE.parent / "envelope_openibr.json"))
CCT = np.array(env["cct"])           # [P][SCR][H][D][VF]
IP = env["P"].index(1.0)


def cert_cct(scr, H, D, vf):
    """Phasor certified CCT for a setting at the grid SCR at or below scr (None below the table)."""
    grid = env["SCR"]
    s = [i for i, g in enumerate(grid) if g <= scr + 1e-9]
    if not s or H not in env["H"] or D not in env["D"] or vf not in env["VF"]:
        return None, False
    i = s[-1]
    return float(CCT[IP, i, env["H"].index(H), env["D"].index(D), env["VF"].index(vf)]), abs(grid[i] - scr) < 1e-9


def f(x, n=2):
    return "n/a" if x is None else (f"{x:.{n}f}" if isinstance(x, float) else str(x))


def hi_s(x):
    return "unbounded" if x is None or x < 0 else f"{x:.2f}"


def main():
    out = {}
    md = []
    A = md.append
    design, est, noni, closed, timing, foot, spec = (L("sil_design.json"), L("sil_estimator.json"), L("sil_nonideal.json"),
                                                     L("sil_closed.json"), L("sil_timing.json"), L("sil_footprint.json"),
                                                     L("sil_spectrum.json"))
    r0 = est["runs"][0]
    A("# Holdfast virtual HIL: the C guard inside OpenIBR's EMT loop\n")
    A("Software in the loop at a fixed step. The compiled C99 guard (`guard/holdfast_guard.c`, unchanged) runs every 50 us "
      "inside OpenIBR's 80 kHz EMT test-harness loop, next to OpenIBR's own controller, with measurement non-idealities and "
      "an online grid strength estimator in front of it. Code: `adapters/openibr/sil/`. Every number below comes from a JSON "
      "file written by `run_sil.py` from runs of `sil_host.exe`; this file is written by `make_result.py`.\n")
    A("All timing is on an x86 laptop under Windows. It is not a DSP measurement.\n")

    # ---------------- setup
    A("## Setup\n")
    A("| piece | what runs |")
    A("|---|---|")
    A("| plant | OpenIBR `ieee_cigre_dll/test_harness/ac_network.c` and `converter_sim.c` (branch `harness/scripted-fault-sweeps`), "
      "linked unchanged: Thevenin grid of strength HARNESS_SCR, balanced grid EMF sag to HARNESS_VF for HARNESS_TF, 80 kHz forward Euler |")
    A("| controller | OpenIBR `gfm_battery_app.c` with machine_model_A and the companion modules, linked unchanged, called at its own 5 kHz (200 us), "
      "the same calls the IEEE/CIGRE DLL wrapper makes |")
    A("| supervisory loop | 50 us fixed step (every 4 plant steps): ADC model, estimator, tuner, guard |")
    A(f"| ADC | {r0['adc_bits']}-bit, full scale 1.5 pu (V) and 2.5 pu (I) peak, Gaussian noise sigma {r0['noise_v_pu']} pu (V) and "
      f"{r0['noise_i_pu']} pu (I) per sample |")
    A(f"| transport delay | {r0['delay_samples']} samples of 50 us (100 us) on V and I, seen by the estimator AND by OpenIBR's controller |")
    A(f"| PLL / estimator lag | SRF-PLL (5 Hz) used for frequency only; estimator frame integrates the PLL frequency through a 0.5 s low-pass "
      f"(30 s once estimation starts); one-cycle moving average plus a first-order low-pass of {r0['tau_f']} s on the dq phasors |")
    A(f"| excitation | reactive power dither {r0['q_dither_pu']} pu at {r0['f_dither_hz']} Hz added to Q_request from t = 2.2 s |")
    A("| dispatch | P_request = 1.0 MW (1.0 pu) from t = 0.5 s; PWM starts once OpenIBR's acChecks qualify the grid (requalify time 2 s, set in `gfm_battery_app.c`) |")
    A("| timeline | estimator runs from 2.6 s, setting committed once at 5.5 s, fault at 6.0 s, run ends 4 s after clearing |")
    A("")
    A("The guard source is compiled byte for byte (SHA-256 in `sil_footprint.json`). Its two table headers are generated from "
      "`adapters/openibr/envelope_openibr.json` by `gen_tables.py`: certified CCT at P = 1.0 pu, minimum over sags 0, 0.3, 0.5 pu, "
      "SCR {2, 3, 5}, H {1, 2.5, 5} s, D {1, 2, 4}. The cell table is all zero, because no between-grid-point proofs exist for the "
      "OpenIBR model, so the guard can only admit grid values of (H, D). The repo's own generic tables (D 5 to 40) do not match "
      "OpenIBR's damping scale and are not used in the loop.\n")
    A("The setting is changed mid-run by calling OpenIBR's own `set_machineModel_MECHANICAL_CFG_InertialConstant`, "
      "`set_machineModel_MECHANICAL_CFG_kDamper` and `machineModel_update_derived_config`, the calls `app_task_init` makes. "
      "The IEEE/CIGRE DLL interface itself does not expose a runtime parameter change.\n")

    # ---------------- estimator
    A("## 1. Online SCR estimator with a bound\n")
    A("Model `V = E0 + E1 (t - t_c) + Z I` (complex, network per unit), recursive least squares with forgetting 0.999 at 1 kHz. "
      "The linear EMF term absorbs slow rotation of the estimator frame. Bound: if every equation error is at most ebar, "
      "`|Z_hat - Z| <= ebar * sum_k w_k |g_k|` with `g_k` the row of the RLS gain for Z (worst case over all bounded error "
      "sequences), plus a decaying prior term. ebar is NOT known: it is 1.5 times the largest residual of the current fit "
      "(two tiers: last 2 s, older). So the interval is an assumption-based worst case, not a proof. "
      "`[SCR_lo, SCR_hi] = [1/(|Z_hat| + dz), 1/(|Z_hat| - dz)]` goes to the guard; the guard is called at SCR_lo and at every "
      "grid SCR inside the interval, and admits only if all calls admit.\n")
    # design
    A("### Design grid (how the dither and filter were chosen)\n")
    A("No fault, seed 1, value at the commit time. Width = dz / |Z_true|. Covered = the true |Z| stayed inside the bound for every "
      "supervisory step from 3.6 s to 6.0 s.\n")
    A("| dither Hz | filter s | delay | width SCR 1.5 | width SCR 3 | width SCR 10 | median width | all covered |")
    A("|---|---|---|---|---|---|---|---|")
    groups = defaultdict(dict)
    for r in design["runs"]:
        groups[(r["f_dither_hz"], r["tau_f"], r["delay_samples"])][r["SCR"]] = r
    drows = []
    for k in sorted(groups):
        g = groups[k]
        w = {s: g[s]["est_at_commit"]["dz"] / g[s]["zth_true_pu"] for s in g}
        cov = all(g[s]["coverage"]["in_bound"] == g[s]["coverage"]["n"] for s in g)
        med = float(np.median(list(w.values())))
        drows.append(dict(f_dither=k[0], tau_f=k[1], delay=k[2], widths=w, median=med, covered=cov))
        A(f"| {k[0]:g} | {k[1]:g} | {k[2]} | {w[1.5]:.2f} | {w[3.0]:.2f} | {w[10.0]:.2f} | {med:.2f} | {'yes' if cov else 'NO'} |")
    best = min((d for d in drows if d["delay"] == 2 and d["covered"]), key=lambda d: d["median"])
    A(f"\nChosen (smallest median width among fully covered rows at the default 2-sample delay): {best['f_dither']:g} Hz dither, "
      f"{best['tau_f']:g} s filter. The selection used SCR 1.5, 3 and 10 with seed 1; the accuracy table below adds SCR values "
      "and seeds that were not used to choose.\n")
    out["design_choice"] = best

    # accuracy
    A("### Accuracy vs the true harness SCR (no fault, 5 noise seeds each)\n")
    A("True SCR: nominal HARNESS_SCR and the exact 60 Hz Thevenin value of the harness network (R = 0.02 pu, X = 1/SCR, plus the "
      "30 pu shunt and its 400 us solver filter). Error is against the exact value. Values at the commit time (5.5 s). "
      "Coverage: fraction of supervisory steps from 3.6 s to 6.0 s with the true |Z| inside the bound (worst-case bound) and inside "
      "a statistical 3-sigma band for comparison.\n")
    A("| SCR nominal | SCR exact | SCR_hat (min to max over seeds) | error % (mean) | SCR_lo (min) | SCR_hi (max) | bound coverage | 3-sigma coverage |")
    A("|---|---|---|---|---|---|---|---|")
    by = defaultdict(list)
    for r in est["runs"]:
        by[r["SCR"]].append(r)
    acc = []
    for s in sorted(by):
        rs = by[s]
        ex = rs[0]["scr_true_exact"]
        hats = [r["est_at_commit"]["scr_hat"] for r in rs]
        errs = [100 * (h - ex) / ex for h in hats]
        los = [r["est_at_commit"]["scr_lo"] for r in rs]
        his = [r["est_at_commit"]["scr_hi"] for r in rs]
        cov = sum(r["coverage"]["in_bound"] for r in rs) / sum(r["coverage"]["n"] for r in rs)
        cst = sum(r["coverage"]["in_stat3sigma"] for r in rs) / sum(r["coverage"]["n"] for r in rs)
        hi_max = None if any(h < 0 for h in his) else max(his)
        acc.append(dict(scr=s, exact=ex, hat_min=min(hats), hat_max=max(hats), err_mean=float(np.mean(errs)),
                        err_abs_max=float(np.max(np.abs(errs))), lo_min=min(los), hi_max=hi_max, coverage=cov, cov_stat=cst))
        A(f"| {s:g} | {ex:.3f} | {min(hats):.2f} to {max(hats):.2f} | {np.mean(errs):+.1f} | {min(los):.2f} | {hi_s(hi_max)} | "
          f"{100 * cov:.1f}% | {100 * cst:.1f}% |")
    out["estimator"] = acc
    n_cov = sum(1 for r in est["runs"] if r["coverage"]["in_bound"] == r["coverage"]["n"])
    A(f"\nThe worst-case interval held the true value at every pre-fault step in {n_cov} of {len(est['runs'])} runs. "
      "The point estimate is biased low (it reads the grid as weaker than it is) for SCR 1.5 to 7, and is within about 1% at "
      "SCR 10. The statistical 3-sigma band misses almost always below SCR 10, so the error is a bias, not noise. "
      "A low SCR reading makes the guard more conservative, not less.\n")

    A("### Which non-ideality causes the bias (no fault, seed 1)\n")
    A("| variant | SCR | SCR exact | SCR_hat | error % | SCR_lo | SCR_hi |")
    A("|---|---|---|---|---|---|---|")
    nrows = []
    for r in noni["runs"]:
        e = r["est_at_commit"]; ex = r["scr_true_exact"]
        nrows.append(dict(variant=r["variant"], scr=r["SCR"], hat=e["scr_hat"], err=100 * (e["scr_hat"] - ex) / ex,
                          lo=e["scr_lo"], hi=e["scr_hi"]))
        A(f"| {r['variant']} | {r['SCR']:g} | {ex:.3f} | {e['scr_hat']:.2f} | {100 * (e['scr_hat'] - ex) / ex:+.1f} | "
          f"{e['scr_lo']:.2f} | {hi_s(e['scr_hi'])} |")
    out["nonideal"] = nrows
    A("\nDither and filter here are the chosen ones; they were chosen with the delay on, so the no-delay rows are not tuned.\n")
    A("Spectrum of the dq current before the fault at SCR 3 (`sil_spectrum.json`, 3.5 to 5.5 s, frequencies in the estimator "
      "frame). `filtered` is what the RLS sees. `raw` is the unfiltered current sampled every 1 ms, so anything above 500 Hz is "
      "aliased and the listed frequency is not the true one.\n")
    A("| delay samples | SCR_hat | filtered: largest components (Hz: pu) | raw: largest components (Hz: pu) |")
    A("|---|---|---|---|")
    for o in spec["runs"]:
        t1 = ", ".join(f"{q['f_hz']:+.1f}: {q['amp']:.4f}" for q in o["I"]["top"][:3])
        t2 = ", ".join(f"{q['f_hz']:+.1f}: {q['amp']:.4f}" for q in o["I_raw"]["top"][:3])
        A(f"| {o['delay_samples']} | {o['scr_hat']:.2f} | {t1} | {t2} |")
    A("\nWith 1 or 2 samples of delay the unfiltered current carries a large fast oscillation (aliased in this trace); "
      "without delay the filtered current carries a slow 0.5 Hz component instead. The estimate error does not move "
      "monotonically with the delay. I did not isolate the mechanism of the bias.\n")

    # ---------------- closed loop
    A("## 2. Closed loop: tuner, guard, EMT fault sweep\n")
    tr = closed["runs"][0]["t_req"]
    A(f"Required ride-through time t_req = {tr:g} s (a design choice for this study). Sweep: SCR {list(closed['SCR'])}, "
      f"sag to {list(closed['VF'])} pu, fault duration {list(closed['TF'])} s, P = 1.0 pu, seed 1.\n")
    A("Policies (the setting is chosen once at 5.5 s and held):\n")
    A("- `fixed`: OpenIBR's default H = 2.5 s, D = 2 everywhere.")
    A("- `tuner`: a test-list tuner. From SCR_hat (nearest grid SCR) it takes the cheapest setting (lowest H, then lowest D) whose "
      "certified CCT for the shallow 0.5 pu sag alone covers t_req. Applied without a check.")
    A("- `guarded`: the same proposal through the guard with the estimator interval. A rejected proposal steps to the next setting in "
      "cost order until one is admitted. If none is admitted: `no certified setting`, keep the OpenIBR default, flag it.")
    A("- `guarded_oracle`: the same, but the guard gets the exact true SCR (zero width). Separates the estimator's effect from the guard's.\n")
    A("Ride-through = no pole slip (rotor angle swing vs the 60 Hz grid below 180 deg), settled frequency in the last 0.5 s "
      "(mean within 0.05 Hz and angle spread below 0.05 rad), and PWM never disabled after the fault starts.\n")

    runs = closed["runs"]
    nre = len(closed.get("retries", [])) + len(L("sil_closed_long.json").get("retries", []))
    A(f"Run stalls: {nre} sil_host processes in the sweeps stalled past the 120 s timeout, were killed and rerun with the same "
      "inputs (listed under `retries` in the JSON files). Each counted run is a completed rerun.\n")
    A("### Totals per policy\n")
    A("| policy | runs | ride through | slip | PWM trip | not settled (no slip) | no certified setting | settings used |")
    A("|---|---|---|---|---|---|---|---|")
    tot = {}
    for m in closed["modes"]:
        rs = [r for r in runs if r["mode"] == m]
        rt = sum(r["emt"]["ride_through"] for r in rs)
        sl = sum(r["emt"]["slipped"] for r in rs)
        tp = sum(r["emt"]["tripped"] for r in rs)
        ns = sum(1 for r in rs if not r["emt"]["settled"] and not r["emt"]["slipped"])
        nc = sum(r["used"]["no_certified_setting"] for r in rs)
        used = sorted({(r["used"]["H"], r["used"]["D"]) for r in rs})
        tot[m] = dict(runs=len(rs), ride=rt, slip=sl, trip=tp, unsettled=ns, no_cert=nc, used=used)
        A(f"| {m} | {len(rs)} | {rt} | {sl} | {tp} | {ns} | {nc} | {', '.join(f'({h:g}, {d:g})' for h, d in used)} |")
    out["closed_totals"] = tot

    A("\n### Per SCR (counts over 3 sags x 5 durations = 15 faults)\n")
    A("| SCR | policy | setting (H, D) | guard verdict on the tuner's proposal | rides through | slips | max swing deg |")
    A("|---|---|---|---|---|---|---|")
    per = []
    for s in closed["SCR"]:
        for m in closed["modes"]:
            rs = [r for r in runs if r["mode"] == m and r["SCR"] == s]
            hs = sorted({(r["used"]["H"], r["used"]["D"]) for r in rs})
            nc = any(r["used"]["no_certified_setting"] for r in rs)
            if m == "guarded_oracle":
                ver = "admitted" if all(r["oracle"]["proposal_admitted"] for r in rs) else (
                    "rejected" if not any(r["oracle"]["proposal_admitted"] for r in rs) else "mixed")
            else:
                ver = "admitted" if all(r["proposal"]["guard_admitted"] for r in rs) else (
                    "rejected" if not any(r["proposal"]["guard_admitted"] for r in rs) else "mixed")
            rt = sum(r["emt"]["ride_through"] for r in rs); sl = sum(r["emt"]["slipped"] for r in rs)
            sw = max(r["emt"]["max_swing_deg"] for r in rs)
            per.append(dict(scr=s, mode=m, used=hs, no_cert=nc, verdict=ver, ride=rt, slip=sl, max_swing=sw))
            A(f"| {s:g} | {m} | {', '.join(f'({h:g}, {d:g})' for h, d in hs)}{' (no certified setting)' if nc else ''} | "
              f"{ver if m in ('guarded', 'guarded_oracle') else '-'} | {rt}/{len(rs)} | {sl} | {sw:.1f} |")
    out["closed_per_scr"] = per

    # rejections
    rej = sum(1 for r in runs if r["mode"] == "guarded" and not r["proposal"]["guard_admitted"])
    rej_or = sum(1 for r in runs if r["mode"] == "guarded_oracle" and not r["oracle"]["proposal_admitted"])
    n_g = sum(1 for r in runs if r["mode"] == "guarded")
    A(f"\nGuard rejections of the tuner's proposal at the commit: {rej} of {n_g} guarded runs with the estimator interval, "
      f"{rej_or} of {n_g} with the true SCR.\n")
    out["rejections"] = dict(estimator=rej, oracle=rej_or, n=n_g)

    # admitted and slipped
    A("### Guard admitted a setting and the EMT run lost synchronism\n")
    bad = []
    for r in runs:
        if r["mode"] in ("guarded", "guarded_oracle") and r["used"]["guard_admitted"] and r["emt"]["slipped"]:
            bad.append(dict(mode=r["mode"], SCR=r["SCR"], VF=r["VF"], TF=r["TF"], H=r["used"]["H"], D=r["used"]["D"],
                            cct_lb=r["used"]["guard_cct_lb"], within_treq=r["TF"] <= r["t_req"] + 1e-9))
    within = [b for b in bad if b["within_treq"]]
    A(f"Admitted and slipped: {len(bad)} runs; of these, with fault duration at or below t_req (inside the certified duty): {len(within)}.\n")
    if bad:
        A("| policy | SCR | sag | duration | H | D | guard cct_lb | duration <= t_req |")
        A("|---|---|---|---|---|---|---|---|")
        for b in bad:
            A(f"| {b['mode']} | {b['SCR']:g} | {b['VF']:g} | {b['TF']:g} | {b['H']:g} | {b['D']:g} | {b['cct_lb']:g} | {b['within_treq']} |")
    out["admitted_and_slipped"] = bad

    # EMT vs phasor certificate, per run, for the setting actually used
    A("\n### EMT vs the phasor certificate\n")
    A("For every run, the phasor certificate of the setting actually used, at the grid SCR at or below the exact true SCR and at "
      "that sag, predicts ride-through if the fault duration is at most the certified CCT. Note the exact SCR of the harness "
      "network is a little below the nominal value (1.995 at nominal 2, 2.992 at 3, 4.974 at 5, 9.807 at 10, from R = 0.02 pu and "
      "the shunt), so nominal SCR 2 falls below the table (no certificate, and the oracle guard finds no certified setting there), "
      "SCR 3 uses the SCR 2 row, 5 uses 3, and 10 uses 5.\n")
    cats = defaultdict(int)
    dis = []
    for r in runs:
        c, exact = cert_cct(r["scr_true_exact"], r["used"]["H"], r["used"]["D"], r["VF"])
        if c is None:
            cats["no certificate (SCR below table)"] += 1
            continue
        pred = r["TF"] <= c + 1e-9
        emt = bool(r["emt"]["ride_through"])
        key = ("cert says ride, EMT rides" if pred and emt else "cert says ride, EMT FAILS" if pred else
               "cert says not certified, EMT rides" if emt else "cert says not certified, EMT fails")
        cats[key] += 1
        if pred and not emt:
            dis.append(dict(mode=r["mode"], SCR=r["SCR"], VF=r["VF"], TF=r["TF"], H=r["used"]["H"], D=r["used"]["D"], cct=c,
                            slipped=r["emt"]["slipped"], settled=r["emt"]["settled"], tripped=r["emt"]["tripped"]))
    A("| outcome | runs |")
    A("|---|---|")
    for k in ("cert says ride, EMT rides", "cert says ride, EMT FAILS", "cert says not certified, EMT rides",
              "cert says not certified, EMT fails", "no certificate (SCR below table)"):
        A(f"| {k} | {cats.get(k, 0)} |")
    out["cert_vs_emt"] = dict(cats)
    A("\nThe two disagree only in the conservative direction in this sweep: the certificate never predicted a ride-through that "
      "EMT missed, and every run the certificate did not cover still rode through in EMT.\n" if not dis and cats.get(
        "cert says not certified, EMT fails", 0) == 0 else "\nSee the cases listed below.\n")
    out["cert_ride_emt_fail"] = dis
    if dis:
        A("\nCases where the certificate predicts ride-through and EMT does not:\n")
        A("| policy | SCR | sag | duration | H | D | certified CCT | slipped | settled | tripped |")
        A("|---|---|---|---|---|---|---|---|---|---|")
        for d in dis:
            A(f"| {d['mode']} | {d['SCR']:g} | {d['VF']:g} | {d['TF']:g} | {d['H']:g} | {d['D']:g} | {d['cct']:g} | {d['slipped']} | {d['settled']} | {d['tripped']} |")
    # slips per policy listing
    slips = [r for r in runs if r["emt"]["slipped"]]
    if slips:
        A("\nAll slips in the sweep:\n")
        A("| policy | SCR | sag | duration | H | D | max swing deg |")
        A("|---|---|---|---|---|---|---|")
        for r in slips:
            A(f"| {r['mode']} | {r['SCR']:g} | {r['VF']:g} | {r['TF']:g} | {r['used']['H']:g} | {r['used']['D']:g} | {r['emt']['max_swing_deg']:.1f} |")
    else:
        A("\nNo run in the sweep slipped a pole, under any policy.\n")
    out["slips"] = [dict(mode=r["mode"], SCR=r["SCR"], VF=r["VF"], TF=r["TF"], H=r["used"]["H"], D=r["used"]["D"]) for r in slips]

    # long sags
    lg = L("sil_closed_long.json")
    A("\n### Long sags far beyond t_req (0 pu, 1 to 3 s)\n")
    A("No run in the main sweep slipped, so the same four policies were run on 0 pu sags of 1, 2 and 3 s to find where the EMT "
      "plant loses synchronism at all. These durations are far beyond every certified CCT (at most 0.60 s), so a slip here is not "
      "a soundness violation of the guard.\n")
    A("| SCR | duration s | fixed (2.5, 2) | tuner | guarded | guarded_oracle |")
    A("|---|---|---|---|---|---|")
    lrows = []
    for sc in lg["SCR"]:
        for tf in lg["TF"]:
            cells = []
            for m in lg["modes"]:
                r = next(x for x in lg["runs"] if x["SCR"] == sc and x["TF"] == tf and x["mode"] == m)
                tag = "SLIP" if r["emt"]["slipped"] else ("rides" if r["emt"]["ride_through"] else "fails")
                cells.append(f"({r['used']['H']:g}, {r['used']['D']:g}) {tag} {r['emt']['max_swing_deg']:.0f} deg")
                lrows.append(dict(scr=sc, tf=tf, mode=m, H=r["used"]["H"], D=r["used"]["D"], slipped=r["emt"]["slipped"],
                                  ride=r["emt"]["ride_through"], swing=r["emt"]["max_swing_deg"], admitted=r["used"]["guard_admitted"]))
            A(f"| {sc:g} | {tf:g} | " + " | ".join(cells) + " |")
    out["closed_long"] = lrows
    nsl = sum(1 for x in lrows if x["slipped"])
    A(f"\nSlips in the long-sag set: {nsl} of {len(lrows)} runs, all at 3 s. ")
    adm_sl = [x for x in lrows if x["slipped"] and x["admitted"] and x["mode"] in ("guarded", "guarded_oracle")]
    A(f"Guard-admitted settings that slipped there: {len(adm_sl)} (all at 3 s, 5x or more beyond the certified CCT).\n")

    # ---------------- timing
    A("\n## 3. Timing and footprint (x86 laptop, Windows; not a DSP)\n")
    A("Serial runs, one process, HIGH_PRIORITY_CLASS and a TIME_CRITICAL thread pinned to one core, SCR 1.5, 3 and 10, guarded "
      "policy, 0 pu sag for 0.3 s. QPC ticks are 100 ns, too coarse for one guard call, so each call is also timed with "
      "`rdtsc` between `lfence`s (TSC rate from QPC over the run). Per-call numbers include the timer overhead (shown). Step numbers "
      "come from runs with the per-call timers off. Budget per supervisory step: 50 us.\n")
    A("| rep | SCR | guard calls | per call p50 / p99 / p99.9 TSC ticks | per call p50 / p99 / max ns | rdtsc pair p50 ticks | "
      "step p50 / p99 / p99.9 / max us | steps over 50 us | full SIL steps over 50 us | wall s for sim s |")
    A("|---|---|---|---|---|---|---|---|---|---|")
    trows = []
    for rep in sorted({r["rep"] for r in timing["runs"]}):
        for s_ in (1.5, 3.0, 10.0):
            on = next(r for r in timing["runs"] if r["rep"] == rep and r["SCR"] == s_ and r["timing"]["per_call_timers"] == 1)
            off = next(r for r in timing["runs"] if r["rep"] == rep and r["SCR"] == s_ and r["timing"]["per_call_timers"] == 0)
            c = on["timing"]["guard_call_cycles"]; ct = on["timing"]["guard_call_tsc"]
            st = off["timing"]["supervisory_step"]
            row = dict(rep=rep, scr=s_, calls=on["timing"]["guard_calls"], cyc=c, call_ns=ct, tsc_pair=on["timing"]["tsc_pair_cycles_p50"],
                       step=st, step_over=off["timing"]["supervisory_overruns"], full_over=off["timing"]["full_step_overruns"],
                       full_n=off["timing"]["full_sil_step"]["n"], wall=off["timing"]["wall_s"], T=off["T"], tsc_hz=on["timing"]["tsc_hz"])
            trows.append(row)
            A(f"| {rep} | {s_:g} | {row['calls']} | {c['p50']} / {c['p99']} / {c['p999']} | {ct['p50_ns']:.0f} / {ct['p99_ns']:.0f} / {ct['max_ns']:.0f} | "
              f"{row['tsc_pair']} | {st['p50_ns'] / 1e3:.1f} / {st['p99_ns'] / 1e3:.1f} / {st['p999_ns'] / 1e3:.1f} / {st['max_ns'] / 1e3:.0f} | "
              f"{row['step_over']} of {st['n']} | {row['full_over']} of {row['full_n']} | {row['wall']:.2f} for {row['T']:g} |")
    out["timing"] = trows
    p50s = [r["cyc"]["p50"] - r["tsc_pair"] for r in trows]
    A(f"\nTSC ticks are at the invariant TSC rate, not core clock cycles. The core clock follows the laptop's power state, so "
      f"these times hold for the state the laptop was in during these runs. Per-call p50 minus the rdtsc pair overhead: {min(p50s)} to {max(p50s)} "
      f"ticks over the {len(trows)} runs.\n")
    A(f"TSC rate measured {trows[0]['tsc_hz'] / 1e9:.2f} GHz. The supervisory step includes the estimator (PLL, moving "
      "average, RLS, a 100-sample slice of the bound pass) and the guard search (up to 9 candidates, each checked over the SCR "
      "interval). The max column is not a worst-case execution time: it includes operating-system preemption, and Windows "
      "is not a real-time OS.\n")
    A("Guard object size (gcc, x86-64, `objdump -h`, `sil_footprint.json`):\n")
    A("| object | flags | code (.text) bytes | constant tables (.rdata) bytes | RAM (.data + .bss) bytes |")
    A("|---|---|---|---|---|")
    for name, flag in (("holdfast_guard_openibr.o", "-O2"), ("holdfast_guard_openibr_Os.o", "-Os"),
                       ("holdfast_guard_repo.o", "-O2"), ("holdfast_guard_repo_Os.o", "-Os"), ("sil_est.o", "-O2")):
        o = foot["objects"][name]
        label = {"holdfast_guard_openibr.o": "guard, OpenIBR tables (used in the loop)",
                 "holdfast_guard_openibr_Os.o": "guard, OpenIBR tables",
                 "holdfast_guard_repo.o": "guard, repo generic tables",
                 "holdfast_guard_repo_Os.o": "guard, repo generic tables",
                 "sil_est.o": "estimator code (state is separate)"}[name]
        A(f"| {label} | {flag} | {o['code_bytes']} | {o['const_data_bytes']} | {o['rw_data_bytes']} |")
    est_bytes = timing["runs"][0].get("est_state_bytes")
    A(f"\nThe guard uses no RAM of its own (no globals, no heap); its stack use is a few locals. The estimator state "
      f"(`sil_est`, mostly the 8000-sample history for the bound) is {est_bytes} bytes, too large for many DSPs as written; "
      "a shorter history or a recursive bound would be needed there.\n")
    out["footprint"] = {k: dict(code=v["code_bytes"], rdata=v["const_data_bytes"], ram=v["rw_data_bytes"]) for k, v in foot["objects"].items()}
    out["est_state_bytes"] = est_bytes

    # ---------------- limits
    A("## Limits\n")
    A("- Software in the loop on a PC, not hardware in the loop: no real ADC, PWM or DSP. The fixed step is simulated time; the "
      "loop is not paced to a wall clock. Overruns above count compute time against the 50 us budget.")
    A("- One inverter, OpenIBR's own test network (a Thevenin source behind R + jX with a solver filter), balanced EMF sags only. "
      "No unbalanced faults, phase jumps, or frequency events in this loop.")
    A("- The guard tables come from the phasor certificate of the OpenIBR model at P = 1.0 pu, on a 3 x 3 x 3 grid with no cell "
      "proofs, so only 27 settings can ever be admitted, and SCR between grid values is snapped down (decision marked not proved). "
      "SCR above 5 uses the SCR 5 row.")
    A("- The estimator interval is worst case only under its own assumption (equation errors at most 1.5 times the largest fit "
      "residual). It held in these runs; it is not a proof. The point estimate is biased low at SCR 1.5 to 7 with the transport delay on.")
    A("- The estimator needs a 0.1 pu reactive dither. That is a real cost and is larger than a \"small\" natural variation.")
    A("- The tuner is a simple test-list rule for this model, not the learned policy in `learn/` (that policy outputs the generic "
      "model's settings, D 5 to 40, which OpenIBR does not use).")
    A("- The design grid for the estimator was chosen on SCR 1.5, 3 and 10, seed 1; these are part of the evaluation set.")
    im = [r["emt"]["imax_pu"] for r in runs]
    A(f"- Peak instantaneous phase current after fault onset, as sampled by the ADC model, ranged {min(im):.2f} to {max(im):.2f} pu "
      "of rated peak across the main sweep, above OpenIBR's 1.6 pu current limit setting (field `imax_pu`). I did not analyse it.")
    A("- One seed in the fault sweep. Timing is x86 under Windows; a C2000 or similar target still has to be measured.\n")
    A("## Reproduce\n")
    A("```\nsh adapters/openibr/sil/build.sh          # needs ~/OpenIBR on branch harness/scripted-fault-sweeps and gcc (msys64 ucrt64)\n"
      "cd adapters/openibr/sil\npython run_sil.py design\npython run_sil.py estimator\npython run_sil.py nonideal\n"
      "python run_sil.py closed\npython run_sil.py spectrum\npython run_sil.py timing     # run alone\npython run_sil.py footprint\n"
      "python make_result.py\n```\n")
    A("OpenIBR is Apache 2.0, copyright 2025 Heron Power Electronics Company. The SIL links its sources from a local checkout at "
      "build time and does not copy them into this repo.\n")
    (REPO / "RESULT_SIL.md").write_text("\n".join(md), encoding="utf-8")
    json.dump(out, open(HERE / "sil_summary.json", "w"), indent=1, default=str)
    print("wrote RESULT_SIL.md and sil_summary.json")


if __name__ == "__main__":
    main()
