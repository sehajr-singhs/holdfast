"""Every number on the Holdfast site and in the whitepaper comes from here.

numbers.load() reads the repo's result JSON files (and two source-code constants) and returns:
  N: dict of scalar strings, keyed by letters-only names (they double as LaTeX macro names)
  T: dict of tables, each {"head": [...], "rows": [[...], ...], "src": "file"}
  SRC: dict key -> source file, for the audit list written by build.py
Nothing here is typed by hand except labels and the formatting rules.
Pending parts (fleet certificate, joint IEEE 2800 certificate) are looked up by pending(); missing files give None.
"""
import json, pathlib, re
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]


def _j(rel):
    return json.load(open(ROOT / rel, encoding="utf-8"))


def f1(x): return f"{x:.1f}"
def f2(x): return f"{x:.2f}"
def f0(x): return f"{x:.0f}"
def ms(x): return f"{1000 * x:.1f}"
def ms0(x): return f"{1000 * x:.0f}"
def pct(x): return f"{100 * x:.0f}"
def comma(n): return f"{int(n):,}"
def num(x):
    """Grid values as the repo writes them: 1.5, 2, 10, 0.5."""
    return f"{x:g}"


class Book:
    def __init__(self):
        self.N, self.T, self.SRC = {}, {}, {}

    def put(self, key, val, src):
        assert re.fullmatch(r"[A-Za-z]+", key), key
        assert key not in self.N, f"duplicate {key}"
        self.N[key] = str(val); self.SRC[key] = src

    def table(self, key, head, rows, src):
        self.T[key] = {"head": head, "rows": [[str(c) for c in r] for r in rows], "src": src}


def load():
    b = Book(); p = b.put

    # ---------- envelope at grid points (verify/envelope.json)
    s = "verify/envelope.json"; e = _j(s)
    cct = np.array(e["cct"], float); tru = np.array(e["true_cct"], float)
    p("envPoints", cct.size, s); p("envViolations", e["soundness_violations"], s)
    p("envScrLo", num(min(e["SCR"])), s); p("envScrHi", num(max(e["SCR"])), s)
    p("envHLo", num(min(e["H"])), s); p("envHHi", num(max(e["H"])), s)
    p("envDLo", num(min(e["D"])), s); p("envDHi", num(max(e["D"])), s)
    p("envSags", ", ".join(num(v) for v in e["VF"]), s)
    p("envSagsSlash", " / ".join(num(v) for v in e["VF"]), s)
    p("envNSags", len(e["VF"]), s)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = cct / tru
    p("envTightMedian", f2(np.median(r)), s)
    m = tru >= 0.05
    p("envTightMedianFifty", f2(np.median(r[m])), s); p("envTightMin", f2(r[m].min()), s); p("envTightMax", f2(r[m].max()), s)

    # ---------- model constants (verify/model.py source)
    ms_ = (ROOT / "verify/model.py").read_text(encoding="utf-8")
    for key, name in [("modelXv", "XV"), ("modelR", "R"), ("modelImax", "IMAX"), ("modelE", "E")]:
        p(key, re.search(rf"^{name}\s*=\s*([0-9.]+)", ms_, re.M).group(1), "verify/model.py")
    p("modelHz", f0(float(re.search(r"^W0\s*=\s*2 \* np\.pi \* ([0-9.]+)", ms_, re.M).group(1))), "verify/model.py")

    # ---------- 2-D cells (verify/cells.json, bench/cell_soundness.json)
    s = "verify/cells.json"; c = _j(s)
    ec = np.array(c["env_cell"], float); co = np.array(c["corner"], float)
    rr = ec / co
    p("cellsN", rr.size, s); p("cellsMedianPct", pct(np.median(rr)), s)
    p("cellsMinPct", pct(rr.min()), s); p("cellsMaxPct", pct(rr.max()), s); p("cellsDepth", c["max_depth"], s)
    s = "bench/cell_soundness.json"; cs = _j(s)
    p("cellSndSamples", cs["samples"], s); p("cellSndFaults", comma(cs["total_tested"]), s); p("cellSndSlips", cs["total_slipped"], s)

    # ---------- 3-D cells (verify/cells3d.json, verify/cells3d_p0.json)
    s = "verify/cells3d.json"; A = _j(s); P = _j("verify/cells3d_p0.json")
    ca = np.array(A["env_cell"], float); cb = np.array(P["env_cell"], float); nsub = A["nsub"]
    NAMES = ["10 to inf", "5 to 10", "3 to 5", "2 to 3", "1.5 to 2"]
    H_, D_ = A["H"], A["D"]
    p("scrCells", ca.shape[0], s); p("scrSub", nsub, s); p("hdCells", (len(H_) - 1) * (len(D_) - 1), s)
    p("cellsBoxes", comma(A["boxes"]), s); p("cellsCapMs", ms0(A["tmax"]), s); p("cellsDtMs", ms(A["dt"]), s)
    p("cellsInflation", f"{A['inflation']:.0e}".replace("e-0", "e-"), s)
    band = lambda g: ca[g * nsub:(g + 1) * nsub].min(axis=0)
    weak, strong = band(4), band(0)
    p("weakBandLo", ms(weak.min()), s); p("weakBandHi", ms(weak.max()), s)
    p("strongBandLo", ms(strong.min()), s); p("strongBandHi", ms(strong.max()), s)
    rows = []
    for j in range(len(H_) - 1):
        for k in range(len(D_) - 1):
            vals = [ca[g * nsub:(g + 1) * nsub, j, k].min() for g in range(5)][::-1]
            rows.append([f"{num(H_[j])} to {num(H_[j + 1])}", f"{num(D_[k])} to {num(D_[k + 1])}"] + [ms(v) for v in vals])
    b.table("rated", ["H cell [s]", "D cell"] + [f"SCR {n}" for n in NAMES[::-1]], rows, s)
    p("powerBoxes", comma(P["boxes"]), "verify/cells3d_p0.json")
    pe = P["p_edges"]; p("pLo", f"{pe[0]:.1f}", "verify/cells3d_p0.json"); p("pHi", f"{pe[-1]:.1f}", "verify/cells3d_p0.json")
    TQ = [0.04, 0.08, 0.12, 0.15]
    rows = []
    for g in range(5)[::-1]:
        row = [NAMES[g]]
        for t in TQ:
            best = None
            for q in range(cb.shape[0])[::-1]:
                v = cb[q, g * nsub:(g + 1) * nsub].min(axis=0)
                if (v >= t).any():
                    best = pe[q + 1]; break
            row.append("none" if best is None else f2(best))
        rows.append(row)
    b.table("ceiling", ["SCR interval"] + [f"t_req {ms0(t)} ms" for t in TQ], rows, "verify/cells3d_p0.json")
    # weakest band at 40 ms, read back from the table just built
    p("ceilWeakForty", rows[0][1], "verify/cells3d_p0.json")
    s = "verify/cellkern_check.json"; k = _j(s)
    p("kernBoxes", k["boxes"], s); p("kernIdentical", k["identical"], s)
    p("kernValues", comma(k["table_A_recomputed_with_c"]["values"]), s)
    p("kernPySec", f0(k["table_A_recomputed_with_c"]["python_seconds"]), s); p("kernCSec", f0(k["table_A_recomputed_with_c"]["c_seconds"]), s)

    # ---------- soundness of the 3-D cells through the C guard
    s = "bench/cell3d_soundness.json"; sn = _j(s)
    p("sndFaults", comma(sn["total_faults_simulated"]), s); p("sndSlips", sn["total_slipped"], s)
    pt, iv, dr, pz = sn["point_scr"], sn["scr_interval"], sn["derate"], sn["p0_table"]
    rows = [
        ["off-grid SCR point, rated power", pt["samples"], comma(pt["faults_simulated"]), pt["slipped"], pt["bracket_violations"]],
        ["SCR interval, 5 SCR values per interval", f"{iv['samples']} ({iv['proved']} proved)", comma(iv["faults_simulated"]), iv["slipped"], iv["bracket_violations"]],
        ["derate, any (H, D)", f"{dr['any_HD']['requests']} ({dr['any_HD']['proved']} proved)", comma(dr["any_HD"]["faults_simulated"]), dr["any_HD"]["slipped"], dr["any_HD"]["bracket_violations"]],
        ["derate, fixed (H, D)", f"{dr['fixed_HD']['requests']} ({dr['fixed_HD']['proved']} proved)", comma(dr["fixed_HD"]["faults_simulated"]), dr["fixed_HD"]["slipped"], dr["fixed_HD"]["bracket_violations"]],
        ["power table directly", pz["samples"], comma(pz["faults_simulated"]), pz["slipped"], pz["bracket_violations"]],
        ["total", "", comma(sn["total_faults_simulated"]), sn["total_slipped"], ""],
    ]
    b.table("soundness", ["check", "samples", "faults simulated", "slips", "bracket violations"], rows, s)
    s = "bench/cell3d_soundness_recheck.json"; rc = _j(s)
    p("recheckFaults", comma(rc["total_faults_simulated"]), s); p("recheckSlips", rc["total_slipped"], s)
    s = "bench/cell3d_tightness.json"; tt = _j(s)
    p("tightSamples", tt["samples"], s); p("tightMedian", f2(tt["proved_over_true_median"]), s)
    p("tightMin", f2(tt["proved_over_true_min"]), s); p("tightMax", f2(tt["proved_over_true_max"]), s)
    p("tightAbove", tt["proved_above_true"], s)
    s = "bench/derate_table.json"; dt = _j(s); pv = dt["proved_vs_snap"]
    p("snapSamples", comma(pv["samples"]), s); p("snapMedian", f2(pv["proved_over_snap_median"]), s)
    p("snapMin", f2(pv["proved_over_snap_min"]), s); p("snapMax", f2(pv["proved_over_snap_max"]), s); p("snapBelow", pv["proved_below_snap"], s)

    # ---------- guard
    s = "guard/test_guard.json"; g = _j(s)
    p("guardChecks", g["checks"], s); p("guardFailed", g["checks_failed"], s)
    p("nsRangePoint", f0(g["ns_range_point"]), s); p("nsRangePm", f0(g["ns_range_pm20pct"]), s)
    p("nsAdmit", f0(g["ns_admit_rel_err_0.2"]), s)
    p("nsDerateFixed", f0(g["ns_derate_fixed_HD"]), s); p("nsDerateAny", f0(g["ns_derate_any_HD"]), s)
    b.table("guardtime", ["call", "ns per decision"], [
        ["hf_guard_admit, SCR error 20% (interval path)", f0(g["ns_admit_rel_err_0.2"])],
        ["hf_guard_admit_range, one SCR value", f0(g["ns_range_point"])],
        ["hf_guard_admit_range, SCR +-20%", f0(g["ns_range_pm20pct"])],
        ["hf_guard_derate, fixed (H, D)", f0(g["ns_derate_fixed_HD"])],
        ["hf_guard_derate, any (H, D)", f0(g["ns_derate_any_HD"])]], s)
    s = "bench/repro_check.json"; rp = _j(s)
    p("reproN", len(rp), s); p("reproSame", sum(1 for v in rp.values() if v["identical_to_committed"] and v["exit_code"] == 0), s)

    # ---------- rule benchmark
    s = "bench/benchmark.json"; bm = _j(s)
    p("benchTreqMs", ms0(bm["T_REQ"]), s); nsites = len(bm["rows"]); p("benchSites", nsites, s)
    pol = [("fixed", "fixed (one setting for every site)"), ("adaptive", "adaptive, tuned on a test list"), ("guarded", "adaptive + Holdfast guard")]
    rows = []
    for key, lab in pol:
        fails = [r["SCR"] for r in bm["rows"] if r[key]["rides_all"] is False]
        none = [r["SCR"] for r in bm["rows"] if r[key]["H"] is None]
        hs = [r[key]["H"] for r in bm["rows"] if r[key]["H"] is not None]
        fs = f"{len(fails)} of {nsites}" + (f" (SCR {', '.join(num(x) for x in fails)})" if fails else "")
        ns = f"{len(none)}" + (f" (SCR {', '.join(num(x) for x in none)})" if none else "")
        rows.append([lab, fs, ns, f2(np.mean(hs)) + " s"])
        p({"fixed": "benchFixed", "adaptive": "benchList", "guarded": "benchGuard"}[key] + "Fails", len(fails), s)
        p({"fixed": "benchFixed", "adaptive": "benchList", "guarded": "benchGuard"}[key] + "MeanH", f2(np.mean(hs)), s)
        if key == "guarded":
            p("benchGuardNone", len(none), s); p("benchGuardNoneScr", ", ".join(num(x) for x in none), s)
    b.table("bench", ["policy", "sites failing a required sag", "sites flagged no certified setting", "mean H where a setting was used"], rows, s)

    s = "bench/benchmark_learned.json"; bl = _j(s); sm = bl["summary"]
    lab = {"fixed": "fixed", "test_list": "test-list rule", "learned": "learned MLP, unchecked", "learned_guarded": "learned MLP + guard"}
    rows = [[lab[k], f"{sm[k]['fails']} of {len(bl['rows'])}", sm[k]["no_certified_setting"], f2(sm[k]["mean_H"]) + " s"] for k in bl["policies"]]
    b.table("learned", ["policy", "sites failing a required sag", "no certified setting", "mean H"], rows, s)
    p("learnedFails", sm["learned"]["fails"], s); p("learnedGuardFails", sm["learned_guarded"]["fails"], s)
    s = "learn/policy.json"; lp = _j(s)
    p("mlpHidden", lp["hidden"], s); p("mlpTrain", lp["n_train"], s); p("mlpActions", len(lp["H_grid"]) * len(lp["D_grid"]), s)

    s = "bench/benchmark_scr_interval.json"; si = _j(s)
    p("sweepErr", pct(si["scr_rel_err"]), s)
    rows = []
    for ek, v in si["by_e"].items():
        lg = v["summary"]["learned_guarded"]
        rows.append([ek, lg["fails"], lg["no_certified_setting"], lg["derated_sites"], lg["derate_failures"], lg["tripped_sites"], lg["sites_true_scr_outside_interval"]])
    b.table("sweep", ["SCR error e", "guarded fails", "no setting at rated power", "derated (proved)", "derated sites that fail in simulation", "still no proved power", "true SCR outside the interval"], rows, s)
    p("sweepMaxFails", max(int(r[1]) for r in rows), s)

    # ---------- OpenIBR certificate and EMT replay
    s = "adapters/openibr/envelope_openibr.json"; oe = _j(s)
    occ = np.array(oe["cct"], float)
    p("oibPoints", oe["n_points"], s); p("oibCctLo", f2(occ.min()), s); p("oibCctHi", f2(occ.max()), s)
    p("oibCapped", int((occ >= max(oe["tf_scan"]) - 1e-9).sum()), s)
    p("oibH", ", ".join(num(x) for x in oe["H"]), s); p("oibD", ", ".join(num(x) for x in oe["D"]), s)
    p("oibScr", ", ".join(num(x) for x in oe["SCR"]), s)
    s = "adapters/openibr/replay.json"; rpl = _j(s)
    p("rpPoints", rpl["n_points_replayed"], s); p("rpRuns", rpl["runs"], s)
    p("rpRide", rpl["soundness"]["riding_through"], s); p("rpN", rpl["soundness"]["n"], s)
    p("rpMarginRide", rpl["margin"]["riding_through"], s); p("rpMarginN", rpl["margin"]["n"], s)
    off = {round(x["TF"] - x["certified_cct"], 6) for x in rpl["rows"] if x["kind"] != "certified"}
    assert len(off) == 1; p("rpMarginS", f"{off.pop():g}", s)

    # ---------- virtual HIL (adapters/openibr/sil)
    s = "adapters/openibr/sil/sil_summary.json"; S = _j(s)
    src = (ROOT / "adapters/openibr/sil/sil_host.c").read_text(encoding="utf-8")
    kplant = float(re.search(r"#define DT_PLANT\s+\(1\.0 / ([0-9.e]+)\)", src).group(1))
    sup = int(re.search(r"#define SUP_SUB\s+(\d+)", src).group(1)); dll = int(re.search(r"#define DLL_SUB\s+(\d+)", src).group(1))
    p("silPlantKhz", f0(kplant / 1000), "adapters/openibr/sil/sil_host.c")
    p("silStepUs", f0(1e6 * sup / kplant), "adapters/openibr/sil/sil_host.c")
    p("silCtrlKhz", f0(kplant / dll / 1000), "adapters/openibr/sil/sil_host.c")
    hdr = (ROOT / "adapters/openibr/sil/sil_est.h").read_text(encoding="utf-8")
    p("estKappa", re.search(r"#define SIL_EST_KAPPA\s+([0-9.]+)", hdr).group(1), "adapters/openibr/sil/sil_est.h")
    p("oibNP", len(oe["P"]), "adapters/openibr/envelope_openibr.json"); p("oibNVF", len(oe["VF"]), "adapters/openibr/envelope_openibr.json")
    run0 = _j("adapters/openibr/sil/sil_closed.json")["runs"][0]
    p("silAdcBits", run0["adc_bits"], "adapters/openibr/sil/sil_closed.json")
    p("silDelay", run0["delay_samples"], "adapters/openibr/sil/sil_closed.json")
    p("silDelayUs", f0(run0["delay_samples"] * 1e6 * sup / kplant), "adapters/openibr/sil/sil_closed.json")
    p("silNoise", f"{run0['noise_v_pu']:g}", "adapters/openibr/sil/sil_closed.json")
    p("silDither", f"{run0['q_dither_pu']:g}", "adapters/openibr/sil/sil_closed.json")
    p("silDitherHz", run0["f_dither_hz"], "adapters/openibr/sil/sil_closed.json")
    p("silTreq", f"{run0['t_req']:g}", "adapters/openibr/sil/sil_closed.json")
    est = S["estimator"]
    p("estRuns", len(_j("adapters/openibr/sil/sil_estimator.json")["runs"]), "adapters/openibr/sil/sil_estimator.json")
    p("estCovered", sum(1 for r in _j("adapters/openibr/sil/sil_estimator.json")["runs"] if r["coverage"]["in_bound"] == r["coverage"]["n"]), "adapters/openibr/sil/sil_estimator.json")
    low = [x for x in est if x["scr"] <= 5]
    p("estBiasLo", f0(min(-x["err_mean"] for x in low)), s); p("estBiasHi", f0(max(-x["err_mean"] for x in low)), s)
    top = max(est, key=lambda x: x["scr"]); p("estTopScr", num(top["scr"]), s); p("estTopErr", f"{top['err_mean']:+.1f}", s)
    s3 = [x for x in est if x["scr"] == 3][0]; p("estThreeLo", f2(s3["lo_min"]), s); p("estThreeHi", f2(s3["hi_max"]), s)
    rows = []
    for x in est:
        rows.append([num(x["scr"]), f"{x['exact']:.3f}", f"{x['hat_min']:.2f} to {x['hat_max']:.2f}", f"{x['err_mean']:+.1f}",
                     f2(x["lo_min"]), "unbounded" if x["hi_max"] is None or x["hi_max"] < 0 else f2(x["hi_max"]), f"{100 * x['coverage']:.1f}%", f"{100 * x['cov_stat']:.1f}%"])
    b.table("estimator", ["SCR nominal", "SCR exact", "SCR_hat (min to max)", "error % (mean)", "SCR_lo (min)", "SCR_hi (max)", "bound coverage", "3-sigma coverage"], rows, s)
    tot = S["closed_totals"]; nruns = sum(v["runs"] for v in tot.values())
    p("silRuns", nruns, s); p("silRide", sum(v["ride"] for v in tot.values()), s)
    lab = {"fixed": "fixed (OpenIBR default)", "tuner": "test-list tuner, unchecked", "guarded": "tuner + guard, estimated SCR interval", "guarded_oracle": "tuner + guard, true SCR"}
    rows = [[lab[k], v["runs"], v["ride"], v["slip"], v["trip"], v["unsettled"], v["no_cert"], ", ".join(f"({num(a)}, {num(c)})" for a, c in v["used"])] for k, v in tot.items()]
    b.table("silTotals", ["policy", "runs", "ride through", "slip", "PWM trip", "not settled", "no certified setting", "settings used"], rows, s)
    p("silRej", S["rejections"]["estimator"], s); p("silRejN", S["rejections"]["n"], s)
    p("silAdmSlip", len(S["admitted_and_slipped"]), s)
    cv = S["cert_vs_emt"]
    p("cvRideRide", cv.get("cert says ride, EMT rides", 0), s); p("cvRideFail", len(S["cert_ride_emt_fail"]), s)
    p("cvNotRide", cv.get("cert says not certified, EMT rides", 0), s); p("cvNone", cv.get("no certificate (SCR below table)", 0), s)
    p("cvNotFail", cv.get("cert says not certified, EMT fails", 0), s)
    p("silSlips", len(S["slips"]), s)
    lg = S["closed_long"]
    p("longRuns", len(lg), s); p("longSlips", sum(r["slipped"] for r in lg), s)
    p("longSlipTf", ", ".join(sorted({num(r["tf"]) for r in lg if r["slipped"]})), s)
    p("longAdmSlip", sum(1 for r in lg if r["slipped"] and r["admitted"] and r["mode"] in ("guarded", "guarded_oracle")), s)
    tm = S["timing"]
    net = [r["cyc"]["p50"] - r["tsc_pair"] for r in tm]
    p("tmRuns", len(tm), s); p("tmNetLo", min(net), s); p("tmNetHi", max(net), s)
    p("tmStepLo", f1(min(r["step"]["p50_ns"] for r in tm) / 1000), s); p("tmStepHi", f1(max(r["step"]["p50_ns"] for r in tm) / 1000), s)
    p("tmGhz", f2(np.mean([r["tsc_hz"] for r in tm]) / 1e9), s)
    fp = S["footprint"]["holdfast_guard_openibr.o"]
    p("fpCode", fp["code"], s); p("fpTables", fp["rdata"], s); p("fpRam", fp["ram"], s)
    p("fpCodeOs", S["footprint"]["holdfast_guard_openibr_Os.o"]["code"], s)
    p("estStateBytes", comma(S["est_state_bytes"]), s)
    rows = [[k.replace(".o", ""), v["code"], v["rdata"], v["ram"]] for k, v in S["footprint"].items()]
    b.table("footprint", ["object", "code (.text) bytes", "tables (.rdata) bytes", "RAM bytes"], rows, s)

    # ---------- phase jumps and frequency events
    s = "verify/phasejump.json"; pj = _j(s)
    p("pjPoints", pj["soundness"]["positive"]["simulated"], s)
    p("pjSlips", pj["soundness"]["positive"]["slips"] + pj["soundness"]["negative"]["slips"], s)
    p("pjMargin", f1(pj["soundness"]["positive"]["margin_deg"]), s)
    s = "verify/phasejump_ieee.json"; pi = _j(s)
    p("ieeeReq", f0(pi["requirement_deg"]), s); p("ieeeN", pi["points_total"], s)
    p("ieeePosBelow", len(pi["positive_below_25"]), s); p("ieeeNegBelow", len(pi["negative_below_25"]), s)
    rows = [[num(x["P0"]), num(x["SCR"]), f1(x["theta_pos_deg"]), f1(x["theta_neg_deg"]),
             "below" if x["theta_pos_deg"] < pi["requirement_deg"] or x["theta_neg_deg"] < pi["requirement_deg"] else "meets"] for x in pi["points"]]
    b.table("ieee", ["P0 [pu]", "SCR", "certified + jump [deg]", "certified - jump [deg]", f"vs {f0(pi['requirement_deg'])} deg"], rows, s)
    p("ieeeBothOk", sum(1 for r in rows if r[4] == "meets"), s)
    s = "verify/freq_event.json"; fe = _j(s)
    b.table("freq", ["event", "rides through / total"], [[ev["name"], f"{ev['passed']} / {ev['total']}"] for ev in fe["events"]], s)
    p("freqT", f0(fe["T"]), s)
    return b


# ---------- pending parts: render only if their result files exist
PENDING = {
    "fleet": {
        "title": "Fleet certificate",
        "files": ["RESULT_FLEET.md", "verify/fleet/RESULT_FLEET.md", "verify/fleet/RESULT.md"],
    },
    "joint": {
        "title": "Joint IEEE 2800 certificate, ISS proof for voltage-loop models, estimator fix",
        "files": ["RESULT_P2.md"],
    },
}


def pending(name):
    """Return (path, markdown text) of the first result file that exists for a pending part, else None."""
    for rel in PENDING[name]["files"]:
        f = ROOT / rel
        if f.exists():
            return rel, f.read_text(encoding="utf-8")
    return None


def readme_limits():
    """The README's Limits section and the P1 'Not proved' bullet, verbatim (markdown bullets)."""
    t = (ROOT / "README.md").read_text(encoding="utf-8")
    sec = re.search(r"^## Limits\n(.*?)(?=^## )", t, re.S | re.M).group(1)
    items = _bullets(sec)
    p1 = re.search(r"<!-- P1 -->(.*?)<!-- /P1 -->", t, re.S)
    if p1:
        items += [x for x in _bullets(p1.group(1)) if x.startswith("Not proved")]
    return items


def _bullets(sec):
    out, cur = [], None
    for line in sec.splitlines():
        if line.startswith("- "):
            if cur: out.append(cur)
            cur = line[2:].strip()
        elif cur is not None and line.startswith("  ") and line.strip():
            cur += " " + line.strip()
        elif cur is not None and not line.strip():
            out.append(cur); cur = None
    if cur: out.append(cur)
    return out


if __name__ == "__main__":
    bk = load()
    for k, v in bk.N.items():
        print(f"{k:22s} {v:28s} {bk.SRC[k]}")
    for k, v in bk.T.items():
        print("table", k, len(v["rows"]), "rows from", v["src"])
    for n in PENDING:
        print("pending", n, "present" if pending(n) else "missing")
