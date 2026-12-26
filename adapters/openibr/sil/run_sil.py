"""Drive the SIL host (build/sil_host.exe) over sweeps and write JSON results next to this file.

  python run_sil.py design     estimator design grid (dither amplitude/frequency, filter lag, forgetting), no fault
  python run_sil.py estimator  estimator error vs the true harness SCR, SCR 1.5 to 10, several noise seeds, no fault
  python run_sil.py closed     closed loop: fixed / tuner / guarded over SCR x sag depth x fault duration
  python run_sil.py nonideal   closed loop at one SCR with the non-idealities switched off one by one
Every number in the result files comes from a run of sil_host.exe; this script only collects and counts.
"""
import json
import os
import pathlib
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = pathlib.Path(__file__).resolve().parent
EXE = HERE / "build" / "sil_host.exe"
WORKERS = 4
RETRIES = []
BASE = dict(HARNESS_SWEEP="1", HARNESS_P_KW="1000", HARNESS_T0="6.0", SIL_TCOMMIT="5.5", SIL_TEST0="2.6")


def run_one(cfg):
    env = dict(os.environ)
    env["PATH"] = r"C:\msys64\ucrt64\bin;" + env["PATH"]
    env.update(BASE)
    env.update({k: str(v) for k, v in cfg.items()})
    if "HARNESS_T" not in cfg:
        env["HARNESS_T"] = str(float(env["HARNESS_T0"]) + float(env.get("HARNESS_TF", "0.1")) + 4.0)
    for attempt in range(3):   # a run takes 1 to 5 s; a rare stalled process is killed and rerun, and counted
        try:
            out = subprocess.run([str(EXE)], env=env, capture_output=True, text=True, timeout=120)
            break
        except subprocess.TimeoutExpired:
            RETRIES.append(dict(cfg))
    else:
        raise RuntimeError(f"sil_host timed out 3 times for {cfg}")
    if out.returncode != 0:
        raise RuntimeError(f"sil_host failed for {cfg}: {out.stderr[-500:]}")
    return json.loads(out.stdout.strip().splitlines()[-1])


def run_many(cfgs):
    t0 = time.time()
    with ThreadPoolExecutor(WORKERS) as ex:
        res = list(ex.map(run_one, cfgs))
    return res, round(time.time() - t0, 1)


NO_FAULT = dict(HARNESS_VF="1.0", HARNESS_TF="0.1", SIL_MODE="fixed")


def design():
    cfgs = []
    for qd in (0.1,):
        for fd in (1.0, 2.0, 3.0, 5.0, 8.0):
            for tf in (0.01, 0.02, 0.05):
                for delay in (0, 2):
                    for scr in (1.5, 3.0, 10.0):
                        cfgs.append(dict(NO_FAULT, HARNESS_SCR=scr, SIL_QDITHER=qd, SIL_FDITHER=fd, SIL_TAU_F=tf,
                                         SIL_DELAY=delay, SIL_SEED=1))
    res, sec = run_many(cfgs)
    json.dump(dict(what="estimator design grid, no fault, seed 1, value at commit time (5.5 s)", seconds=sec, retries=RETRIES,
                   runs=res), open(HERE / "sil_design.json", "w"), indent=1)
    print(f"design: {len(res)} runs in {sec} s")


def estimator(seeds=(1, 2, 3, 4, 5)):
    cfgs = [dict(NO_FAULT, HARNESS_SCR=s, SIL_SEED=k) for s in (1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0) for k in seeds]
    res, sec = run_many(cfgs)
    json.dump(dict(what="estimator vs true harness SCR, no fault, value at commit time (5.5 s)", seconds=sec,
                   runs=res), open(HERE / "sil_estimator.json", "w"), indent=1)
    print(f"estimator: {len(res)} runs in {sec} s")


SCRS = (1.5, 2.0, 3.0, 5.0, 10.0)
VFS = (0.0, 0.3, 0.5)
TFS = (0.1, 0.2, 0.3, 0.45, 0.6)
MODES = ("fixed", "tuner", "guarded", "guarded_oracle")


def closed():
    cfgs = [dict(HARNESS_SCR=s, HARNESS_VF=v, HARNESS_TF=tf, SIL_MODE=m, SIL_SEED=1)
            for s in SCRS for v in VFS for tf in TFS for m in MODES]
    res, sec = run_many(cfgs)
    json.dump(dict(what="closed loop fault sweep", SCR=SCRS, VF=VFS, TF=TFS, modes=MODES, seconds=sec, retries=RETRIES,
                   runs=res),
              open(HERE / "sil_closed.json", "w"), indent=1)
    print(f"closed: {len(res)} runs in {sec} s")


LONG_TFS = (1.0, 2.0, 3.0)


def closed_long():
    """Sags far beyond t_req (0 pu, 1 to 3 s), to find where EMT loses synchronism at all."""
    cfgs = [dict(HARNESS_SCR=s, HARNESS_VF=0.0, HARNESS_TF=tf, SIL_MODE=m, SIL_SEED=1)
            for s in SCRS for tf in LONG_TFS for m in MODES]
    res, sec = run_many(cfgs)
    json.dump(dict(what="closed loop, long 0 pu sags beyond t_req", SCR=SCRS, VF=[0.0], TF=LONG_TFS, modes=MODES,
                   seconds=sec, retries=RETRIES, runs=res), open(HERE / "sil_closed_long.json", "w"), indent=1)
    print(f"closed_long: {len(res)} runs in {sec} s")


def nonideal():
    variants = {
        "all on (default)": {},
        "no transport delay": dict(SIL_DELAY=0),
        "1 sample delay": dict(SIL_DELAY=1),
        "no sensor noise": dict(SIL_NOISE_V=0, SIL_NOISE_I=0),
        "controller sees ideal signals": dict(SIL_CTRL_IDEAL=1),
        "16-bit ADC": dict(SIL_ADC_BITS=16),
    }
    cfgs, keys = [], []
    for name, v in variants.items():
        for s in (1.5, 3.0, 10.0):
            cfgs.append(dict(NO_FAULT, HARNESS_SCR=s, SIL_SEED=1, **v)); keys.append(name)
    res, sec = run_many(cfgs)
    for k, r in zip(keys, res):
        r["variant"] = k
    json.dump(dict(what="estimator with non-idealities switched off one at a time, no fault", seconds=sec, runs=res),
              open(HERE / "sil_nonideal.json", "w"), indent=1)
    print(f"nonideal: {len(res)} runs in {sec} s")


def timing():
    """Serial runs (one process at a time), high priority, pinned to one core. Two kinds per case:
    per-call timers on (QPC and TSC around every hf_guard_admit call) and off (step timing without timers inside)."""
    res = []
    for rep in range(3):
        for scr in (1.5, 3.0, 10.0):
            for timers in (1, 0):
                cfg = dict(HARNESS_SCR=scr, HARNESS_VF=0.0, HARNESS_TF=0.3, SIL_MODE="guarded", SIL_SEED=1, SIL_RT=1,
                           SIL_TIME_CALLS=timers)
                r = run_one(cfg)
                r["rep"] = rep
                res.append(r)
    json.dump(dict(what="timing runs, serial, HIGH_PRIORITY_CLASS + TIME_CRITICAL thread, pinned to core 2; x86 laptop",
                   retries=RETRIES, runs=res), open(HERE / "sil_timing.json", "w"), indent=1)
    print(f"timing: {len(res)} runs")


def spectrum():
    """Spectrum of the estimator's filtered dq current and voltage before the fault, SCR 3, transport delay 0/1/2."""
    import csv
    import numpy as np
    res = []
    for delay in (0, 1, 2):
        tr = HERE / "build" / f"spec_d{delay}.csv"
        r = run_one(dict(NO_FAULT, HARNESS_SCR=3.0, SIL_SEED=1, SIL_DELAY=delay, SIL_TRACE=str(tr)))
        rows = list(csv.DictReader(open(tr)))
        t = np.array([float(x["t"]) for x in rows])
        m = (t > 3.5) & (t < 5.5)
        out = dict(delay_samples=delay, scr_hat=r["est_at_commit"]["scr_hat"], scr_true=r["scr_true_exact"])
        for name, a, b in (("I", "id", "iq"), ("V", "vd", "vq"), ("I_raw", "raw_id", "raw_iq")):
            x = np.array([float(q[a]) + 1j * float(q[b]) for q in rows])[m]
            x = x - x.mean()
            S = np.abs(np.fft.fft(x * np.hanning(len(x)))) / len(x)
            f = np.fft.fftfreq(len(x), 1e-3)
            top = np.argsort(S)[::-1][:6]
            out[name] = dict(std=float(x.std()), top=[dict(f_hz=float(f[i]), amp=float(S[i])) for i in top])
        res.append(out)
    json.dump(dict(what="dq spectrum, filtered (I, V) and unfiltered but sampled every 1 ms (I_raw, so components above 500 Hz alias) (1 kHz trace, 3.5 to 5.5 s, Hann window), SCR 3, no fault; frequencies are "
                        "in the estimator frame, which turns at the grid frequency, so f in dq = f_abc - 60 Hz", runs=res),
              open(HERE / "sil_spectrum.json", "w"), indent=1)
    for o in res:
        print(o["delay_samples"], o["scr_hat"], [(round(q["f_hz"], 1), round(q["amp"], 4)) for q in o["I"]["top"][:4]],
              [(round(q["f_hz"], 1), round(q["amp"], 4)) for q in o["I_raw"]["top"][:4]])


def footprint():
    """Section sizes of the guard objects (objdump -h) and of the estimator, x86-64 gcc, as built by build.sh."""
    objdump = r"C:\msys64\ucrt64\bin\objdump.exe"
    out = {}
    for name in ("holdfast_guard_openibr.o", "holdfast_guard_openibr_Os.o", "holdfast_guard_repo.o",
                 "holdfast_guard_repo_Os.o", "sil_est.o"):
        path = HERE / "build" / name
        txt = subprocess.run([objdump, "-h", str(path)], capture_output=True, text=True, check=True).stdout
        secs = {}
        for line in txt.splitlines():
            parts = line.split()
            if len(parts) >= 3 and parts[0].isdigit():
                secs[parts[1]] = int(parts[2], 16)
        out[name] = dict(sections=secs, file_bytes=path.stat().st_size,
                         code_bytes=secs.get(".text", 0), const_data_bytes=sum(v for k, v in secs.items() if k == ".rdata"),
                         rw_data_bytes=secs.get(".data", 0) + secs.get(".bss", 0))
    gcc = subprocess.run([r"C:\msys64\ucrt64\bin\gcc.exe", "--version"], capture_output=True, text=True).stdout.splitlines()[0]
    tables = json.load(open(HERE / "build" / "tables.json"))
    json.dump(dict(compiler=gcc, target="x86-64 (PE/COFF), not a DSP", flags={"_Os.o": "-std=c99 -Os", "other": "-std=c99 -O2"},
                   note=".rdata$zzz (compiler ident) is excluded from const data; .xdata/.pdata are Windows unwind tables",
                   guard_source_sha256=tables["guard_source_sha256"], objects=out),
              open(HERE / "sil_footprint.json", "w"), indent=1)
    print(json.dumps({k: (v["code_bytes"], v["const_data_bytes"], v["rw_data_bytes"]) for k, v in out.items()}))


if __name__ == "__main__":
    {"design": design, "estimator": estimator, "closed": closed, "closed_long": closed_long, "nonideal": nonideal, "timing": timing,
     "footprint": footprint, "spectrum": spectrum}[sys.argv[1]]()
