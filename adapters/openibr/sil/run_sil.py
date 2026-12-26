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
BASE = dict(HARNESS_SWEEP="1", HARNESS_P_KW="1000", HARNESS_T0="6.0", SIL_TCOMMIT="5.5", SIL_TEST0="2.6")


def run_one(cfg):
    env = dict(os.environ)
    env["PATH"] = r"C:\msys64\ucrt64\bin;" + env["PATH"]
    env.update(BASE)
    env.update({k: str(v) for k, v in cfg.items()})
    if "HARNESS_T" not in cfg:
        env["HARNESS_T"] = str(float(env["HARNESS_T0"]) + float(env.get("HARNESS_TF", "0.1")) + 4.0)
    out = subprocess.run([str(EXE)], env=env, capture_output=True, text=True, timeout=600)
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
    json.dump(dict(what="estimator design grid, no fault, seed 1, value at commit time (5.5 s)", seconds=sec,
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
MODES = ("fixed", "tuner", "guarded")


def closed():
    cfgs = [dict(HARNESS_SCR=s, HARNESS_VF=v, HARNESS_TF=tf, SIL_MODE=m, SIL_SEED=1)
            for s in SCRS for v in VFS for tf in TFS for m in MODES]
    res, sec = run_many(cfgs)
    json.dump(dict(what="closed loop fault sweep", SCR=SCRS, VF=VFS, TF=TFS, modes=MODES, seconds=sec, runs=res),
              open(HERE / "sil_closed.json", "w"), indent=1)
    print(f"closed: {len(res)} runs in {sec} s")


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


if __name__ == "__main__":
    {"design": design, "estimator": estimator, "closed": closed, "nonideal": nonideal}[sys.argv[1]]()
