"""EMT replay of the certified OpenIBR boundary in OpenIBR's own test harness.

For each envelope point with certified CCT > 0, run the real OpenIBR controller DLL in its C test harness (via
holdfast-gfm/emt/run_emt.py, 80 kHz converter + network) at:
  - Tf = certified CCT        (soundness: must ride through)
  - Tf = certified CCT + 0.1  (remaining margin)
The harness uses the point's H, D, kDroop = 1, Xs = 0.3, Ilim = 1.6 through the env overrides HF_H, HF_D,
HF_KDROOP, HF_XS, HF_ILIM.
At most 150 EMT runs: if there are more points than fit (75 points x 2 runs), take an even subsample over the
point list and record which points were used. 4 worker processes.
Writes replay.json next to this file.
"""
import json
import os
import pathlib
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
GFM = pathlib.Path.home() / "holdfast-gfm"
MAX_RUNS = 100  # 50 points x 2; with the 48 pilot runs and 2 timing probes this keeps the session at 150 EMT runs
WORKERS = 4
RUNS_DIR = HERE / "_emt_runs"

KDROOP = 1.0
XS = 0.3
ILIM = 1.6


def _worker(job):
    """Run one EMT case in this worker process."""
    os.environ["HF_OUT"] = str(RUNS_DIR)
    os.environ["HF_H"] = str(job["H"])
    os.environ["HF_D"] = str(job["D"])
    os.environ["HF_KDROOP"] = str(KDROOP)
    os.environ["HF_XS"] = str(XS)
    os.environ["HF_ILIM"] = str(ILIM)
    if str(GFM) not in sys.path:
        sys.path.insert(0, str(GFM))
    from emt.run_emt import run  # noqa: E402
    res = run(job["P"], job["SCR"], job["VF"], job["TF"], tag=job["tag"])
    return res


def main():
    t0 = time.time()
    env = json.load(open(HERE / "envelope_openibr.json"))
    P_, SCR_, H_, D_, VF_ = env["P"], env["SCR"], env["H"], env["D"], env["VF"]
    cct = np.array(env["cct"])

    points = []
    for ip, p in enumerate(P_):
        for is_, s in enumerate(SCR_):
            for ih, h in enumerate(H_):
                for id_, d in enumerate(D_):
                    for iv, vf in enumerate(VF_):
                        c = float(cct[ip, is_, ih, id_, iv])
                        idx = [ip, is_, ih, id_, iv]
                        if c > 0:
                            points.append(dict(idx=idx, P=p, SCR=s, H=h, D=d, VF=vf, cct=c))

    n_pos = len(points)
    max_points = MAX_RUNS // 2
    if n_pos > max_points:
        sel = np.unique(np.round(np.linspace(0, n_pos - 1, max_points)).astype(int))
        subsampled = True
    else:
        sel = np.arange(n_pos)
        subsampled = False
    chosen = [points[i] for i in sel]

    jobs = []
    for j, pt in enumerate(chosen):
        for kind, tf in (("certified", pt["cct"]), ("plus_0.1", pt["cct"] + 0.1)):
            tag = f"rep_{j}_{kind}"
            job = dict(pt, kind=kind, TF=float(tf), j=j, tag=tag)
            jobs.append(job)

    RUNS_DIR.mkdir(exist_ok=True)
    with Pool(WORKERS) as pool:
        results = pool.map(_worker, jobs)

    rows = []
    for job, res in zip(jobs, results):
        ride = bool((not res["slipped"]) and res["settled"])
        rows.append(dict(
            index=job["idx"], P=job["P"], SCR=job["SCR"], H=job["H"], D=job["D"], VF=job["VF"],
            certified_cct=job["cct"], kind=job["kind"], TF=job["TF"],
            slipped=bool(res["slipped"]), settled=bool(res["settled"]),
            ride_through=ride,
            max_swing_deg=res["max_swing_deg"], final_shift_deg=res["final_shift_deg"],
            f_min=res["f_min"], f_max=res["f_max"], acOk_min=res["acOk_min"],
        ))

    cert = [r for r in rows if r["kind"] == "certified"]
    marg = [r for r in rows if r["kind"] == "plus_0.1"]
    failures = [r for r in cert if not r["ride_through"]]

    out = dict(
        source="OpenIBR controller DLL in its own ieee_cigre_dll C test harness (holdfast-gfm/emt/run_emt.py)",
        settings=dict(kDroop=KDROOP, Xs=XS, Ilim=ILIM),
        max_runs=MAX_RUNS, runs=int(len(jobs)), workers=WORKERS,
        n_points_with_cct_gt_0=n_pos,
        n_points_replayed=len(chosen),
        subsampled=subsampled,
        subsample_note=("even subsample over the ordered list of positive-CCT points (stride over the list); "
                        f"{len(chosen)} of {n_pos} points, {len(jobs)} of the allowed {150} EMT runs, "
                        f"cap set to {MAX_RUNS} runs because each run took about 26 to 30 s on this machine"
                        if subsampled else "all positive-CCT points replayed"),
        replayed_indices=[pt["idx"] for pt in chosen],
        soundness=dict(n=len(cert), riding_through=int(sum(r["ride_through"] for r in cert)),
                       failed=int(len(failures)),
                       failures=[{k: r[k] for k in ("index", "P", "SCR", "H", "D", "VF", "certified_cct",
                                                    "slipped", "settled", "max_swing_deg", "f_min", "f_max")}
                                 for r in failures]),
        margin=dict(n=len(marg), riding_through=int(sum(r["ride_through"] for r in marg)),
                    slipped_or_unsettled=int(sum(not r["ride_through"] for r in marg)),
                    max_swing_deg_max=float(max(r["max_swing_deg"] for r in marg)),
                    max_swing_deg_median=float(np.median([r["max_swing_deg"] for r in marg]))),
        soundness_max_swing_deg_max=float(max(r["max_swing_deg"] for r in cert)),
        soundness_max_swing_deg_median=float(np.median([r["max_swing_deg"] for r in cert])),
        seconds=round(time.time() - t0, 1),
        rows=rows,
    )
    json.dump(out, open(HERE / "replay.json", "w"), indent=1)
    print(f"points with cct>0: {n_pos}; replayed {len(chosen)} points ({len(jobs)} runs, subsampled={subsampled})")
    print(f"soundness at certified CCT: {out['soundness']['riding_through']}/{out['soundness']['n']} ride through, "
          f"{out['soundness']['failed']} failed")
    print(f"margin at CCT+0.1 s: {out['margin']['riding_through']}/{out['margin']['n']} ride through")
    print(f"elapsed {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
