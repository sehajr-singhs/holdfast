"""Step 2: monolithic Lur'e certificate for the 4-inverter fleet, certified fault-clearing times, and simulated CCTs.

Base setting: every inverter at H = 3 s, D = 15 (centre of the Holdfast cell H in [2, 4], D in [10, 20], which is
locally proved at both local SCRs for t_req = 20 ms, see screen.py). P0 = 1.0 pu each (the Holdfast cell table's power).
1. Box sweep: for each box (|d delta_i| <= dd, |d v_i| <= dv) compute interval sectors, the vertex test (necessary
   condition), solve the LMI, and prove it in interval arithmetic.
2. Faults: shunt reactance xf = 0.05 pu at each inverter bus, and grid sags to Vf in {0.05, 0.3, 0.5, 0.9}.
   Certified CCT = first exit of the float RK4 fault-on trajectory (dt 1e-5 s) from {e^T P e < 1}, max over the proved
   certificates. Box exit time = first exit from the largest box with a proved certificate: no certificate built on
   these boxes can certify longer. Simulated CCT: sim_cct (1 ms resolution, full nonlinear model).
3. Headroom: the box sweep repeated at P0 = 0.5 and 0.8 to show how the certifiable box depends on current headroom.
Output: certify_fleet.json
"""
import json, os, pathlib, sys, time
import numpy as np
import fleet_model as fm, lure_fleet as lf
from sim_cct import sim_cct

HERE = pathlib.Path(__file__).parent
n = fm.N
H = np.full(n, 3.0); D = np.full(n, 15.0)
DDS = [0.005, 0.01, 0.02, 0.04]; DVS = [0.002, 0.004, 0.008, 0.016]
QUICK = bool(os.environ.get("FLEET_QUICK"))
if QUICK: DDS, DVS = [0.005], [0.002]
FAULTS = [("bus", k, 0.05) for k in range(n)] + [("grid", None, v) for v in (0.05, 0.3, 0.5, 0.9)]


def faultnet(f):
    if f[0] == "bus":
        return fm.fault_network("bus", where=fm.INV_BUS[f[1]], xf=f[2])
    return fm.fault_network("grid", Vf=f[2])


def sweep(P0, dds, dvs, H, D, log):
    Z, Vth = fm.reduce()
    x, r, Im, sat = fm.equilibrium(P0, Z, Vth)
    out = []
    for dd in dds:
        for dv in dvs:
            t0 = time.time()
            sec = [lf.local_sector(x[i], x[2 * n + i], x[3 * n + i], dd, dv) for i in range(n)]
            nsat = [s[2] for s in sec]; sec = [s[:2] for s in sec]
            A, B, C, a, kk, boxes = lf.build(x, H, D, Z, sec, dd, dv)
            vt = lf.vertex_test(A, B, C, kk)
            rec = dict(P0=P0, dd=dd, dv=dv, saturated_subboxes=nsat, channels=int(len(kk)), vertex_max_real=vt)
            sol = None
            if vt < 0:
                sol, st = lf.solve(A, B, C, kk, boxes)
                rec["solver"] = st
                if sol is not None:
                    ver = lf.verify(A, B, C, kk, boxes, sol["P"], sol["lam"]); rec.update(ver)
            else:
                rec["solver"] = "skipped (vertex test failed: no certificate can exist with these sectors)"
            rec["ok"] = bool(rec.get("ok", False))
            rec["seconds"] = round(time.time() - t0, 1)
            print(json.dumps(rec), flush=True); log.append(rec)
            out.append((rec, sol))
    return x, out


if __name__ == "__main__":
    t_start = time.time(); log = []
    Z, Vth = fm.reduce()
    x, r, Im, sat = fm.equilibrium(1.0, Z, Vth)
    J = fm.jacobian(x, 1.0, H, D, Z, Vth); ev = np.linalg.eigvals(J)
    eq = dict(residual=r, delta=x[:n].tolist(), v_mag=np.hypot(x[2 * n:3 * n], x[3 * n:]).tolist(), current=Im.tolist(),
              saturated=sat.tolist(), max_real_eig=float(ev.real.max()),
              local_SCR=[float(1 / abs(Z[i, i])) for i in range(n)])
    print(json.dumps(eq), flush=True)
    _, res = sweep(1.0, DDS, DVS, H, D, log)
    proved = [(rec, sol) for rec, sol in res if rec["ok"]]
    # faults
    frec = []
    cases = []
    for f in FAULTS:
        Zf, Vf = faultnet(f)
        traj, dt = lf.fault_traj(x, 1.0, H, D, Zf, Vf, tmax=0.01, dt=1e-5)
        best = 0.0; best_box = None
        for rec, sol in proved:
            c, _ = lf.cert_cct(sol["P"], traj, x, dt)
            if c > best: best, best_box = c, (rec["dd"], rec["dv"])
        # box exit time of the largest proved box (largest dv, then dd)
        exit_t = None
        if proved:
            rb = max(proved, key=lambda p: (p[0]["dv"], p[0]["dd"]))[0]
            e = traj - x
            inside = (np.abs(e[:, :n]) <= rb["dd"]).all(1) & (np.abs(e[:, 2 * n:]) <= rb["dv"]).all(1)
            k_out = np.where(~inside)[0]
            exit_t = float((k_out[0] - 1) * dt) if len(k_out) else float((len(traj) - 1) * dt)
        frec.append(dict(fault=f"{f[0]} {'inv%d' % (f[1] + 1) if f[0] == 'bus' else ''} {'xf' if f[0] == 'bus' else 'Vf'}={f[2]}".replace("  ", " "),
                         certified_cct_s=best, certified_with_box=best_box, largest_box_exit_s=exit_t))
        cases.append(dict(P0=np.ones(n), H=H, D=D, x0=x, Zf=Zf, Vthf=Vf, Zp=Z, Vthp=Vth))
    lo, hi = sim_cct(cases, tmax=0.4, coarse=0.02, res=0.001)
    for fr, l, h in zip(frec, lo, hi):
        fr["simulated_cct_s"] = float(l); fr["simulated_first_fail_s"] = (float(h) if np.isfinite(h) else None)
        print(json.dumps(fr), flush=True)
    # headroom sweep
    head = []
    for P0 in (() if QUICK else (0.5, 0.8)):
        _, res2 = sweep(P0, [0.01, 0.02, 0.04, 0.08], [0.004, 0.008, 0.016, 0.032], H, D, head)
    json.dump(dict(base=dict(H=H.tolist(), D=D.tolist(), P0=1.0, beta=lf.BETA, tau=fm.TAU), equilibrium=eq, box_sweep=log,
                   faults=frec, headroom_sweep=head, seconds=time.time() - t_start),
              open(HERE / "certify_fleet.json", "w"), indent=1)
    print("done", time.time() - t_start)
