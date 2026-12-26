"""Step 3: interaction screen. Every inverter picks its own (H_i, D_i) from Holdfast cells that are PROVED locally;
does the fleet still ride through?

Local view (what each inverter's C guard checks): inverter i sees its planning SCR_i = 1 / |Z_ii| (other inverters
off, no shunts, so the Thevenin source is the grid itself). The guard snaps SCR down to the cell grid and admits a
cell if its proved ride-through time (verify/cells.json, min over sags 0.05 / 0.3 / 0.5 pu) is at least t_req.
Settings: the centre of every admitted cell. Combos: every 4-tuple of admitted settings.
Faults (all simulated on the full nonlinear fleet model):
  sag_v   grid voltage sags to v in {0.05, 0.3, 0.5} pu (the disturbance class the local cells are proved for)
  bus_k   shunt reactance 0.05 pu at inverter k's bus (outside the local cells' class; reported separately)
Tests per combo: every fault lasting t_req; and every sag lasting the guards' joint promise t_prom = min_i cell CCT_i.
Control: each setting ALONE on the same network (other inverters disconnected), same faults. An interaction failure
is a fleet failure where every inverter, alone under the same fault and duration, rides through.
Also: fleet small-signal eigenvalues per combo, simulated fleet CCT for a sample of combos.
Output: screen.json
"""
import json, os, pathlib, sys, time, itertools
import numpy as np
import fleet_model as fm
from sim_cct import run_pairs, sim_cct

HERE = pathlib.Path(__file__).parent
T_REQ = 0.02
XF = 0.05
n = fm.N
FAULTS = [("sag", v) for v in (0.05, 0.3, 0.5)] + [("bus", k) for k in range(n)]
FNAME = [f"sag {v}" if t == "sag" else f"bus inv{v + 1}" for t, v in FAULTS]

cells = json.load(open(HERE.parent / "cells.json"))
SCRg, Hg, Dg = cells["SCR"], cells["H"], cells["D"]
env_cell = np.array(cells["env_cell"])
Z, Vth = fm.reduce()
local_scr = [float(1 / abs(Z[i, i])) for i in range(n)]
snap = [max(j for j, s in enumerate(SCRg) if s <= ls) for ls in local_scr]


def admitted(i):
    out = []
    for j in range(len(Hg) - 1):
        for k in range(len(Dg) - 1):
            c = float(env_cell[snap[i], j, k])
            if c >= T_REQ:
                out.append(dict(H=(Hg[j] + Hg[j + 1]) / 2, D=(Dg[k] + Dg[k + 1]) / 2, cell_cct=c, cell=[j, k]))
    return out


def fleet_fault(f):
    if f[0] == "sag":
        return fm.fault_network("grid", Vf=f[1])
    return fm.fault_network("bus", where=fm.INV_BUS[f[1]], xf=XF)


def solo_net(i, f=None):
    """Network seen by inverter i alone (others disconnected; their buses become internal nodes)."""
    if f is None:
        return fm.reduce(inv=[fm.INV_BUS[i]])
    if f[0] == "sag":
        return fm.reduce(inv=[fm.INV_BUS[i]], Vg=f[1])
    return fm.reduce(inv=[fm.INV_BUS[i]], extra_shunt={fm.INV_BUS[f[1]]: 1.0 / complex(0.0, XF)})


def batch_ok(cases, dur, CH=3000):
    out = np.zeros(len(cases), bool)
    for s in range(0, len(cases), CH):
        idx = list(range(s, min(s + CH, len(cases))))
        out[s:s + CH] = run_pairs(cases, [(b, dur[b]) for b in idx])
    return out


if __name__ == "__main__":
    t0 = time.time()
    adm = [admitted(i) for i in range(n)]
    x, r, Im, sat = fm.equilibrium(1.0, Z, Vth)
    print("local SCR", local_scr, "snapped", [SCRg[s] for s in snap], "admitted per inverter", [len(a) for a in adm], flush=True)
    combos = list(itertools.product(*[range(len(a)) for a in adm]))
    if os.environ.get("FLEET_QUICK"): combos = combos[:4] + combos[-4:]
    nc = len(combos)
    Hc = np.array([[adm[i][c[i]]["H"] for i in range(n)] for c in combos])
    Dc = np.array([[adm[i][c[i]]["D"] for i in range(n)] for c in combos])
    cellc = np.array([[adm[i][c[i]]["cell_cct"] for i in range(n)] for c in combos])
    t_prom = cellc.min(1)
    print("combos", nc, flush=True)

    maxre = np.zeros(nc); minzeta = np.zeros(nc)
    for b in range(nc):
        ev = np.linalg.eigvals(fm.jacobian(x, 1.0, Hc[b], Dc[b], Z, Vth))
        maxre[b] = ev.real.max(); osc = ev[np.abs(ev.imag) > 1e-6]
        minzeta[b] = (-osc.real / np.abs(osc)).min() if len(osc) else 1.0
    print("small signal done", time.time() - t0, flush=True)

    ok_req = np.zeros((nc, len(FAULTS)), bool); ok_prom = np.zeros((nc, 3), bool)
    for q, f in enumerate(FAULTS):
        Zf, Vf = fleet_fault(f)
        cases = [dict(P0=np.ones(n), H=Hc[b], D=Dc[b], x0=x, Zf=Zf, Vthf=Vf, Zp=Z, Vthp=Vth) for b in range(nc)]
        ok_req[:, q] = batch_ok(cases, np.full(nc, T_REQ))
        if f[0] == "sag":
            ok_prom[:, q] = batch_ok(cases, t_prom)
        print(FNAME[q], "fails at t_req", int((~ok_req[:, q]).sum()), "fails at promise", int((~ok_prom[:, q]).sum()) if q < 3 else "-", time.time() - t0, flush=True)

    # solo control: every admitted setting alone, every fault, at t_req; plus its simulated CCT
    solo = {}; solo_ok = {}
    for i in range(n):
        Zs, Vs = solo_net(i); xs, _, _, _ = fm.equilibrium(1.0, Zs, Vs)
        cases = []
        for a in adm[i]:
            for f in FAULTS:
                Zf, Vf = solo_net(i, f)
                cases.append(dict(P0=np.ones(1), H=np.array([a["H"]]), D=np.array([a["D"]]), x0=xs, Zf=Zf, Vthf=Vf, Zp=Zs, Vthp=Vs))
        lo, hi = sim_cct(cases, tmax=0.4, coarse=0.02, res=0.001)
        for q_, a in enumerate(adm[i]):
            cc = lo[q_ * len(FAULTS):(q_ + 1) * len(FAULTS)]
            solo[(i, q_)] = dict(inverter=i + 1, H=a["H"], D=a["D"], cell_cct=a["cell_cct"],
                                 solo_sim_cct=dict(zip(FNAME, cc.tolist())))
            solo_ok[(i, q_)] = cc >= T_REQ          # rides t_req (sim CCT resolution 1 ms, lo is a tested ride-through)
    print("solo done", time.time() - t0, flush=True)
    solo_all_ok = np.array([[all(solo_ok[(i, combos[b][i])][q] for i in range(n)) for q in range(len(FAULTS))] for b in range(nc)])
    interaction = (~ok_req) & solo_all_ok

    rng = np.random.default_rng(1)
    uni = [b for b in range(nc) if len({(Hc[b, i], Dc[b, i]) for i in range(n)}) == 1]
    fail_idx = np.where(~ok_req.all(1))[0]; pass_idx = np.where(ok_req.all(1))[0]
    pick = lambda idx, k: set(rng.choice(idx, min(k, len(idx)), replace=False).tolist()) if len(idx) else set()
    samp = sorted(set(uni) | pick(fail_idx, 40) | pick(pass_idx, 40))
    cases = []
    for b in samp:
        for f in FAULTS:
            Zf, Vf = fleet_fault(f)
            cases.append(dict(P0=np.ones(n), H=Hc[b], D=Dc[b], x0=x, Zf=Zf, Vthf=Vf, Zp=Z, Vthp=Vth))
    lo, hi = sim_cct(cases, tmax=0.4, coarse=0.02, res=0.001)
    fleet_cct = {int(b): dict(zip(FNAME, lo[q * len(FAULTS):(q + 1) * len(FAULTS)].tolist())) for q, b in enumerate(samp)}
    print("fleet cct sample done", time.time() - t0, flush=True)

    rows = []
    for b, c in enumerate(combos):
        rows.append(dict(H=Hc[b].tolist(), D=Dc[b].tolist(), cell_cct=cellc[b].tolist(), t_promise=float(t_prom[b]),
                         fleet_ok_t_req=dict(zip(FNAME, ok_req[b].tolist())), fleet_ok_promise=dict(zip(FNAME[:3], ok_prom[b].tolist())),
                         solo_all_ok_t_req=dict(zip(FNAME, solo_all_ok[b].tolist())), interaction_fail=dict(zip(FNAME, interaction[b].tolist())),
                         fleet_ok=bool(ok_req[b].all()), max_real_eig=float(maxre[b]), min_damping_ratio=float(minzeta[b]),
                         fleet_sim_cct=fleet_cct.get(b)))
    summ = dict(n_combos=nc,
                fleet_fail_t_req={FNAME[q]: int((~ok_req[:, q]).sum()) for q in range(len(FAULTS))},
                fleet_fail_promise={FNAME[q]: int((~ok_prom[:, q]).sum()) for q in range(3)},
                solo_fail_t_req_any_inverter={FNAME[q]: int((~solo_all_ok[:, q]).sum()) for q in range(len(FAULTS))},
                interaction_fail={FNAME[q]: int(interaction[:, q].sum()) for q in range(len(FAULTS))},
                combos_fleet_fail_any_sag=int((~ok_req[:, :3]).any(1).sum()),
                combos_fleet_fail_any_fault=int((~ok_req).any(1).sum()),
                combos_interaction_any=int(interaction.any(1).sum()),
                small_signal_unstable=int((maxre >= 0).sum()), min_damping_ratio=float(minzeta.min()),
                max_real_eig=float(maxre.max()))
    print(json.dumps(summ), flush=True)
    json.dump(dict(network=fm.NET, grid_tie_X=fm.XG, t_req=T_REQ, xf=XF, faults=FNAME, local_SCR=local_scr, snapped_SCR=[SCRg[s] for s in snap], admitted=adm,
                   summary=summ, solo=list(solo.values()), combos=rows, sim_T=float(os.environ.get("FLEET_T", "8.0")),
                   seconds=time.time() - t0), open(HERE / ("screen.json" if fm.NET == "base" else f"screen_{fm.NET}.json"), "w"), indent=0)
    print("done", time.time() - t0)
