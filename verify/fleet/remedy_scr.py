"""Would a fleet-aware SCR fix the local guard? Each inverter uses SCR_eff_i = 1 / |sum_j Z_ij| (the impedance it sees
when every inverter injects the same current) instead of the planning SCR 1 / |Z_ii|, snaps down to the cell grid,
and admits cells with proved CCT >= t_req. Reported against the screen results (no new simulation).
Output: remedy_scr.json"""
import json, os, pathlib, itertools
import numpy as np

HERE = pathlib.Path(__file__).parent
cells = json.load(open(HERE.parent / "cells.json"))
SCRg, Hg, Dg = cells["SCR"], cells["H"], cells["D"]; env = np.array(cells["env_cell"])
out = {}
for net, fn in (("base", "screen.json"), ("weak", "screen_weak.json")):
    if not (HERE / fn).exists():
        continue
    os.environ["FLEET_NET"] = net
    import importlib, fleet_model as fm
    importlib.reload(fm)
    Z, Vth = fm.reduce(); n = fm.N
    S = json.load(open(HERE / fn))
    scr_eff = [float(1 / abs(Z[i].sum())) for i in range(n)]
    snap = [max([j for j, s in enumerate(SCRg) if s <= x], default=None) for x in scr_eff]
    adm = []
    for i in range(n):
        a = []
        if snap[i] is not None:
            for j in range(len(Hg) - 1):
                for k in range(len(Dg) - 1):
                    if env[snap[i], j, k] >= S["t_req"]:
                        a.append(((Hg[j] + Hg[j + 1]) / 2, (Dg[k] + Dg[k + 1]) / 2))
        adm.append(a)
    combos = {(tuple(c["H"]), tuple(c["D"])): c["fleet_ok"] for c in S["combos"]}
    adm_combos = [tuple(zip(*t)) for t in itertools.product(*adm)] if all(adm) else []
    kept = [combos.get((tuple(h), tuple(d))) for (h, d) in adm_combos]
    out[net] = dict(scr_planning=S["local_SCR"], scr_eff=scr_eff, scr_eff_snapped=[SCRg[s] if s is not None else None for s in snap],
                    admitted_per_inverter=[len(a) for a in adm], admitted_combos=len(adm_combos),
                    admitted_combos_in_screen=sum(k is not None for k in kept),
                    admitted_combos_fleet_fail=sum(k is False for k in kept),
                    screen_combos=len(S["combos"]), screen_combos_fleet_ok=sum(c["fleet_ok"] for c in S["combos"]))
    print(net, out[net])
json.dump(out, open(HERE / "remedy_scr.json", "w"), indent=1)
