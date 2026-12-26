"""Sanity check: one inverter of the fleet model (voltage filter tau, power from filtered voltage) against
verify/model.py on the same Thevenin grid (R = 0.02, X = 1/SCR). Simulated critical clearing times for grid sags,
1 ms resolution for the fleet model; repo model by the 10 ms scan of envelope.py. Output: single_check.json."""
import json, pathlib, sys
import numpy as np
HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE.parent))
import model as smib
import fleet_model as fm
from sim_cct import sim_cct

SCR_ = [2.0, 3.0, 5.0]; H_ = [1.0, 4.0]; D_ = [10.0, 40.0]; VF_ = [0.05, 0.5]
cases = [(s, h, d, v) for s in SCR_ for h in H_ for d in D_ for v in VF_]
S, Hh, Dd, V = (np.array(c, float) for c in zip(*cases))
durs = np.arange(0.01, 0.61, 0.01)
G = np.meshgrid(np.arange(len(cases)), durs, indexing="ij")
ok, _ = smib.simulate(1.0, Hh[G[0]], Dd[G[0]], S[G[0]], V[G[0]], G[1], T=4.0)
alive = np.cumprod(ok, axis=1).astype(bool)
cct_smib = np.where(alive.any(1), durs[np.maximum(alive.sum(1) - 1, 0)], 0.0) * (alive[:, 0])
fc = []
for (s, h, d, v) in cases:
    Zp = np.array([[complex(smib.R, 1.0 / s)]]); Vp = np.array([1.0 + 0j])
    x0, r, Im, sat = fm.equilibrium(1.0, Zp, Vp)
    fc.append(dict(P0=np.ones(1), H=np.array([h]), D=np.array([d]), x0=x0, Zf=Zp, Vthf=np.array([v + 0j]), Zp=Zp, Vthp=Vp,
                   eq_residual=r, eq_current=float(Im[0]), eq_sat=bool(sat[0])))
lo, hi = sim_cct(fc, tmax=0.6, coarse=0.02, res=0.001, T=4.0)
ratio = lo / np.maximum(cct_smib, 1e-9)
out = dict(cases=[dict(SCR=c[0], H=c[1], D=c[2], Vf=c[3], cct_repo_model=round(float(a), 3), cct_fleet_model=round(float(b), 4),
                       eq_current=f["eq_current"], eq_saturated=f["eq_sat"])
                  for c, a, b, f in zip(cases, cct_smib, lo, fc)],
           fleet_over_repo_median=float(np.median(ratio)), fleet_over_repo_min=float(ratio.min()), fleet_over_repo_max=float(ratio.max()),
           max_abs_diff_s=float(np.abs(lo - cct_smib).max()), repo_scan_step_s=0.01, fleet_resolution_s=0.001)
json.dump(out, open(HERE / "single_check.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "cases"}))
for c in out["cases"]: print(c)
