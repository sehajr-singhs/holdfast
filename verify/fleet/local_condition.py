"""Step 4: a per-inverter (local) condition that implies a fleet certificate, and how conservative it is.

Local system i: states [d delta_i, d w_i, d vr_i, d vi_i], input u_i = d V_i (the PCC voltage deviation, 2 real),
output y_i = d I_i (2 real). Same interval sectors and box as the fleet certificate (certify_fleet.json, largest proved
box). Local condition (an LMI the inverter's own guard can store per cell): there is S_i = e_i^T P_i e_i with
    dS_i/dt + beta S_i <= s_i = -y_i^T u_i + rho_i |y_i|^2 + sigma |u_i|^2      for every state in the box,
i.e. the inverter is passive at its PCC up to a shortage (rho_i, sigma) that the network must cover.
Network condition (one matrix test, published by the network side): with Zr the real 8x8 form of Z,
    sym(Zr) - diag(rho_i) - sigma Zr^T Zr  is positive definite.
Then sum_i s_i <= 0 because u = Zr y, so V = sum_i S_i is a fleet certificate (block-diagonal P) on {V <= 1}, which
lies inside every local box. Every local LMI and the network test are checked in interval arithmetic.
Compared with the monolithic LMI on a sample of combos from screen.json, and by certified fault-clearing time.
Output: local_condition.json
"""
import json, pathlib, time
import numpy as np, cvxpy as cp
from mpmath import iv
import fleet_model as fm, lure_fleet as lf

HERE = pathlib.Path(__file__).parent
n = fm.N
SIGMAS = [0.01, 0.1, 1.0, 10.0, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8]
TSC = 100.0
SOLVER = "CLARABEL"
DEBUG = False


def local_parts(H, D, sec, dd, dv):
    """Local A (4x4), channel matrices, output map. Local order [delta, w, vr, vi]."""
    lo, hi = sec
    A = np.zeros((4, 4)); A[0, 1] = fm.W0; A[1, 1] = -D / (2 * H); A[2, 2] = A[3, 3] = -1 / fm.TAU
    G = np.zeros((4, 2)); G[2, 0] = G[3, 1] = 1 / fm.TAU
    inrow = [np.eye(4)[0], np.eye(4)[2], np.eye(4)[3]]
    CIlo = np.zeros((2, 4))
    Bs, Cs, kk, Dy = [], [], [], []
    for r in range(3):
        for q in range(3):
            if r == 0:
                A[1] += -lo[0, q] / (2 * H) * inrow[q]
            else:
                CIlo[r - 1] += lo[r, q] * inrow[q]
            w = hi[r, q] - lo[r, q]
            if w > 1e-12:
                b = np.zeros(4); dy = np.zeros(2)
                if r == 0: b[1] = -1 / (2 * H)
                else: dy[r - 1] = 1.0
                Bs.append(b); Cs.append(inrow[q]); kk.append(w); Dy.append(dy)
    B = np.array(Bs).T; C = np.array(Cs); kk = np.array(kk); DI = np.array(Dy).T     # DI: 2 x m
    boxes = [(np.eye(4)[0], dd), (np.eye(4)[2], dv), (np.eye(4)[3], dv)]
    return A, G, B, C, kk, CIlo, DI, boxes


def _local_feas(As, Gs, Bs, Cs, CIs, DI, kk, boxes, Si, rho, sigma, beta, eps=1e-8):
    """Feasibility in scaled coordinates: states by S, the input u by a = dv (u = a u_s). This is the congruence
    diag(S^-1, I, a I) of the original LMI, so negative definiteness is the same; verify_local checks the original."""
    m = Bs.shape[1]; N_ = 4 + m + 2
    a = boxes[1][1]; Gs = Gs * a
    P = cp.Variable((4, 4), symmetric=True); lam = cp.Variable(m)
    Gam = np.hstack([CIs, DI, np.zeros((2, 2))]); Ups = np.hstack([np.zeros((2, 4 + m)), np.eye(2)])
    X = P @ Bs + Cs.T @ cp.diag(cp.multiply(kk, lam))
    Ld = cp.bmat([[As.T @ P + P @ As + beta * P, X, P @ Gs],
                  [X.T, -2 * cp.diag(lam), np.zeros((m, 2))],
                  [Gs.T @ P, np.zeros((2, m)), np.zeros((2, 2))]])
    M = Ld + a * 0.5 * (Gam.T @ Ups + Ups.T @ Gam) - rho * (Gam.T @ Gam) - sigma * a * a * (Ups.T @ Ups)
    cons = [0.5 * (M + M.T) / TSC << -eps * np.eye(N_), lam >= 1e-9]
    for (cv, mm) in boxes:
        c_ = (Si @ cv).reshape(-1, 1)
        cons.append(cp.bmat([[np.array([[mm ** 2 * (1 - 1e-4)]]), c_.T], [c_, P]]) >> 0)
    prob = cp.Problem(cp.Minimize(0), cons)
    try:
        prob.solve(solver="CLARABEL", max_iter=300, verbose=DEBUG)
    except Exception as ex:
        if DEBUG: print("solver exception", str(ex)[:60])
        return None
    if DEBUG: print("status", prob.status, rho, sigma)
    if prob.status not in ("optimal", "optimal_inaccurate") or P.value is None:
        return None
    return P.value, np.asarray(lam.value).reshape(-1)


def solve_local(A, G, B, C, kk, CIlo, DI, boxes, sigma, beta=lf.BETA, rho_hi=1e6, iters=30):
    """Smallest passivity shortage rho for this sigma (the LMI is monotone in rho: a larger rho only adds a negative
    semidefinite term). Feasibility at rho_hi first; then the lower end is found by trying rho = 0, -1, -10, ..., -1e12;
    then bisection. Returns the feasible end of the final bracket (or the floor -1e12 if that is still feasible)."""
    sv = np.array([1 / boxes[0][1], fm.W0 / (10 * boxes[0][1]), 1 / boxes[1][1], 1 / boxes[1][1]])
    S = np.diag(sv); Si = np.diag(1 / sv)
    args = (S @ A @ Si, S @ G, S @ B, C @ Si, CIlo @ Si, DI, kk, boxes, Si)
    sol = _local_feas(*args, rho_hi, sigma, beta)
    if sol is None:
        return None, f"infeasible even at rho = {rho_hi:g}"
    hi = rho_hi; lo = None
    for r in [0.0] + [-10.0 ** k for k in range(13)]:
        if r >= hi: continue
        t = _local_feas(*args, r, sigma, beta)
        if t is None: lo = r; break
        hi, sol = r, t
    floor = lo is None
    if not floor:
        for _ in range(iters):
            mid = 0.5 * (lo + hi)
            t = _local_feas(*args, mid, sigma, beta)
            if t is None: lo = mid
            else: hi, sol = mid, t
            if hi - lo <= 1e-6 * max(1.0, abs(hi)): break
    Po = S @ (0.5 * (sol[0] + sol[0].T)) @ S
    return dict(P=0.5 * (Po + Po.T), lam=sol[1], rho=hi, at_floor=floor), "optimal"


def verify_local(A, G, B, C, kk, CIlo, DI, boxes, P, lam, rho, sigma, beta=lf.BETA):
    m = B.shape[1]; N_ = 4 + m + 2
    Gam = np.hstack([CIlo, DI, np.zeros((2, 2))]); Ups = np.hstack([np.zeros((2, 4 + m)), np.eye(2)])
    Pi = lf.to_iv(P); Ai = lf.to_iv(A); Bi = lf.to_iv(B); Gi = lf.to_iv(G); Ci = lf.to_iv(C)
    Gm = lf.to_iv(Gam); Um = lf.to_iv(Ups)
    AtP = lf.iv_matmul(lf.iv_T(Ai), Pi); PB = lf.iv_matmul(Pi, Bi); PG = lf.iv_matmul(Pi, Gi)
    Z0 = iv.mpf(0)
    M = [[Z0] * N_ for _ in range(N_)]
    for i in range(4):
        for j in range(4):
            M[i][j] = AtP[i][j] + AtP[j][i] + iv.mpf(beta) * Pi[i][j]
        for o in range(m):
            v = PB[i][o] + Ci[o][i] * iv.mpf(float(kk[o])) * iv.mpf(float(lam[o]))
            M[i][4 + o] = v; M[4 + o][i] = v
        for q in range(2):
            M[i][4 + m + q] = PG[i][q]; M[4 + m + q][i] = PG[i][q]
    for o in range(m):
        M[4 + o][4 + o] = -iv.mpf(2.0) * iv.mpf(float(lam[o]))
    GtU = lf.iv_matmul(lf.iv_T(Gm), Um); GtG = lf.iv_matmul(lf.iv_T(Gm), Gm); UtU = lf.iv_matmul(lf.iv_T(Um), Um)
    for i in range(N_):
        for j in range(N_):
            M[i][j] = M[i][j] + (GtU[i][j] + GtU[j][i]) / 2 - iv.mpf(rho) * GtG[i][j] - iv.mpf(sigma) * UtU[i][j]
    neg = [[-M[i][j] for j in range(N_)] for i in range(N_)]
    ok_lmi, _ = lf.iv_chol_pd(neg); ok_P, _ = lf.iv_chol_pd(Pi)
    Pinv = np.linalg.inv(P); ok_box = True
    for (cv, mm) in boxes:
        Mb = [[iv.mpf(mm) ** 2 * Pi[i][j] - iv.mpf(float(cv[i])) * iv.mpf(float(cv[j])) for j in range(4)] for i in range(4)]
        ok_box = ok_box and lf.iv_chol_pd(Mb)[0]
    return bool(ok_lmi and ok_P and ok_box and np.all(np.asarray(lam) > 0))


def zr(Z):
    return np.block([[Z.real, -Z.imag], [Z.imag, Z.real]])


def network_ok(Z, rhos, sigma):
    """Interval check that sym(Zr) - diag(rho) - sigma Zr^T Zr is positive definite (rhos per inverter)."""
    Zm = zr(Z); Zi = lf.to_iv(Zm)
    ZtZ = lf.iv_matmul(lf.iv_T(Zi), Zi)
    rr = np.concatenate([rhos, rhos])
    M = [[(Zi[i][j] + Zi[j][i]) / 2 - iv.mpf(sigma) * ZtZ[i][j] - (iv.mpf(float(rr[i])) if i == j else iv.mpf(0)) for j in range(2 * n)] for i in range(2 * n)]
    return bool(lf.iv_chol_pd(M)[0])


def rho_net(Z, sigma):
    Zm = zr(Z); M = 0.5 * (Zm + Zm.T) - sigma * Zm.T @ Zm
    return float(np.linalg.eigvalsh(M).min())


if __name__ == "__main__":
    t0 = time.time()
    import itertools, screen as scrmod
    cert = json.load(open(HERE / "certify_fleet.json"))
    adm_ = [scrmod.admitted(i) for i in range(n)]
    fleet_ok_map = {}
    if (HERE / "screen.json").exists():
        for c in json.load(open(HERE / "screen.json"))["combos"]:
            fleet_ok_map[(tuple(c["H"]), tuple(c["D"]))] = c["fleet_ok"]
    combos_ = []
    for t in itertools.product(*[range(len(a)) for a in adm_]):
        H_ = [adm_[i][t[i]]["H"] for i in range(n)]; D_ = [adm_[i][t[i]]["D"] for i in range(n)]
        combos_.append(dict(H=H_, D=D_, fleet_ok=fleet_ok_map.get((tuple(H_), tuple(D_)))))
    scr = dict(admitted=adm_, combos=combos_)
    proved = [r for r in cert["box_sweep"] if r["ok"] and r["P0"] == 1.0]
    out = dict(sigmas=SIGMAS)
    if not proved:
        out["note"] = "no proved fleet box at P0 = 1.0; local condition not attempted"
        json.dump(out, open(HERE / "local_condition.json", "w"), indent=1); raise SystemExit
    bb = max(proved, key=lambda r: (r["dv"], r["dd"])); dd, dv = bb["dd"], bb["dv"]
    Z, Vth = fm.reduce(); x, _, _, _ = fm.equilibrium(1.0, Z, Vth)
    secs = [lf.local_sector(x[i], x[2 * n + i], x[3 * n + i], dd, dv)[:2] for i in range(n)]
    out.update(box=dict(dd=dd, dv=dv), rho_net={str(s): rho_net(Z, s) for s in SIGMAS})
    # local LMIs per inverter and admitted setting
    loc = {}
    for i in range(n):
        for a in scr["admitted"][i]:
            key = f"{i}|{a['H']}|{a['D']}"
            parts = local_parts(a["H"], a["D"], secs[i], dd, dv)
            loc[key] = {}
            for s in SIGMAS:
                sol, st = solve_local(*parts, sigma=s)
                rec = dict(status=st)
                if sol is not None:
                    # the LMI is monotone in rho, so the same P, lam prove any larger rho; prove a slightly larger one
                    rp = sol["rho"] + 0.01 * abs(sol["rho"]) + 1e-6
                    rec.update(rho_solver=sol["rho"], rho=rp, at_floor=sol["at_floor"], proved=verify_local(*parts, sol["P"], sol["lam"], rp, s))
                    rec["_P"] = sol["P"].tolist()
                loc[key][str(s)] = rec
            print(key, {s: (round(v.get("rho", np.nan), 5), v.get("proved")) for s, v in loc[key].items()}, flush=True)

    def combo_local(H, D):
        """Best sigma for which every local LMI is proved and the network test passes."""
        for s in SIGMAS:
            recs = [loc[f"{i}|{H[i]}|{D[i]}"][str(s)] for i in range(n)]
            if all(r.get("proved") for r in recs):
                rh = np.array([r["rho"] for r in recs])
                if network_ok(Z, rh, s):
                    return s, rh.tolist()
        return None, None

    # every combo of the screen
    combos = scr["combos"]; ok_local = []
    for c in combos:
        s, rh = combo_local(c["H"], c["D"]); ok_local.append(s is not None)
    out["n_combos"] = len(combos); out["n_local_condition_holds"] = int(sum(ok_local))
    # monolithic LMI on a sample of combos, same box
    rng = np.random.default_rng(2)
    uni = [b for b, c in enumerate(combos) if len({(c["H"][i], c["D"][i]) for i in range(n)}) == 1]
    samp = sorted(set(uni) | set(rng.choice(len(combos), 12, replace=False).tolist()))
    mono = []
    for b in samp:
        c = combos[b]; Hh = np.array(c["H"]); Dd = np.array(c["D"])
        A, B, C, a, kk, boxes = lf.build(x, Hh, Dd, Z, secs, dd, dv)
        sol, st = lf.solve(A, B, C, kk, boxes)
        okm = bool(sol is not None and lf.verify(A, B, C, kk, boxes, sol["P"], sol["lam"])["ok"])
        mono.append(dict(combo=b, H=c["H"], D=c["D"], monolithic_proved=okm, local_condition_holds=ok_local[b],
                         fleet_sim_ok_t_req=c["fleet_ok"]))
        print(mono[-1], flush=True)
    out["monolithic_vs_local_sample"] = mono
    # certified CCT, composed (block-diagonal) vs monolithic, base combo H = 3, D = 15
    base = [b for b, c in enumerate(combos) if all(h == 3.0 for h in c["H"]) and all(d_ == 15.0 for d_ in c["D"])]
    if base:
        c = combos[base[0]]; Hh = np.array(c["H"]); Dd = np.array(c["D"])
        s, rh = combo_local(c["H"], c["D"])
        comp = dict(sigma=s, rho=rh)
        if s is not None:
            Pc = np.zeros((4 * n, 4 * n))
            for i in range(n):
                Pi_ = np.array(loc[f"{i}|{c['H'][i]}|{c['D'][i]}"][str(s)]["_P"]); idx = [i, n + i, 2 * n + i, 3 * n + i]
                Pc[np.ix_(idx, idx)] = Pi_
            A, B, C, a, kk, boxes = lf.build(x, Hh, Dd, Z, secs, dd, dv)
            sol, st = lf.solve(A, B, C, kk, boxes)
            rows = []
            from certify_fleet import FAULTS, faultnet
            for f in FAULTS:
                Zf, Vf = faultnet(f)
                traj, dt = lf.fault_traj(x, 1.0, Hh, Dd, Zf, Vf, tmax=0.01, dt=1e-5)
                cc, _ = lf.cert_cct(Pc, traj, x, dt)
                cm = lf.cert_cct(sol["P"], traj, x, dt)[0] if sol is not None else None
                rows.append(dict(fault=str(f), composed_cct_s=cc, monolithic_cct_s=cm))
            comp["faults"] = rows
            comp["logdet_Pinv_composed"] = float(np.linalg.slogdet(np.linalg.inv(Pc))[1])
            if sol is not None:
                comp["logdet_Pinv_monolithic"] = float(np.linalg.slogdet(np.linalg.inv(sol["P"]))[1])
        out["base_combo"] = comp
    for k in loc:
        for s in loc[k]: loc[k][s].pop("_P", None)
    out["local"] = loc; out["seconds"] = time.time() - t0
    json.dump(out, open(HERE / "local_condition.json", "w"), indent=1)
    print("done", time.time() - t0)
