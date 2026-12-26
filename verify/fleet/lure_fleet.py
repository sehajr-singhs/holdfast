"""Monolithic sector (Lur'e) certificate for the whole fleet, current limiter inside, proved in interval arithmetic.

State e = x - x* (16 numbers for 4 inverters): [delta_i, w_i, vr_i, vi_i] deviations from the post-fault equilibrium.
The only nonlinearities are the local maps phi_i(delta_i, vr_i, vi_i) = (P_i, Ir_i, Ii_i) (limiter included); the network
is linear (V = Vth + Z I). By the mean value theorem (phi_i is Lipschitz and piecewise smooth, so the generalized
Jacobian on the segment lies in the hull of both pieces), every output component satisfies
    d phi_i,k = sum_b g_kb y_b,   g_kb in [lo_kb, hi_kb]   for every state in the box |d delta_i| <= dd, |d v_i| <= dv,
where [lo, hi] are interval-arithmetic enclosures (mpmath.iv, branch over sub-boxes) of the Jacobian entries over the
box, with the saturated and unsaturated formulas both enclosed where a sub-box straddles |z| = IMAX.
Loop transformation as in cnl-work e16/lure_q.py: each entry is a channel psi = (g - lo) y_b in sector [0, hi - lo],
A = A0 + B diag(lo) C. The S-procedure condition for V = e^T P e, dV/dt <= -beta V, is solved in P-form (linear in P
and the multipliers Lam; the Q-form of lure_q.py did not converge here because of the 5 ms filter's stiffness):
    [[A^T P + P A + beta P, P B + C^T K Lam], [., -2 Lam]] < 0,
containment of {e^T P e <= 1} in the box as [[m^2, c^T], [c, P]] >= 0.
Necessary condition used as a pre-check: a feasible LMI implies A + B diag(theta) C is Hurwitz for every constant
theta in the sectors (vertex_test); if a sampled vertex is unstable no certificate exists for that box.
Proof check after the solve (independent of the solver): with the stored float64 P and multipliers, every condition is
checked in interval arithmetic: the P-form LMI is negative definite (interval Cholesky), P is positive definite, every
m^2 P - c c^T is positive definite.
"""
import json, os, time
import numpy as np, cvxpy as cp
from mpmath import iv
import fleet_model as fm

iv.dps = 30
BETA = 0.05


# ---------------------------------------------------------------- interval Jacobian of the local map
def _jac_iv(d, vr, vi, mode):
    """Interval Jacobian rows (P, Ir, Ii) x cols (delta, vr, vi) on a box; mode 'u' unsaturated or 's' saturated."""
    E, XV, IM = iv.mpf(fm.E), iv.mpf(fm.XV), iv.mpf(fm.IMAX)
    c, s = iv.cos(d), iv.sin(d)
    wr = E * c - vr; wi = E * s - vi
    zr, zi = wi / XV, -wr / XV
    dz = [(E * c / XV, E * s / XV), (iv.mpf(0), 1 / XV), (-1 / XV, iv.mpf(0))]   # (dzr, dzi) per column
    if mode == "u":
        Ir, Ii = zr, zi
        dI = dz
    else:
        m2 = zr ** 2 + zi ** 2
        m = iv.sqrt(m2)
        lo = max(float(m.a), fm.IMAX)
        m = iv.mpf([lo, max(lo, float(m.b))]) if float(m.b) >= fm.IMAX else None
        if m is None:
            return None
        k = IM / m
        Ir, Ii = zr * k, zi * k
        # dIr = IM/m^3 (zi^2 dzr - zr zi dzi), dIi = IM/m^3 (zr^2 dzi - zr zi dzr)
        f = IM / (m * m * m)
        dI = [(f * (zi * zi * a - zr * zi * b), f * (zr * zr * b - zr * zi * a)) for (a, b) in dz]
    dvr = [iv.mpf(0), iv.mpf(1), iv.mpf(0)]; dvi = [iv.mpf(0), iv.mpf(0), iv.mpf(1)]
    rows = [[dvr[j] * Ir + vr * dI[j][0] + dvi[j] * Ii + vi * dI[j][1] for j in range(3)],
            [dI[j][0] for j in range(3)], [dI[j][1] for j in range(3)]]
    return rows


def _mag_iv(d, vr, vi):
    wr = fm.E * iv.cos(d) - vr; wi = fm.E * iv.sin(d) - vi
    return iv.sqrt((wi / fm.XV) ** 2 + (wr / fm.XV) ** 2)


def local_sector(d0, vr0, vi0, dd, dv, nd=24, nv=10):
    """Enclosure [lo, hi] (3x3) of the local-map Jacobian over the box, by splitting it into nd x nv x nv sub-boxes."""
    lo = np.full((3, 3), np.inf); hi = np.full((3, 3), -np.inf)
    eD = np.linspace(d0 - dd, d0 + dd, nd + 1); eR = np.linspace(vr0 - dv, vr0 + dv, nv + 1); eI = np.linspace(vi0 - dv, vi0 + dv, nv + 1)
    nsat = 0
    for a in range(nd):
        D = iv.mpf([eD[a], eD[a + 1]])
        for b in range(nv):
            R = iv.mpf([eR[b], eR[b + 1]])
            for c in range(nv):
                I_ = iv.mpf([eI[c], eI[c + 1]])
                m = _mag_iv(D, R, I_)
                modes = []
                if float(m.a) <= fm.IMAX: modes.append("u")
                if float(m.b) >= fm.IMAX: modes.append("s")
                for md in modes:
                    J = _jac_iv(D, R, I_, md)
                    if J is None: continue
                    if md == "s": nsat += 1
                    for r in range(3):
                        for q in range(3):
                            lo[r, q] = min(lo[r, q], float(J[r][q].a)); hi[r, q] = max(hi[r, q], float(J[r][q].b))
    return lo, hi, nsat


# ---------------------------------------------------------------- system assembly
def build(xstar, H, D, Z, sectors, dd, dv):
    """A, B, C, a(lower slopes), kk(widths), boxes. sectors[i] = (lo, hi) 3x3 for inverter i."""
    n = len(H); k = 4 * n
    iD, iW, iR, iI = (lambda i: i), (lambda i: n + i), (lambda i: 2 * n + i), (lambda i: 3 * n + i)
    A0 = np.zeros((k, k))
    for i in range(n):
        A0[iD(i), iW(i)] = fm.W0
        A0[iW(i), iW(i)] = -D[i] / (2 * H[i])
        A0[iR(i), iR(i)] = -1 / fm.TAU; A0[iI(i), iI(i)] = -1 / fm.TAU
    # output columns: dP_i -> w_i ; dIr_j, dIi_j -> v through Z / tau
    def outcol(i, kind):
        b = np.zeros(k)
        if kind == 0:
            b[iW(i)] = -1 / (2 * H[i])
        elif kind == 1:   # dIr_i
            b[2 * n:3 * n] = Z[:, i].real / fm.TAU; b[3 * n:] = Z[:, i].imag / fm.TAU
        else:             # dIi_i: Z * j
            b[2 * n:3 * n] = -Z[:, i].imag / fm.TAU; b[3 * n:] = Z[:, i].real / fm.TAU
        return b
    def inrow(i, q):
        c = np.zeros(k); c[[iD(i), iR(i), iI(i)][q]] = 1.0; return c
    Bs, Cs, a, kk = [], [], [], []
    A = A0.copy()
    for i in range(n):
        lo, hi = sectors[i]
        for r in range(3):
            for q in range(3):
                b, c = outcol(i, r), inrow(i, q)
                A += lo[r, q] * np.outer(b, c)
                w = hi[r, q] - lo[r, q]
                if w > 1e-12:
                    Bs.append(b); Cs.append(c); a.append(lo[r, q]); kk.append(w)
    boxes = [(inrow(i, 0), dd) for i in range(n)] + [(inrow(i, 1), dv) for i in range(n)] + [(inrow(i, 2), dv) for i in range(n)]
    return A, np.array(Bs).T, np.array(Cs), np.array(a), np.array(kk), boxes


def scaling(n, dd=1.0, dv=1.0):
    # solve in box-normalized coordinates (angles / dd, voltages / dv, w * W0 / (10 dd)); needed for Clarabel to converge
    return np.concatenate([np.full(n, 1 / dd), np.full(n, fm.W0 / (10 * dd)), np.full(2 * n, 1 / dv)])


def solve(A, B, C, kk, boxes, beta=BETA, points=(), eps=1e-6, Pblock=None, tsc=100.0, weight=None):
    """P-form LMI (linear in P and the multipliers lam):
        [[A^T P + P A + beta P, P B + C^T K Lam], [., -2 Lam]] <= -eps I,   [[m^2, c^T], [c, P]] >= 0 (box containment),
        e^T P e <= 1 - 1e-3 for every e in points.
    Objective: minimize trace(W P) in box-normalized coordinates (a large set inside the box).
    Solved in box-normalized coordinates with time scaled by tsc for conditioning; P and lam are mapped back exactly
    (congruence), and the proof check is done afterwards on the mapped-back values.
    Pblock: list of index groups (original state order); P is then block diagonal over them."""
    k = A.shape[0]; m = B.shape[1]; n = k // 4
    sv = scaling(n, boxes[0][1], boxes[-1][1]); S = np.diag(sv); Si = np.diag(1 / sv)
    As, Bs, Cs = S @ A @ Si / tsc, S @ B / tsc, C @ Si
    if Pblock is None:
        P = cp.Variable((k, k), symmetric=True)
    else:
        blocks = [cp.Variable((len(g), len(g)), symmetric=True) for g in Pblock]
        P = 0
        for g, Bv in zip(Pblock, blocks):
            E_ = np.zeros((k, len(g))); E_[g, np.arange(len(g))] = 1.0
            P = P + E_ @ Bv @ E_.T
    lam = cp.Variable(m)
    X = P @ Bs + Cs.T @ cp.diag(cp.multiply(kk, lam))
    L = cp.bmat([[As.T @ P + P @ As + (beta / tsc) * P, X], [X.T, -2 * cp.diag(lam)]])
    cons = [0.5 * (L + L.T) << -eps * np.eye(k + m), lam >= 1e-9]
    for (cv, mm) in boxes:
        c_ = (Si @ cv).reshape(-1, 1)
        cons.append(cp.bmat([[np.array([[mm ** 2 * (1 - 1e-4)]]), c_.T], [c_, P]]) >> 0)
    for x in points:
        xs_ = S @ x
        cons.append(xs_ @ P @ xs_ <= 1 - 1e-3)
    W = np.eye(k) if weight is None else weight
    prob = cp.Problem(cp.Minimize(cp.trace(W @ P)), cons)
    try:
        prob.solve(solver="CLARABEL", max_iter=200)
    except Exception as ex:
        return None, "solver_error"
    if prob.status not in ("optimal", "optimal_inaccurate") or P.value is None:
        return None, prob.status
    Pv = 0.5 * (P.value + P.value.T)
    Po = S @ Pv @ S; Po = 0.5 * (Po + Po.T)
    lamo = np.asarray(lam.value).reshape(-1) * tsc
    # The LMI is homogeneous in (P, lam): scaling both by w > 0 keeps it. If an inaccurate solve left the set slightly
    # outside a box, shrink the set (w > 1) so every containment holds; the interval check is done on the result.
    Pinv = np.linalg.inv(Po)
    worst = max(float(cv @ Pinv @ cv) / mm ** 2 for (cv, mm) in boxes)
    if worst > 1 - 1e-4:
        w = worst / (1 - 1e-4); Po = Po * w; lamo = lamo * w
    return dict(P=Po, lam=lamo), prob.status


def vertex_test(A, B, C, kk, samples=2000, seed=0):
    """Necessary condition: a feasible Lur'e LMI implies A + B diag(theta) C is Hurwitz for every constant theta in the
    sectors. Largest real part over random vertices theta in {0, kk}; positive means no certificate can exist."""
    rng = np.random.default_rng(seed); worst = -np.inf
    for _ in range(samples):
        th = kk * rng.integers(0, 2, len(kk))
        worst = max(worst, float(np.linalg.eigvals(A + B @ np.diag(th) @ C).real.max()))
    return worst


# ---------------------------------------------------------------- interval proof
def iv_chol_pd(Mf):
    N = len(Mf); Lm = [[None] * N for _ in range(N)]
    for j in range(N):
        sacc = Mf[j][j]
        for p in range(j): sacc = sacc - Lm[j][p] * Lm[j][p]
        if not (sacc.a > 0): return False, j
        Lm[j][j] = iv.sqrt(sacc)
        for i in range(j + 1, N):
            sacc = Mf[i][j]
            for p in range(j): sacc = sacc - Lm[i][p] * Lm[j][p]
            Lm[i][j] = sacc / Lm[j][j]
    return True, N


def to_iv(X): return [[iv.mpf(float(X[i, j])) for j in range(X.shape[1])] for i in range(X.shape[0])]


def iv_matmul(X, Y):
    return [[sum((X[i][p] * Y[p][j] for p in range(len(Y))), iv.mpf(0)) for j in range(len(Y[0]))] for i in range(len(X))]


def iv_T(X): return [list(r) for r in zip(*X)]


def verify(A, B, C, kk, boxes, P, lam, beta=BETA):
    """Interval check of every condition with the stored float64 P and multipliers (each taken as an exact float).
    A, B, C, kk enter as exact floats; the sector numbers in them are interval-arithmetic bounds already."""
    k = A.shape[0]; m = B.shape[1]
    Pi = to_iv(P); Ai = to_iv(A); Bi = to_iv(B); Ci = to_iv(C)
    AtP = iv_matmul(iv_T(Ai), Pi); PA = iv_T(AtP); PB = iv_matmul(Pi, Bi)
    Mneg = [[None] * (k + m) for _ in range(k + m)]
    for i in range(k):
        for j in range(k):
            Mneg[i][j] = -(AtP[i][j] + PA[i][j] + iv.mpf(beta) * Pi[i][j])
    for i in range(k):
        for o in range(m):
            v = -(PB[i][o] + Ci[o][i] * iv.mpf(float(kk[o])) * iv.mpf(float(lam[o])))
            Mneg[i][k + o] = v; Mneg[k + o][i] = v
    for o in range(m):
        for q in range(m):
            Mneg[k + o][k + q] = iv.mpf(2.0) * iv.mpf(float(lam[o])) if o == q else iv.mpf(0)
    ok_lmi, piv = iv_chol_pd(Mneg)
    ok_P, _ = iv_chol_pd(Pi)
    ok_box = True; worst = 0.0
    Pinv = np.linalg.inv(P)
    for (cv, mm) in boxes:
        Mb = [[iv.mpf(mm) ** 2 * Pi[i][j] - iv.mpf(float(cv[i])) * iv.mpf(float(cv[j])) for j in range(k)] for i in range(k)]
        okb, _ = iv_chol_pd(Mb)
        worst = max(worst, float(cv @ Pinv @ cv) / mm ** 2)
        ok_box = ok_box and okb
    ok_lam = bool(np.all(np.asarray(lam) > 0))
    return dict(lmi_neg_def=bool(ok_lmi), P_pos_def=bool(ok_P), boxes_ok=bool(ok_box), lam_pos=ok_lam,
                worst_box_use=worst, ok=bool(ok_lmi and ok_P and ok_box and ok_lam))


# ---------------------------------------------------------------- fault-on trajectory and certified CCT
def fault_traj(xstar_pre, P0, H, D, Zf, Vthf, tmax=0.3, dt=1e-4):
    x = xstar_pre.copy(); out = [x.copy()]
    for _ in range(int(round(tmax / dt))):
        a = fm.rhs(x, P0, H, D, Zf, Vthf); b = fm.rhs(x + dt / 2 * a, P0, H, D, Zf, Vthf)
        c = fm.rhs(x + dt / 2 * b, P0, H, D, Zf, Vthf); e = fm.rhs(x + dt * c, P0, H, D, Zf, Vthf)
        x = x + dt / 6 * (a + 2 * b + 2 * c + e); out.append(x.copy())
    return np.array(out), dt


def cert_cct(P, traj, xstar_post, dt, level=1.0 - 1e-3):
    """Longest time the fault-on trajectory stays inside {e^T P e < level} (first exit, float trajectory)."""
    e = traj - xstar_post
    v = np.einsum("ti,ij,tj->t", e, P, e)
    out = np.where(v >= level)[0]
    if len(out) == 0: return (len(traj) - 1) * dt, v
    return max(out[0] - 1, 0) * dt, v
