#include "holdfast_guard.h"
#include "holdfast_envelope_autogen.h"
#include "holdfast_cells_autogen.h"
#include "holdfast_cells3d_autogen.h"

/* Point table HF_CCT[s][h][d] is certified at grid points (verify/envelope.py).
 * Cell table HF_CCT_CELL[s][j][k] is proved for every (H, D) in [H_j, H_j+1] x [D_k, D_k+1] at grid SCR s (cells.py).
 * 3-D table HF3_CCT[x][j][k] is proved for every Xg = 1/SCR in [HF3_X_EDGE[x], HF3_X_EDGE[x+1]] and every (H, D) in
 * the cell (cells3d.py); HF3_CCT_P adds a P0 cell. Every proof holds on the closed cell, so at a point on a shared
 * edge the LARGEST bound of the cells that contain it is valid. Over an interval of SCR, every SCR in it lies in some
 * cell that overlaps the interval, so the MINIMUM over the overlapping cells is valid for the whole interval. */

#define HF_NC_H (HF_N_H - 1)
#define HF_NC_D (HF_N_D - 1)

static int on_grid(const float *g, int n, float x)
{
    int i;
    for (i = 0; i < n; i++) if (x == g[i]) return i;
    return -1;
}

/* indices j of cells [g[j], g[j+1]] that contain x (closed); returns how many (0, 1 or 2) */
static int cells_containing(const float *g, int n, float x, int out[2])
{
    int j, c = 0;
    for (j = 0; j < n - 1; j++)
        if (x >= g[j] && x <= g[j + 1]) { if (c < 2) out[c] = j; c++; }
    return c > 2 ? 2 : c;
}

/* best bound over the (H, D) cells listed, for one Xg cell of a [.][HF_NC_H][HF_NC_D] table */
static float hd_best(const float (*t)[HF_NC_D], const int *hj, int nh, const int *dk, int nd)
{
    int a, b; float best = 0.0f;
    for (a = 0; a < nh; a++)
        for (b = 0; b < nd; b++)
            if (t[hj[a]][dk[b]] > best) best = t[hj[a]][dk[b]];
    return best;
}

/* Proved bound over Xg in [xl, xh] for a table tab[nx][HF_NC_H][HF_NC_D] with edges e[nx + 1] (ascending).
 * Returns -1 if [xl, xh] is not inside the table. */
static float cover(const float (*tab)[HF_NC_H][HF_NC_D], const float *e, int nx, float xl, float xh,
                   const int *hj, int nh, const int *dk, int nd)
{
    int i, lo = 0, hi = nx - 1, mid; float v, out;
    if (!(xl >= e[0]) || !(xh <= e[nx]) || !(xl <= xh)) return -1.0f;
    while (lo < hi) {                                  /* first cell i with e[i + 1] >= xl */
        mid = (lo + hi) / 2;
        if (e[mid + 1] >= xl) hi = mid; else lo = mid + 1;
    }
    if (xl == xh) {                                    /* one SCR value: largest bound of the cells containing it */
        out = 0.0f;
        for (i = lo; i < nx && e[i] <= xl; i++)
            if (xl <= e[i + 1]) { v = hd_best(tab[i], hj, nh, dk, nd); if (v > out) out = v; }
        return out;
    }
    out = 1e30f;                                       /* interval: smallest bound of the cells overlapping it */
    for (i = lo; i < nx && e[i] < xh; i++)
        if (e[i + 1] > xl) { v = hd_best(tab[i], hj, nh, dk, nd); if (v < out) out = v; }
    return out;
}

hf_decision hf_guard_admit_snap(const hf_proposal *p, float t_req)
{
    hf_decision out = {0, 0.0f, 0};
    float scr = p->scr_est * (1.0f - p->scr_rel_err);   /* worst case grid strength inside the estimate's uncertainty */
    int si, hj[2], dk[2], nh, nd, a, b, ih, id;
    float best = 0.0f;
    if (scr < HF_SCR_GRID[0]) return out;                /* weaker than the weakest certified grid: reject */
    if (p->H < HF_H_GRID[0] || p->H > HF_H_GRID[HF_N_H - 1]) return out;
    if (p->D < HF_D_GRID[0] || p->D > HF_D_GRID[HF_N_D - 1]) return out;
    si = on_grid(HF_SCR_GRID, HF_N_SCR, scr);
    out.proved = (si >= 0);
    if (si < 0) {                                         /* snap down to the next grid SCR (not proved) */
        for (si = HF_N_SCR - 1; si > 0 && HF_SCR_GRID[si] > scr; si--) {}
    }
    nh = cells_containing(HF_H_GRID, HF_N_H, p->H, hj);
    nd = cells_containing(HF_D_GRID, HF_N_D, p->D, dk);
    for (a = 0; a < nh; a++)
        for (b = 0; b < nd; b++)
            if (HF_CCT_CELL[si][hj[a]][dk[b]] > best) best = HF_CCT_CELL[si][hj[a]][dk[b]];
    ih = on_grid(HF_H_GRID, HF_N_H, p->H); id = on_grid(HF_D_GRID, HF_N_D, p->D);
    if (ih >= 0 && id >= 0 && HF_CCT[si][ih][id] > best) best = HF_CCT[si][ih][id];
    out.cct_lb = best;
    out.admitted = (best >= t_req);
    return out;
}

static int scr_to_x(float scr_lo, float scr_hi, float *xl, float *xh)
{
    if (!(scr_lo > 0.0f) || !(scr_hi >= scr_lo)) return 0;
    *xl = 1.0f / scr_hi;                                  /* scr_hi = INFINITY gives 0 */
    *xh = 1.0f / scr_lo;
    return 1;
}

hf_decision hf_guard_admit_range(float scr_lo, float scr_hi, float H, float D, float t_req)
{
    hf_decision out = {0, 0.0f, 0};
    int hj[2], dk[2], nh, nd, si;
    float xl, xh, v;
    if (!scr_to_x(scr_lo, scr_hi, &xl, &xh)) return out;
    if (H < HF_H_GRID[0] || H > HF_H_GRID[HF_N_H - 1] || D < HF_D_GRID[0] || D > HF_D_GRID[HF_N_D - 1]) return out;
    nh = cells_containing(HF_H_GRID, HF_N_H, H, hj);
    nd = cells_containing(HF_D_GRID, HF_N_D, D, dk);
    v = cover(HF3_CCT, HF3_X_EDGE, HF3_N_X, xl, xh, hj, nh, dk, nd);
    if (v < 0.0f) return out;                             /* SCR interval leaves the table: not covered */
    if (scr_lo == scr_hi && (si = on_grid(HF_SCR_GRID, HF_N_SCR, scr_lo)) >= 0) {   /* grid SCR: 2-D proofs too */
        hf_proposal p; hf_decision d;
        p.scr_est = scr_lo; p.scr_rel_err = 0.0f; p.H = H; p.D = D;
        d = hf_guard_admit_snap(&p, t_req);
        if (d.cct_lb > v) v = d.cct_lb;
    }
    out.cct_lb = v; out.proved = 1; out.admitted = (v >= t_req);
    return out;
}

hf_decision hf_guard_admit(const hf_proposal *p, float t_req)
{
    if (p->scr_rel_err == 0.0f && on_grid(HF_SCR_GRID, HF_N_SCR, p->scr_est) >= 0)
        return hf_guard_admit_snap(p, t_req);             /* unchanged path: grid SCR, no uncertainty */
    return hf_guard_admit_range(p->scr_est * (1.0f - p->scr_rel_err), p->scr_est * (1.0f + p->scr_rel_err),
                                p->H, p->D, t_req);
}

hf_derate hf_guard_derate(float scr_lo, float scr_hi, float p_req, float H, float D, float t_req)
{
    hf_derate out = {0, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    int hj[2], dk[2], nh = 0, nd = 0, pc, j, k;
    float xl, xh, v;
    if (!scr_to_x(scr_lo, scr_hi, &xl, &xh)) return out;
    if (!(p_req >= HF3_P_EDGE[0])) return out;
    if (H > 0.0f) {
        if (H < HF_H_GRID[0] || H > HF_H_GRID[HF_N_H - 1] || D < HF_D_GRID[0] || D > HF_D_GRID[HF_N_D - 1]) return out;
        nh = cells_containing(HF_H_GRID, HF_N_H, H, hj);
        nd = cells_containing(HF_D_GRID, HF_N_D, D, dk);
    }
    for (pc = HF3_N_P - 1; pc >= 0; pc--) {
        if (HF3_P_EDGE[pc] > p_req) continue;             /* this P0 cell lies above the request */
        if (H > 0.0f) {
            v = cover(HF3_CCT_P[pc], HF3_XP_EDGE, HF3_N_XP, xl, xh, hj, nh, dk, nd);
            if (v < 0.0f) return out;
            if (v >= t_req) { out.H = H; out.D = D; out.cct_lb = v; goto found; }
        } else {
            for (j = 0; j < HF_NC_H; j++)
                for (k = 0; k < HF_NC_D; k++) {
                    v = cover(HF3_CCT_P[pc], HF3_XP_EDGE, HF3_N_XP, xl, xh, &j, 1, &k, 1);
                    if (v < 0.0f) return out;
                    if (v >= t_req) { out.H = HF_H_GRID[j]; out.D = HF_D_GRID[k]; out.cct_lb = v; goto found; }
                }
        }
    }
    return out;
found:
    out.proved = 1;
    out.p_cell_lo = HF3_P_EDGE[pc];
    out.p_max = (p_req < HF3_P_EDGE[pc + 1]) ? p_req : HF3_P_EDGE[pc + 1];
    return out;
}
