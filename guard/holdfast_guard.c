#include "holdfast_guard.h"
#include "holdfast_envelope_autogen.h"
#include "holdfast_cells_autogen.h"

/* Point table HF_CCT[s][h][d] is certified at grid points (verify/envelope.py).
 * Cell table HF_CCT_CELL[s][j][k] is proved for every (H, D) in [H_j, H_j+1] x [D_k, D_k+1] (verify/cells.py).
 * Every cell proof holds on the closed cell, so a point on a shared edge can take the LARGEST bound of the cells
 * (and grid point) that contain it: each one is a valid lower bound there. */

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

hf_decision hf_guard_admit(const hf_proposal *p, float t_req)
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
