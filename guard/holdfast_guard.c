#include "holdfast_guard.h"
#include "holdfast_envelope_autogen.h"

/* index i with grid[i] <= x < grid[i+1]; -1 if x is below the grid; n-1 if at or above the last point */
static int cell_lo(const float *grid, int n, float x)
{
    int i;
    if (x < grid[0]) return -1;
    for (i = 0; i < n - 1; i++)
        if (x < grid[i + 1]) return i;
    return n - 1;
}

static int cell_hi(int lo, int n, const float *grid, float x)
{
    if (lo == n - 1) return lo;
    return (x == grid[lo]) ? lo : lo + 1;
}

hf_decision hf_guard_admit(const hf_proposal *p, float t_req)
{
    hf_decision out = {0, 0.0f};
    /* worst case grid strength inside the estimate's uncertainty */
    float scr = p->scr_est * (1.0f - p->scr_rel_err);
    int s0 = cell_lo(HF_SCR_GRID, HF_N_SCR, scr);
    int h0 = cell_lo(HF_H_GRID, HF_N_H, p->H);
    int d0 = cell_lo(HF_D_GRID, HF_N_D, p->D);
    int s1, h1, d1, a, b, c;
    float m = 1e9f;
    if (s0 < 0 || h0 < 0 || d0 < 0) return out;          /* outside the certified table: reject */
    if (p->H > HF_H_GRID[HF_N_H - 1] || p->D > HF_D_GRID[HF_N_D - 1]) return out;
    s1 = cell_hi(s0, HF_N_SCR, HF_SCR_GRID, scr);
    h1 = cell_hi(h0, HF_N_H, HF_H_GRID, p->H);
    d1 = cell_hi(d0, HF_N_D, HF_D_GRID, p->D);
    /* the minimum over the cell's corners is the value used for the decision */
    for (a = s0; a <= s1; a++)
        for (b = h0; b <= h1; b++)
            for (c = d0; c <= d1; c++)
                if (HF_CCT[a][b][c] < m) m = HF_CCT[a][b][c];
    /* SCR above the table: use the strongest certified column, which is conservative if CCT grows with SCR */
    out.cct_lb = m;
    out.admitted = (m >= t_req);
    return out;
}
