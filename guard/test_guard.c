/* Unit checks and timing for holdfast_guard on the build machine (not an embedded WCET claim). */
#include <stdio.h>
#include <time.h>
#include "holdfast_guard.h"
#include "holdfast_envelope_autogen.h"
#include "holdfast_cells_autogen.h"

static int fails = 0;
#define CHECK(c, msg) do { if (!(c)) { printf("FAIL: %s\n", msg); fails++; } } while (0)

int main(void)
{
    hf_proposal p; hf_decision d; int i, j, k; volatile float sink = 0; clock_t t0; double ns;
    /* 1. on-grid proposals are at least the point certificate and marked proved */
    for (i = 0; i < HF_N_SCR; i++) for (j = 0; j < HF_N_H; j++) for (k = 0; k < HF_N_D; k++) {
        p.scr_est = HF_SCR_GRID[i]; p.scr_rel_err = 0.0f; p.H = HF_H_GRID[j]; p.D = HF_D_GRID[k];
        d = hf_guard_admit(&p, 0.0f);
        CHECK(d.cct_lb >= HF_CCT[i][j][k] && d.proved, "on-grid value is at least the point certificate, and proved");
    }
    /* 2. an (H, D) strictly inside a cell at a grid SCR uses that cell's proved value and is marked proved */
    p.scr_est = 3.0f; p.scr_rel_err = 0.0f; p.H = 1.5f; p.D = 15.0f;
    d = hf_guard_admit(&p, 0.0f);
    CHECK(d.cct_lb == HF_CCT_CELL[2][1][1] && d.proved, "interior point uses its proved cell");
    /* 2b. SCR between grid values is snapped down and NOT marked proved */
    p.scr_est = 2.5f; d = hf_guard_admit(&p, 0.0f);
    CHECK(!d.proved && d.cct_lb == HF_CCT_CELL[1][1][1], "off-grid SCR snaps down, not proved");
    /* 3. outside the table is rejected */
    p.scr_est = 1.0f; d = hf_guard_admit(&p, 0.0f); CHECK(!d.admitted, "weak grid below table rejected");
    p.scr_est = 3.0f; p.H = 0.2f; d = hf_guard_admit(&p, 0.0f); CHECK(!d.admitted, "H below table rejected");
    p.H = 20.0f; d = hf_guard_admit(&p, 0.0f); CHECK(!d.admitted, "H above table rejected");
    /* 4. SCR uncertainty can only make the decision more conservative */
    p.scr_est = 5.0f; p.H = 2.0f; p.D = 20.0f; p.scr_rel_err = 0.0f; d = hf_guard_admit(&p, 0.0f);
    p.scr_rel_err = 0.3f; { hf_decision d2 = hf_guard_admit(&p, 0.0f); CHECK(d2.cct_lb <= d.cct_lb, "uncertainty is conservative"); }
    /* timing */
    p.scr_est = 2.7f; p.scr_rel_err = 0.2f; p.H = 1.7f; p.D = 17.0f;
    t0 = clock();
    for (i = 0; i < 10000000; i++) { p.H = 0.5f + (float)(i % 750) * 0.01f; d = hf_guard_admit(&p, 0.03f); sink += d.cct_lb; }
    ns = (double)(clock() - t0) / CLOCKS_PER_SEC * 1e9 / 1e7;
    printf("checks failed: %d\nmean time per decision on this PC: %.1f ns (sink %g)\n", fails, ns, (double)sink);
    return fails != 0;
}
