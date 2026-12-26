/* Online grid strength (Thevenin) estimator for the Holdfast SIL.
 *
 * Model at the PCC, phasors in a frequency-locked frame, network per unit:
 *     V(t) = E0 + E1 * (t - t_c) + Z * I(t)
 *   V: PCC voltage, I: current injected into the grid, Z: Thevenin impedance, E0 + E1 (t - t_c): Thevenin EMF as
 *   seen in the estimator frame. The linear term absorbs slow rotation of the frame against the grid (frequency
 *   error of the PLL, slow settling of the operating point).
 * Complex recursive least squares with forgetting over theta = [E0, E1, Z], regressor phi = [1, t - t_c, I].
 * Default is the instrumental-variable form: instruments z = [1, t - t_c, exp(j w_d t)] with w_d the known dither
 * frequency, so P = (sum w z* phi^T)^-1 and g_k = e_3^T P z_k*. Plain least squares (z = phi) was biased in the SIL
 * because the inverter's own power swings move the frame together with the real part of I.
 *
 * Error bound on Z. With weights w_k = lambda^age, P = (sum w phi* phi^T)^-1 and equation errors e_k at the true
 * theta,  Z_hat - Z = sum_k w_k g_k e_k + (prior term),  g_k = e_3^T P phi_k*.
 * If every |e_k| <= ebar, then |Z_hat - Z| <= ebar * sum_k w_k |g_k| + |prior term|: the worst case over all error
 * sequences bounded by ebar (bounded-noise least squares). The sum runs over a buffer of the last SIL_EST_L
 * regressors, in chunks spread over the supervisory steps; older samples are covered by a tail bound.
 * ebar itself is NOT known: the estimator takes SIL_EST_KAPPA times the largest residual of the current fit,
 * |V_k - phi_k^T theta_hat|, in two tiers: the last SIL_EST_RECENT updates, and everything older in the buffer (the
 * older tier, and the tail beyond the buffer, use the larger of the two maxima).
 * That step is an assumption, not a proof; the SIL measures how often the true |Z| falls outside the bound.
 */
#ifndef SIL_EST_H
#define SIL_EST_H

typedef struct { double re, im; } cplx;

#define SIL_EST_NP 3
#define SIL_EST_L 8000
#define SIL_EST_PASS_EVERY 5   /* start a bound pass every 5 RLS updates (5 ms) */
#define SIL_EST_CHUNK 100      /* 80 supervisory steps per pass, inside the 100-step pass period */
#define SIL_EST_KAPPA 1.5
#define SIL_EST_RECENT 2000   /* updates (2 s): residual tier boundary */
#define SIL_EST_MAF 333     /* one 60 Hz cycle at 50 us */

typedef struct {
    /* SRF-PLL (used for frequency only) and the estimator frame, which integrates the low-passed PLL frequency */
    double theta, w_int, w0, kp, ki, w_hat, tau_w, tau_w_run, theta_f;  /* tau_w before, tau_w_run after the RLS starts */
    /* dq phasors after a one-cycle moving average (removes 60 Hz and its harmonics in dq) and a first-order
     * low-pass (tau_f): together these are the estimator's measurement lag */
    double tau_f, vd, vq, id, iq, vmag;
    double raw_id, raw_iq;  /* unfiltered dq current in the estimator frame (diagnostics only) */
    double maf[SIL_EST_MAF][4], msum[4]; int mpos, mfill;
    /* RLS */
    double lambda, t_c; int t_c_set;
    int frame_nominal;     /* debug only: 1 = estimator frame at exactly 60 Hz (the harness grid frequency) */
    cplx th[SIL_EST_NP];
    cplx P[SIL_EST_NP][SIL_EST_NP];
    double Se, Sw, prior_w, prior_err;
    long n_upd;
    /* history for the bound */
    cplx ibuf[SIL_EST_L];  /* conjugated instrument (conj(I) for least squares) */
    cplx jbuf[SIL_EST_L];  /* I */
    cplx vbuf[SIL_EST_L];  /* V */
    float tbuf[SIL_EST_L];
    int bpos, bfill;
    /* chunked bound pass, on a snapshot of the last row of P and of Z */
    cplx snapP[SIL_EST_NP], snap_z, snap_th[SIL_EST_NP]; double snap_prior, snap_tau;
    int chunk_pos; double chunk_w, acc_g, acc_g2, acc_emax, acc_g_old, acc_emax_old;
    int bound_ready;
    /* outputs (from the last completed pass) */
    double z_mag, dz, dz_stat, ebar, scr_hat, scr_lo, scr_hi;
} sil_est;

void sil_est_init(sil_est *e, double f0);
/* one 3-phase sample (pu of rated peak; v and injected i), every dt. Returns the filtered |V| (pu). */
double sil_est_frontend(sil_est *e, const double v[3], const double i[3], double dt);
/* one RLS update on the current filtered phasors at time t; starts a new bound pass.
 * w_d = 0: plain least squares. w_d > 0 [rad/s]: instrumental variables with the dither phase as instrument. */
void sil_est_rls(sil_est *e, double t, double w_d);
/* one chunk of the bound pass; call every supervisory step. Outputs refresh when a pass completes. */
void sil_est_bound_chunk(sil_est *e);

#endif
