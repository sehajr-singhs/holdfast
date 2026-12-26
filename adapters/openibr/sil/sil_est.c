#include "sil_est.h"
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define NP SIL_EST_NP
#define P0 1.0e3
#define IMAX_PU 2.5            /* ADC full scale of the current channel: |I| can never exceed it */
double env_tau_f = 0.02;   /* set by the host (SIL_TAU_F) before sil_est_init */
double env_lambda = 0.999;  /* set by the host (SIL_LAMBDA) */

static cplx cmul(cplx a, cplx b) { cplx r = { a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re }; return r; }
static cplx cconj(cplx a) { cplx r = { a.re, -a.im }; return r; }
static cplx cadd(cplx a, cplx b) { cplx r = { a.re + b.re, a.im + b.im }; return r; }
static cplx csub(cplx a, cplx b) { cplx r = { a.re - b.re, a.im - b.im }; return r; }
static cplx cscale(cplx a, double s) { cplx r = { a.re * s, a.im * s }; return r; }
static double cabs2(cplx a) { return a.re * a.re + a.im * a.im; }

void sil_est_init(sil_est *e, double f0)
{
    double wn = 2.0 * M_PI * 5.0, zeta = 0.7;
    int a, b;
    e->theta = 0.0; e->w_int = 0.0; e->w0 = 2.0 * M_PI * f0; e->kp = 2.0 * zeta * wn; e->ki = wn * wn;
    e->w_hat = e->w0; e->tau_w = 0.5; e->tau_w_run = 30.0; e->theta_f = 0.0;
    e->tau_f = env_tau_f; e->vd = e->vq = e->id = e->iq = 0.0; e->vmag = 0.0;
    for (a = 0; a < SIL_EST_MAF; a++) for (b = 0; b < 4; b++) e->maf[a][b] = 0.0;
    for (b = 0; b < 4; b++) e->msum[b] = 0.0;
    e->mpos = 0; e->mfill = 0;
    e->lambda = env_lambda;
    e->t_c = 0.0; e->t_c_set = 0; e->frame_nominal = 0;
    for (a = 0; a < NP; a++) {
        e->th[a].re = 0.0; e->th[a].im = 0.0;
        for (b = 0; b < NP; b++) { e->P[a][b].re = (a == b) ? P0 : 0.0; e->P[a][b].im = 0.0; }
    }
    e->th[0].re = 1.0;
    e->Se = 0.0; e->Sw = 0.0; e->prior_w = 1.0 / P0;
    e->prior_err = 2.0;                              /* assumed a priori: ||theta0 - theta|| <= 2 (|E0-1|, |E1| in pu/s, |Z|) */
    e->n_upd = 0; e->bpos = 0; e->bfill = 0;
    e->chunk_pos = -1; e->chunk_w = 1.0; e->acc_g = 0.0; e->acc_g2 = 0.0; e->acc_emax = 0.0; e->acc_g_old = 0.0; e->acc_emax_old = 0.0; e->bound_ready = 0;
    e->snap_prior = 0.0; e->snap_tau = 0.0;
    e->z_mag = 0.0; e->dz = 1e9; e->dz_stat = 1e9; e->ebar = 0.0; e->scr_hat = 0.0; e->scr_lo = 0.0; e->scr_hi = 1e9;
}

double sil_est_frontend(sil_est *e, const double v[3], const double i[3], double dt)
{
    double va = (2.0 / 3.0) * (v[0] - 0.5 * v[1] - 0.5 * v[2]);
    double vb = (2.0 / 3.0) * (0.8660254037844386 * (v[1] - v[2]));
    double ia = (2.0 / 3.0) * (i[0] - 0.5 * i[1] - 0.5 * i[2]);
    double ib = (2.0 / 3.0) * (0.8660254037844386 * (i[1] - i[2]));
    double c = cos(e->theta), s = sin(e->theta);
    double pd = va * c + vb * s, pq = -va * s + vb * c;
    double pm = sqrt(pd * pd + pq * pq), err, w, a, vd, vq, id, iq;
    int in_band = (pm >= 0.9 && pm <= 1.1);
    /* SRF-PLL on the instantaneous q component, normalised; held (free-running) when the voltage is out of band */
    err = in_band ? pq / pm : 0.0;
    e->w_int += e->ki * err * dt;
    w = e->w0 + e->kp * err + e->w_int;
    e->theta += w * dt;
    if (e->theta > 2.0 * M_PI) e->theta -= 2.0 * M_PI;
    /* estimator frame: integrates the PLL frequency after a low-pass (tau_w), so it does not follow the fast angle
     * motion that the dither and the inverter cause. This lag is the estimator's PLL lag. */
    if (in_band) e->w_hat += dt / ((e->n_upd > 0 ? e->tau_w_run : e->tau_w) + dt) * (w - e->w_hat);
    e->theta_f += (e->frame_nominal ? e->w0 : e->w_hat) * dt;
    if (e->theta_f > 2.0 * M_PI) e->theta_f -= 2.0 * M_PI;
    c = cos(e->theta_f); s = sin(e->theta_f);
    vd = va * c + vb * s; vq = -va * s + vb * c;
    id = ia * c + ib * s; iq = -ia * s + ib * c;
    e->raw_id = id; e->raw_iq = iq;
    {   /* one-cycle moving average */
        double x[4]; int k;
        x[0] = vd; x[1] = vq; x[2] = id; x[3] = iq;
        for (k = 0; k < 4; k++) { e->msum[k] += x[k] - e->maf[e->mpos][k]; e->maf[e->mpos][k] = x[k]; }
        e->mpos = (e->mpos + 1) % SIL_EST_MAF;
        if (e->mfill < SIL_EST_MAF) e->mfill++;
        vd = e->msum[0] / e->mfill; vq = e->msum[1] / e->mfill; id = e->msum[2] / e->mfill; iq = e->msum[3] / e->mfill;
    }
    a = dt / (e->tau_f + dt);
    e->vd += a * (vd - e->vd); e->vq += a * (vq - e->vq);
    e->id += a * (id - e->id); e->iq += a * (iq - e->iq);
    e->vmag = sqrt(e->vd * e->vd + e->vq * e->vq);
    return e->vmag;
}

void sil_est_rls(sil_est *e, double t, double w_d)
{
    cplx phi[NP], phic[NP], zc[NP], y, u[NP], g[NP], ptp[NP], err, yh, epost;
    double den, lam = e->lambda, tau;
    int a, b;
    if (!e->t_c_set) { e->t_c = t; e->t_c_set = 1; }
    tau = t - e->t_c;
    phi[0].re = 1.0; phi[0].im = 0.0;
    phi[1].re = tau; phi[1].im = 0.0;
    phi[2].re = e->id; phi[2].im = e->iq;
    for (a = 0; a < NP; a++) phic[a] = cconj(phi[a]);
    /* instruments: z = phi for plain least squares (w_d = 0); otherwise the current regressor is replaced by the
     * known dither phase e^{j w_d t}, which is uncorrelated with frame motion and with the inverter's own power swings */
    for (a = 0; a < NP; a++) zc[a] = phic[a];
    if (w_d != 0.0) { zc[2].re = cos(w_d * t); zc[2].im = -sin(w_d * t); }
    y.re = e->vd; y.im = e->vq;
    /* u = P phi*, den = lam + phi^T P phi* */
    den = lam;
    for (a = 0; a < NP; a++) {
        u[a].re = 0.0; u[a].im = 0.0;
        for (b = 0; b < NP; b++) u[a] = cadd(u[a], cmul(e->P[a][b], zc[b]));
    }
    {   /* den = lam + phi^T P z* (complex for IV) */
        cplx dc = { lam, 0.0 }, inv; double m2;
        for (a = 0; a < NP; a++) dc = cadd(dc, cmul(phi[a], u[a]));
        m2 = cabs2(dc); inv.re = dc.re / m2; inv.im = -dc.im / m2;
        for (a = 0; a < NP; a++) g[a] = cmul(u[a], inv);
        den = m2; (void)den;
    }
    yh.re = 0.0; yh.im = 0.0;
    for (a = 0; a < NP; a++) yh = cadd(yh, cmul(phi[a], e->th[a]));
    err = csub(y, yh);
    for (a = 0; a < NP; a++) e->th[a] = cadd(e->th[a], cmul(g[a], err));
    for (b = 0; b < NP; b++) {
        ptp[b].re = 0.0; ptp[b].im = 0.0;
        for (a = 0; a < NP; a++) ptp[b] = cadd(ptp[b], cmul(phi[a], e->P[a][b]));
    }
    for (a = 0; a < NP; a++) for (b = 0; b < NP; b++) e->P[a][b] = cscale(csub(e->P[a][b], cmul(g[a], ptp[b])), 1.0 / lam);
    if (w_d == 0.0) for (a = 0; a < NP; a++) { e->P[a][a].im = 0.0; for (b = a + 1; b < NP; b++) e->P[b][a] = cconj(e->P[a][b]); }
    yh.re = 0.0; yh.im = 0.0;
    for (a = 0; a < NP; a++) yh = cadd(yh, cmul(phi[a], e->th[a]));
    epost = csub(y, yh);
    e->Se = lam * e->Se + cabs2(epost);
    e->Sw = lam * e->Sw + 1.0;
    e->prior_w *= lam;
    e->n_upd++;
    /* history, then a new bound pass on a snapshot */
    e->ibuf[e->bpos] = zc[2];
    e->tbuf[e->bpos] = (float)tau;
    e->jbuf[e->bpos] = phi[2];
    e->vbuf[e->bpos] = y;
    e->bpos = (e->bpos + 1) % SIL_EST_L;
    if (e->bfill < SIL_EST_L) e->bfill++;
    if (e->n_upd % SIL_EST_PASS_EVERY != 1 && e->chunk_pos >= 0) return;   /* a pass is still running */
    if (e->n_upd % SIL_EST_PASS_EVERY != 1 && e->bound_ready) return;
    for (b = 0; b < NP; b++) e->snapP[b] = e->P[NP - 1][b];
    e->snap_z = e->th[NP - 1];
    for (b = 0; b < NP; b++) e->snap_th[b] = e->th[b];
    e->snap_prior = e->prior_w;
    e->snap_tau = tau;
    e->chunk_pos = 0; e->chunk_w = 1.0; e->acc_g = 0.0; e->acc_g2 = 0.0; e->acc_emax = 0.0; e->acc_g_old = 0.0; e->acc_emax_old = 0.0;
}

static void outputs(sil_est *e, double bound_g_old, double bound_prior)
{
    double dof = e->Sw - NP;
    double eold = SIL_EST_KAPPA * (e->acc_emax_old > e->acc_emax ? e->acc_emax_old : e->acc_emax);
    e->ebar = SIL_EST_KAPPA * e->acc_emax;
    e->z_mag = sqrt(cabs2(e->snap_z));
    e->dz = e->ebar * e->acc_g + eold * bound_g_old + bound_prior;
    /* statistical 3-sigma band, for comparison only (never fed to the guard) */
    e->dz_stat = 3.0 * sqrt(e->acc_g2 * e->Se / (dof > 1.0 ? dof : 1.0)) + bound_prior;
    e->scr_hat = e->z_mag > 1e-6 ? 1.0 / e->z_mag : 1e9;
    e->scr_lo = 1.0 / (e->z_mag + e->dz);
    e->scr_hi = (e->z_mag > e->dz) ? 1.0 / (e->z_mag - e->dz) : 1e9;
    e->bound_ready = 1;
}

void sil_est_bound_chunk(sil_est *e)
{
    int c, idx; double lam = e->lambda, w = e->chunk_w;
    if (e->chunk_pos < 0) return;
    for (c = 0; c < SIL_EST_CHUNK && e->chunk_pos < e->bfill; c++, e->chunk_pos++) {
        cplx gk;
        idx = (e->bpos - 1 - e->chunk_pos + 2 * SIL_EST_L) % SIL_EST_L;    /* newest first */
        gk = cadd(cadd(e->snapP[0], cscale(e->snapP[1], (double)e->tbuf[idx])), cmul(e->snapP[2], e->ibuf[idx]));
        if (e->chunk_pos < SIL_EST_RECENT) e->acc_g += w * sqrt(cabs2(gk)); else e->acc_g_old += w * sqrt(cabs2(gk));
        e->acc_g2 += w * w * cabs2(gk);
        {   /* residual of the snapshot fit at this sample */
            cplx r = csub(e->vbuf[idx], cadd(cadd(e->snap_th[0], cscale(e->snap_th[1], (double)e->tbuf[idx])), cmul(e->snap_th[2], e->jbuf[idx])));
            double rm = sqrt(cabs2(r));
            if (e->chunk_pos < SIL_EST_RECENT) { if (rm > e->acc_emax) e->acc_emax = rm; }
            else if (rm > e->acc_emax_old) e->acc_emax_old = rm;
        }
        w *= lam;
    }
    e->chunk_w = w;
    if (e->chunk_pos >= e->bfill) {
        double tail = 0.0, row = 0.0; int b;
        for (b = 0; b < NP; b++) row += cabs2(e->snapP[b]);
        if (e->bfill >= SIL_EST_L)   /* updates older than the buffer: weights sum to w/(1-lam); 0 <= tau <= snap_tau, |I| <= IMAX */
            tail = w / (1.0 - lam) * (sqrt(cabs2(e->snapP[0])) + sqrt(cabs2(e->snapP[1])) * e->snap_tau + sqrt(cabs2(e->snapP[2])) * IMAX_PU);
        outputs(e, e->acc_g_old + tail, sqrt(row) * e->snap_prior * e->prior_err);
        e->chunk_pos = -1;
    }
}
