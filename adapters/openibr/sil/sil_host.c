/* sil_host.c: closed-loop software-in-the-loop ("virtual HIL") for the Holdfast guard with the OpenIBR EMT plant.
 *
 * Plant: OpenIBR's own test-harness network (ac_network.c, 80 kHz, Thevenin grid of strength HARNESS_SCR, balanced
 * grid EMF sag HARNESS_VF from HARNESS_T0 for HARNESS_TF) and converter filter (converter_sim.c), linked unchanged
 * from the local OpenIBR checkout (branch harness/scripted-fault-sweeps).
 * Controller: OpenIBR's gfm_battery_app.c (machine_model_A and the companion modules), linked unchanged and called
 * at its own 5 kHz rate, the same calls the IEEE/CIGRE DLL wrapper makes.
 * Supervisory loop at a fixed 50 us step (every 4 plant steps), as it would run on an inverter DSP:
 *   ADC model (12-bit, Gaussian sensor noise, 1 to 2 sample transport delay) on PCC voltage and current
 *   -> estimator frame PLL + low-pass lag -> RLS Thevenin estimator with an error bound (sil_est.c)
 *   -> tuner proposes (H, D) -> holdfast_guard (guard/holdfast_guard.c, compiled unchanged) admits or rejects.
 * The controller itself also sees the ADC samples (quantized, noisy, delayed) unless SIL_CTRL_IDEAL=1.
 * The chosen setting is applied once, at SIL_TCOMMIT (before the fault), through the same OpenIBR config setters
 * app_task_init uses. Prints one JSON object on stdout.
 *
 * Env: SIL_MODE = fixed | tuner | guarded, SIL_SEED, SIL_DELAY (samples of 50 us), SIL_ADC_BITS, SIL_NOISE_V,
 * SIL_NOISE_I (pu of rated peak), SIL_TREQ [s], SIL_TCOMMIT [s], SIL_QDITHER (pu), SIL_FDITHER [Hz],
 * SIL_TRACE (path, 1 kHz CSV), SIL_CTRL_IDEAL, plus OpenIBR's HARNESS_* variables.
 */
#define _USE_MATH_DEFINES
#include <windows.h>
#include <intrin.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "gfm_battery_app.h"
#include "test_harness/ac_network.h"
#include "test_harness/converter_sim.h"
#include "test_harness/inverter_requests.h"
#include "c_language_library/gfm_essentials/machine_model_A/machineModel_A_autogen.h"

#include "holdfast_guard.h"
#include "holdfast_envelope_autogen.h"
#include "sil_tuner_table.h"
#include "sil_est.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define DT_PLANT   (1.0 / 80e3)
#define SUP_SUB    4                       /* plant steps per supervisory step: 50 us */
#define DLL_SUB    16                      /* plant steps per controller call: 200 us (OpenIBR's own rate) */
#define DT_SUP     (DT_PLANT * SUP_SUB)
#define RLS_EVERY  20                      /* supervisory steps per RLS update: 1 kHz */
#define MAXDELAY   8
#define HIST_N     4096

static double env_d(const char *k, double d) { const char *v = getenv(k); return v ? atof(v) : d; }

/* ---------- RNG ---------- */
static unsigned long long rng_s = 88172645463325252ULL;
static double urand(void) { rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17; return ((rng_s >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static double grand(void) { double u1 = urand(), u2 = urand(); return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2); }

/* ---------- ADC ---------- */
static double adc(double x_pu, double fs_pu, int bits, double sigma)
{
    double lsb = 2.0 * fs_pu / (double)(1 << bits), q;
    x_pu += sigma * grand();
    if (x_pu > fs_pu - lsb) x_pu = fs_pu - lsb;
    if (x_pu < -fs_pu) x_pu = -fs_pu;
    q = floor(x_pu / lsb + 0.5) * lsb;
    return q;
}

/* ---------- timing ---------- */
typedef struct { unsigned long long n, max, sum; unsigned int hist[HIST_N]; unsigned long long over; } thist;
static void th_add(thist *h, unsigned long long t) { h->n++; h->sum += t; if (t > h->max) h->max = t; if (t < HIST_N) h->hist[t]++; else h->over++; }
static unsigned long long th_pct(const thist *h, double p)
{
    unsigned long long target = (unsigned long long)ceil(p * (double)h->n), c = 0; int i;
    for (i = 0; i < HIST_N; i++) { c += h->hist[i]; if (c >= target) return (unsigned long long)i; }
    return h->max;
}
static void th_print(FILE *f, const char *name, const thist *h, double tick_ns)
{
    fprintf(f, "\"%s\": {\"n\": %llu, \"mean_ns\": %.2f, \"p50_ns\": %.1f, \"p99_ns\": %.1f, \"p999_ns\": %.1f, \"p99999_ns\": %.1f, \"max_ns\": %.1f, \"over_hist\": %llu}",
            name, h->n, h->n ? (double)h->sum / (double)h->n * tick_ns : 0.0, th_pct(h, 0.5) * tick_ns, th_pct(h, 0.99) * tick_ns,
            th_pct(h, 0.999) * tick_ns, th_pct(h, 0.99999) * tick_ns, (double)h->max * tick_ns, h->over);
}
static thist T_call, T_sup, T_loop, T_qpc, T_call_cyc, T_tsc;
static inline unsigned long long tsc(void) { _mm_lfence(); { unsigned long long x = __rdtsc(); _mm_lfence(); return x; } }
static LARGE_INTEGER qf;
static inline unsigned long long qpc(void) { LARGE_INTEGER x; QueryPerformanceCounter(&x); return (unsigned long long)x.QuadPart; }

/* ---------- guard wrappers ---------- */
static long n_guard_calls = 0;
static int time_calls = 1;   /* SIL_TIME_CALLS=0: no per-call timers, so the step timing has no instrumentation inside */
static hf_decision guard_call(float scr, float H, float D, float treq)
{
    hf_proposal p; hf_decision d; unsigned long long t0, t1, c0, c1;
    p.scr_est = scr; p.scr_rel_err = 0.0f; p.H = H; p.D = D;
    if (!time_calls) { n_guard_calls++; return hf_guard_admit_snap(&p, treq); }
    t0 = qpc();
    c0 = tsc();
    d = hf_guard_admit_snap(&p, treq);
    c1 = tsc();
    t1 = qpc();
    th_add(&T_call, t1 - t0);
    th_add(&T_call_cyc, c1 - c0);
    n_guard_calls++;
    return d;
}
/* Interval decision: SCR anywhere in [lo, hi]. The guard snaps SCR down to a grid value, so calling it at lo and at
 * every grid SCR inside (lo, hi] covers every grid value the true SCR could snap to. Admit only if all admit. */
static hf_decision guard_interval(double lo, double hi, float H, float D, float treq)
{
    hf_decision out = guard_call((float)lo, H, D, treq), d; int i;
    for (i = 0; i < HF_N_SCR; i++) {
        if (HF_SCR_GRID[i] > lo && HF_SCR_GRID[i] <= hi) {
            d = guard_call(HF_SCR_GRID[i], H, D, treq);
            if (!d.admitted) out.admitted = 0;
            if (d.cct_lb < out.cct_lb) out.cct_lb = d.cct_lb;
            if (!d.proved) out.proved = 0;
        }
    }
    return out;
}

/* ---------- tuner ---------- */
static int guard_search(double lo, double hi, int kstart, float treq);
#define NCAND (HF_N_H * HF_N_D)
static void cand(int k, float *H, float *D) { *H = HF_H_GRID[k / HF_N_D]; *D = HF_D_GRID[k % HF_N_D]; }
/* Test-list tuner: nearest grid SCR to the point estimate, cheapest (H, then D) setting whose certified CCT for the
 * SHALLOW sag only (the last VF in the table, 0.5 pu) covers t_req. Cheapest = lowest H, then lowest D. */
static int tuner(double scr_hat, float treq)
{
    int s = 0, i, k, iv = SIL_N_VF - 1; double best = 1e9;
    for (i = 0; i < HF_N_SCR; i++) if (fabs(HF_SCR_GRID[i] - scr_hat) < best) { best = fabs(HF_SCR_GRID[i] - scr_hat); s = i; }
    for (k = 0; k < NCAND; k++) if (SIL_CCT_VF[iv][s][k / HF_N_D][k % HF_N_D] >= treq) return k;
    return NCAND - 1;
}

/* cheapest admitted candidate at or above kstart in cost order, or -1 (no certified setting) */
static int guard_search(double lo, double hi, int kstart, float treq)
{
    int kk; float H, D;
    for (kk = kstart; kk < NCAND; kk++) { cand(kk, &H, &D); if (guard_interval(lo, hi, H, D, treq).admitted) return kk; }
    return -1;
}

int main(void)
{
    const char *mode = getenv("SIL_MODE") ? getenv("SIL_MODE") : "guarded";
    int is_fixed = !strcmp(mode, "fixed"), is_tuner = !strcmp(mode, "tuner"), is_guarded = !strcmp(mode, "guarded");
    int is_oracle = !strcmp(mode, "guarded_oracle");   /* guard fed the true SCR instead of the estimator interval */
    hf_decision dec_prop_or = {0, 0.0f, 0}; int k_or = -1;
    double T = env_d("HARNESS_T", 10.0), T0 = env_d("HARNESS_T0", 6.0), TF = env_d("HARNESS_TF", 0.1);
    double t_commit = env_d("SIL_TCOMMIT", 5.5), t_est0 = env_d("SIL_TEST0", 2.6);
    float treq = (float)env_d("SIL_TREQ", 0.3);
    int delay = (int)env_d("SIL_DELAY", 2), bits = (int)env_d("SIL_ADC_BITS", 12);
    double sv = env_d("SIL_NOISE_V", 0.005), si = env_d("SIL_NOISE_I", 0.005);
    double qd = env_d("SIL_QDITHER", 0.1), fd = env_d("SIL_FDITHER", 3.0);
    int ctrl_ideal = (int)env_d("SIL_CTRL_IDEAL", 0);
    int est_iv = (int)env_d("SIL_EST_IV", 0);
    double H_def = 2.5, D_def = 2.0, kdroop = 1.0;
    const char *trace_path = getenv("SIL_TRACE");
    FILE *tr = trace_path ? fopen(trace_path, "w") : NULL;
    double VB = VLL_NOM * sqrt(2.0 / 3.0), IB = I_RATED * sqrt(2.0);
    double FSV = 1.5, FSI = 2.5;
    double i_ac[3] = {0, 0, 0}, v_ac[3] = {0, 0, 0}, v_bridge[3] = {0, 0, 0}, v_dc = 0.0;
    bool pwm = false;
    double ring_v[MAXDELAY + 1][3], ring_i[MAXDELAY + 1][3]; int rpos = 0;
    double vmeas[3] = {0, 0, 0}, imeas[3] = {0, 0, 0};
    long nplant = (long)(T / DT_PLANT), n;
    sil_est est;
    int sup_count = 0, hold_until_ok = 0; double hold_t = 0.0;
    /* decision state */
    int committed = 0, k_prop = -1, k_used = -1, no_cert = 0, last_k_tuner = -1, last_k_guard = -1, last_nocert = 0;
    float H_used = (float)H_def, D_used = (float)D_def;
    hf_decision dec_used = {0, 0.0f, 0}, dec_prop = {0, 0.0f, 0}, dec_fixed = {0, 0.0f, 0};
    double ebar_c = 0, scr_hat_c = 0, lo_c = 0, hi_c = 0, dz_c = 0, dzs_c = 0, zmag_c = 0;
    long steps_admit = 0, steps_eval = 0;
    /* slip detection */
    double ang = 0.0, pre_sum = 0.0, swing = 0.0, pre = 0.0, end_min = 1e9, end_max = -1e9, end_fsum = 0.0, fmin = 1e9, fmax = -1e9;
    long pre_n = 0, end_n = 0; int pre_done = 0, tripped = 0; double t_trip = -1.0, vmin_fault = 1e9;
    double imax_pu = 0.0;
    /* coverage of the estimator interval vs the true Thevenin |Z|, after t_est0 + 1 s and before T0 */
    double scr_true = env_d("HARNESS_SCR", 5.0);
    long cov_n = 0, cov_in = 0, cov_in_stat = 0;
    double zth_true;
    unsigned long long wall0, wall1, tl0 = 0, tsc_start = 0, tsc_end = 0;
    long overruns_sup = 0, overruns_loop = 0;
    double budget_ticks;

    {   /* exact Thevenin impedance of the harness network at 60 Hz, network per unit (see ac_network.c) */
        double R = 0.02, X = 1.0 / scr_true, Rsh = 30.0, wt = 2.0 * M_PI * 60.0 * 400e-6;
        double gre, gim, den = R * R + X * X, yre, yim;
        gre = R / den; gim = -X / den;              /* 1/Zg */
        yre = gre + 1.0 / Rsh; yim = gim + wt / Rsh; /* + (1 + j w tau)/Rsh */
        zth_true = 1.0 / sqrt(yre * yre + yim * yim);
    }

    /* keep the plant's scenario in step with this host's defaults */
    if (!getenv("HARNESS_SWEEP")) _putenv("HARNESS_SWEEP=1");
    if (!getenv("HARNESS_T0")) _putenv("HARNESS_T0=6.0");
    rng_s ^= (unsigned long long)env_d("SIL_SEED", 1.0) * 0x9E3779B97F4A7C15ULL;
    QueryPerformanceFrequency(&qf);
    budget_ticks = DT_SUP * (double)qf.QuadPart;
    memset(ring_v, 0, sizeof(ring_v)); memset(ring_i, 0, sizeof(ring_i));
    if (delay < 0) delay = 0;
    if (delay > MAXDELAY) delay = MAXDELAY;

    app_task_init(H_def, D_def, kdroop);
    { extern double env_tau_f, env_lambda; env_tau_f = env_d("SIL_TAU_F", 0.05); env_lambda = env_d("SIL_LAMBDA", 0.999); }
    sil_est_init(&est, 60.0);
    est.frame_nominal = (int)env_d("SIL_FRAME_NOMINAL", 0);
    time_calls = (int)env_d("SIL_TIME_CALLS", 1);
    if (env_d("SIL_RT", 0) > 0.5) {   /* timing runs: high priority, one core */
        SetPriorityClass(GetCurrentProcess(), HIGH_PRIORITY_CLASS);
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_TIME_CRITICAL);
        SetThreadAffinityMask(GetCurrentThread(), (DWORD_PTR)1 << 2);
    }
    /* QPC and TSC overhead calibration */
    { int c; for (c = 0; c < 100000; c++) { unsigned long long a = qpc(), b = qpc(); th_add(&T_qpc, b - a); } }
    { int c; for (c = 0; c < 100000; c++) { unsigned long long a = tsc(), b = tsc(); th_add(&T_tsc, b - a); } }
    tsc_start = tsc();
    if (tr) fprintf(tr, "t,vmag,scr_hat,scr_lo,scr_hi,dz,dz_stat,ebar,zmag,fRotor,angle,H,D,pwm,k_tuner,k_guard,nocert,vd,vq,id,iq,raw_id,raw_iq\n");

    wall0 = qpc();
    for (n = 0; n < nplant; n++) {
        double t = n * DT_PLANT;
        ac_network_step(t, DT_PLANT, i_ac, v_ac);
        converter_sim_step(v_bridge, v_ac, pwm, DT_PLANT, i_ac, &v_dc);

        if (n % SUP_SUB == 0) {
            /* ---- ADC sample into the delay line (this is the sampling instant) ---- */
            unsigned long long ts0, ts1;
            int k, rd;
            if (tl0) { unsigned long long now = qpc(); th_add(&T_loop, now - tl0); if ((double)(now - tl0) > budget_ticks) overruns_loop++; }
            tl0 = qpc();
            for (k = 0; k < 3; k++) {
                ring_v[rpos][k] = adc(v_ac[k] / VB, FSV, bits, sv);
                ring_i[rpos][k] = adc(i_ac[k] / IB, FSI, bits, si);
                if (fabs(i_ac[k] / IB) > imax_pu && t >= T0) imax_pu = fabs(i_ac[k] / IB);
            }
            rd = (rpos - delay + (MAXDELAY + 1)) % (MAXDELAY + 1);
            for (k = 0; k < 3; k++) { vmeas[k] = ring_v[rd][k]; imeas[k] = ring_i[rd][k]; }
            rpos = (rpos + 1) % (MAXDELAY + 1);

            /* ---- supervisory step (timed) ---- */
            ts0 = qpc();
            {
                double vm = sil_est_frontend(&est, vmeas, imeas, DT_SUP);
                int ok_v = (vm > 0.9 && vm < 1.1);
                if (!ok_v) { hold_until_ok = 1; hold_t = t; }
                if (hold_until_ok && ok_v && t - hold_t > 0.5) hold_until_ok = 0;
                if (++sup_count >= RLS_EVERY) {
                    sup_count = 0;
                    if (t >= t_est0 && !hold_until_ok && pwm) sil_est_rls(&est, t, est_iv ? 2.0 * M_PI * fd : 0.0);
                }
                sil_est_bound_chunk(&est);
                /* tuner + guard every step */
                {
                    int kt = tuner(est.scr_hat, treq), kk; float H, D; hf_decision d;
                    last_k_tuner = kt; last_k_guard = -1; last_nocert = 1;
                    if (est.bound_ready) {
                        for (kk = kt; kk < NCAND; kk++) {
                            cand(kk, &H, &D);
                            d = guard_interval(est.scr_lo, est.scr_hi, H, D, treq);
                            if (d.admitted) { last_k_guard = kk; last_nocert = 0; break; }
                        }
                        steps_eval++;
                        if (last_k_guard == kt) steps_admit++;
                    }
                }
            }
            ts1 = qpc();
            if (t >= t_est0) { th_add(&T_sup, ts1 - ts0); if ((double)(ts1 - ts0) > budget_ticks) overruns_sup++; }

            /* coverage of the bound before the fault */
            if (t >= t_est0 + 1.0 && t < T0 && est.bound_ready) {
                cov_n++;
                if (fabs(est.z_mag - zth_true) <= est.dz) cov_in++;
                if (fabs(est.z_mag - zth_true) <= est.dz_stat) cov_in_stat++;
            }

            /* ---- commit the setting once, before the fault ---- */
            if (!committed && t >= t_commit) {
                float H, D;
                committed = 1;
                scr_hat_c = est.scr_hat; lo_c = est.scr_lo; hi_c = est.scr_hi; dz_c = est.dz; dzs_c = est.dz_stat; ebar_c = est.ebar; zmag_c = est.z_mag;
                k_prop = last_k_tuner;
                cand(k_prop, &H, &D);
                dec_prop = guard_interval(lo_c, hi_c, H, D, treq);
                dec_fixed = guard_interval(lo_c, hi_c, (float)H_def, (float)D_def, treq);
                {   /* what the guard says with the TRUE SCR (zero-width interval): reported in every mode */
                    double so = 1.0 / zth_true;
                    dec_prop_or = guard_interval(so, so, H, D, treq);
                    k_or = guard_search(so, so, k_prop, treq);
                }
                if (is_fixed) { H_used = (float)H_def; D_used = (float)D_def; dec_used = dec_fixed; k_used = -1; }
                else if (is_tuner) { H_used = H; D_used = D; dec_used = dec_prop; k_used = k_prop; }
                else if (is_oracle) {
                    double so = 1.0 / zth_true;
                    if (k_or < 0) { no_cert = 1; H_used = (float)H_def; D_used = (float)D_def; dec_used = guard_interval(so, so, H_used, D_used, treq); k_used = -1; }
                    else { k_used = k_or; cand(k_used, &H_used, &D_used); dec_used = guard_interval(so, so, H_used, D_used, treq); }
                }
                else {
                    if (last_nocert) { no_cert = 1; H_used = (float)H_def; D_used = (float)D_def; dec_used = dec_fixed; k_used = -1; }
                    else { k_used = last_k_guard; cand(k_used, &H_used, &D_used); dec_used = guard_interval(lo_c, hi_c, H_used, D_used, treq); }
                }
                set_machineModel_MECHANICAL_CFG_InertialConstant(H_used);
                set_machineModel_MECHANICAL_CFG_kDamper(D_used);
                machineModel_update_derived_config();
            }
        }

        if (n % DLL_SUB == 0) {
            InverterRequests req = inverter_requests(t);
            double vin[3], iin[3]; int k;
            double q = (t > 2.2) ? qd * S_RATED * sin(2.0 * M_PI * fd * t) : 0.0;
            for (k = 0; k < 3; k++) {
                vin[k] = ctrl_ideal ? v_ac[k] : vmeas[k] * VB;
                iin[k] = ctrl_ideal ? i_ac[k] : imeas[k] * IB;
            }
            app_task_5kHz(v_bridge, &pwm, vin, iin, v_dc, req.P_request, req.Q_request + q, req.enable != 0.0,
                          req.P_lim_high, req.P_lim_low);
            /* angle of the virtual rotor vs the 60 Hz grid */
            {
                double f = machineModel_OUT.fRotor, dtc = DT_PLANT * DLL_SUB;
                ang += 2.0 * M_PI * (f - 60.0) * dtc;
                if (t >= T0 - 0.3 && t < T0) { pre_sum += ang; pre_n++; }
                if (t >= T0) {
                    if (!pre_done) { pre_done = 1; pre = pre_n ? pre_sum / pre_n : ang; }
                    if (fabs(ang - pre) > swing) swing = fabs(ang - pre);
                    if (f < fmin) fmin = f;
                    if (f > fmax) fmax = f;
                    if (!pwm && !tripped) { tripped = 1; t_trip = t; }
                    if (t < T0 + TF && est.vmag < vmin_fault) vmin_fault = est.vmag;
                }
                if (t >= T - 0.5) { end_n++; end_fsum += f; if (ang < end_min) end_min = ang; if (ang > end_max) end_max = ang; }
            }
            if (tr && (n % 80) == 0)
                fprintf(tr, "%.4f,%.5f,%.5f,%.5f,%.5f,%.6f,%.6f,%.6f,%.6f,%.5f,%.5f,%.2f,%.2f,%d,%d,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n", t, est.vmag, est.scr_hat,
                        est.scr_lo, est.scr_hi > 1e6 ? -1.0 : est.scr_hi, est.dz, est.dz_stat, est.ebar, est.z_mag, machineModel_OUT.fRotor,
                        ang, machineModel_MECHANICAL_CFG.InertialConstant, machineModel_MECHANICAL_CFG.kDamper, pwm ? 1 : 0,
                        last_k_tuner, last_k_guard, last_nocert, est.vd, est.vq, est.id, est.iq, est.raw_id, est.raw_iq);
        }
    }
    wall1 = qpc();
    tsc_end = tsc();
    if (tr) fclose(tr);

    {
        double tick_ns = 1e9 / (double)qf.QuadPart;
        double fend = end_n ? end_fsum / end_n : 0.0;
        int settled = (fabs(fend - 60.0) < 0.05) && (end_max - end_min < 0.05);
        int slipped = swing > M_PI;
        float Hp, Dp;
        cand(k_prop < 0 ? 0 : k_prop, &Hp, &Dp);
        printf("{\"mode\": \"%s\", \"SCR\": %g, \"VF\": %g, \"T0\": %g, \"TF\": %g, \"T\": %g, \"t_req\": %g, \"t_commit\": %g, ",
               mode, scr_true, env_d("HARNESS_VF", 0.0), T0, TF, T, (double)treq, t_commit);
        printf("\"P_kW\": %g, \"seed\": %g, \"delay_samples\": %d, \"adc_bits\": %d, \"noise_v_pu\": %g, \"noise_i_pu\": %g, \"q_dither_pu\": %g, \"f_dither_hz\": %g, \"ctrl_ideal\": %d, \"tau_f\": %g, \"lambda\": %g, ",
               env_d("HARNESS_P_KW", 1000.0), env_d("SIL_SEED", 1.0), delay, bits, sv, si, qd, fd, ctrl_ideal, est.tau_f, est.lambda);
        printf("\"zth_true_pu\": %.6f, \"scr_true_exact\": %.5f, \"est_at_commit\": {\"scr_hat\": %.5f, \"scr_lo\": %.5f, \"scr_hi\": %.5f, \"zmag\": %.6f, \"dz\": %.6f, \"dz_stat\": %.6f, \"ebar\": %.6f}, ",
               zth_true, 1.0 / zth_true, scr_hat_c, lo_c, hi_c > 1e6 ? -1.0 : hi_c, zmag_c, dz_c, dzs_c, ebar_c);
        printf("\"est_end\": {\"scr_hat\": %.5f, \"scr_lo\": %.5f, \"scr_hi\": %.5f, \"dz\": %.6f, \"n_upd\": %ld}, ",
               est.scr_hat, est.scr_lo, est.scr_hi > 1e6 ? -1.0 : est.scr_hi, est.dz, est.n_upd);
        printf("\"coverage\": {\"n\": %ld, \"in_bound\": %ld, \"in_stat3sigma\": %ld}, ", cov_n, cov_in, cov_in_stat);
        printf("\"proposal\": {\"H\": %g, \"D\": %g, \"guard_admitted\": %d, \"guard_cct_lb\": %g, \"guard_proved\": %d}, ",
               (double)Hp, (double)Dp, dec_prop.admitted, (double)dec_prop.cct_lb, dec_prop.proved);
        printf("\"oracle\": {\"proposal_admitted\": %d, \"proposal_cct_lb\": %g, \"guard_pick_H\": %g, \"guard_pick_D\": %g, \"no_certified_setting\": %d}, ",
               dec_prop_or.admitted, (double)dec_prop_or.cct_lb, k_or < 0 ? -1.0 : (double)HF_H_GRID[k_or / HF_N_D], k_or < 0 ? -1.0 : (double)HF_D_GRID[k_or % HF_N_D], k_or < 0);
        printf("\"fixed_default_guard\": {\"admitted\": %d, \"cct_lb\": %g}, ", dec_fixed.admitted, (double)dec_fixed.cct_lb);
        printf("\"used\": {\"H\": %g, \"D\": %g, \"guard_admitted\": %d, \"guard_cct_lb\": %g, \"guard_proved\": %d, \"no_certified_setting\": %d}, ",
               (double)H_used, (double)D_used, dec_used.admitted, (double)dec_used.cct_lb, dec_used.proved, no_cert);
        printf("\"steps_tuner_proposal_admitted\": %ld, \"steps_evaluated\": %ld, ", steps_admit, steps_eval);
        printf("\"emt\": {\"slipped\": %d, \"settled\": %d, \"tripped\": %d, \"t_trip\": %g, \"pwm_end\": %d, \"max_swing_deg\": %.3f, \"f_min\": %.4f, \"f_max\": %.4f, \"f_end\": %.5f, \"vmin_fault_pu\": %.4f, \"imax_pu\": %.4f, \"ride_through\": %d}, ",
               slipped, settled, tripped, t_trip, pwm ? 1 : 0, swing * 180.0 / M_PI, fmin, fmax, fend, vmin_fault, imax_pu,
               (!slipped && settled && !tripped) ? 1 : 0);
        printf("\"est_state_bytes\": %u, ", (unsigned)sizeof(sil_est));
        printf("\"timing\": {\"per_call_timers\": %d, \"rt_priority\": %d, \"qpc_hz\": %lld, \"tick_ns\": %.3f, \"budget_us\": %.1f, \"guard_calls\": %ld, ", time_calls, (int)env_d("SIL_RT", 0), (long long)qf.QuadPart, tick_ns, DT_SUP * 1e6, n_guard_calls);
        th_print(stdout, "guard_call", &T_call, tick_ns); printf(", ");
        th_print(stdout, "supervisory_step", &T_sup, tick_ns); printf(", ");
        th_print(stdout, "full_sil_step", &T_loop, tick_ns); printf(", ");
        th_print(stdout, "qpc_pair_overhead", &T_qpc, tick_ns); printf(", ");
        {
            double tsc_hz = (double)(tsc_end - tsc_start) / ((double)(wall1 - wall0) / (double)qf.QuadPart);
            printf("\"tsc_hz\": %.0f, ", tsc_hz);
            th_print(stdout, "guard_call_tsc", &T_call_cyc, 1e9 / tsc_hz); printf(", ");
            th_print(stdout, "tsc_pair_overhead", &T_tsc, 1e9 / tsc_hz); printf(", ");
            printf("\"guard_call_cycles\": {\"p50\": %llu, \"p99\": %llu, \"p999\": %llu, \"max\": %llu}, \"tsc_pair_cycles_p50\": %llu, ",
                   th_pct(&T_call_cyc, 0.5), th_pct(&T_call_cyc, 0.99), th_pct(&T_call_cyc, 0.999), T_call_cyc.max, th_pct(&T_tsc, 0.5));
        }
        printf("\"supervisory_overruns\": %ld, \"full_step_overruns\": %ld, \"wall_s\": %.3f}}\n", overruns_sup, overruns_loop,
               (double)(wall1 - wall0) / (double)qf.QuadPart);
        (void)is_guarded;
    }
    return 0;
}
