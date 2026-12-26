/* C port of cells3d.box_cct (same operations in the same order), called through ctypes for speed.
 * cells3d.py checks it against the Python reference (python cells3d.py check).
 * Build: gcc -O2 -shared -o cellkern.dll cellkern.c   (.so on Linux). Do not use -ffast-math. */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct { double E, R, XV, IMAX, W0; } kparams;

static double pw(double d, double V, double X, const kparams *k)
{
    double c = cos(d), s = sin(d);
    double dr = k->E * c - V, di = k->E * s;
    double zi = k->XV + X;
    double den = k->R * k->R + zi * zi;
    double ir = (dr * k->R + di * zi) / den, ii = (di * k->R - dr * zi) / den;
    if (ir * ir + ii * ii > k->IMAX * k->IMAX) {
        double q = (dr * dr + di * di) / (k->IMAX * k->IMAX) - k->R * k->R;
        double xt = sqrt(q > 0.0 ? q : 0.0);
        den = k->R * k->R + xt * xt;
        ir = (dr * k->R + di * xt) / den; ii = (di * k->R - dr * xt) / den;
    }
    return k->E * (c * ir + s * ii);
}

static void P_enclose(double a, double b, double V, double xl, double xh, double Ld, double Lx, int nflt,
                      const kparams *k, double *lo, double *hi)
{
    int n = (xh > xl) ? nflt : 1, i;
    double mn = INFINITY, mx = -INFINITY, v, x, pad;
    for (i = 0; i <= n; i++) {
        x = (xh > xl) ? xl + (xh - xl) * (double)i / (double)n : xl;
        v = pw(a, V, x, k); if (v < mn) mn = v; if (v > mx) mx = v;
    }
    for (i = 0; i <= n; i++) {
        x = (xh > xl) ? xl + (xh - xl) * (double)i / (double)n : xl;
        v = pw(b, V, x, k); if (v < mn) mn = v; if (v > mx) mx = v;
    }
    pad = Ld * (b - a) / 2 + Lx * (xh - xl) / (2 * n);
    *lo = mn - pad; *hi = mx + pad;
}

static double dmin4(double a, double b, double c, double d) { double m = a; if (b < m) m = b; if (c < m) m = c; if (d < m) m = d; return m; }
static double dmax4(double a, double b, double c, double d) { double m = a; if (b > m) m = b; if (c > m) m = c; if (d > m) m = d; return m; }

static void f_enclose(double dl, double dh, double wl, double wh, double pl, double ph, double hl, double hh,
                      double dml, double dmh, double V, double xl, double xh, double Ld, double Lx, int nflt,
                      const kparams *k, double f[4])
{
    double Pl, Ph, num_lo, num_hi, c0, c1, c2, c3;
    P_enclose(dl, dh, V, xl, xh, Ld, Lx, nflt, k, &Pl, &Ph);
    num_lo = pl - Ph - dmax4(dml * wl, dml * wh, dmh * wl, dmh * wh);
    num_hi = ph - Pl - dmin4(dml * wl, dml * wh, dmh * wl, dmh * wh);
    c0 = num_lo / (2 * hl); c1 = num_lo / (2 * hh); c2 = num_hi / (2 * hl); c3 = num_hi / (2 * hh);
    f[0] = k->W0 * wl; f[1] = k->W0 * wh; f[2] = dmin4(c0, c1, c2, c3); f[3] = dmax4(c0, c1, c2, c3);
}

static double mn0(double x) { return x < 0 ? x : 0.0; }
static double mx0(double x) { return x > 0 ? x : 0.0; }

static double G_sup(const double *G, int iu, double ds_, double a, double b)
{
    int i0 = (int)floor((a + M_PI) / ds_), i1 = (int)ceil((b + M_PI) / ds_), i;
    double m = -INFINITY;
    if (i0 < 0) i0 = 0;
    if (i1 > iu) return INFINITY;
    for (i = i0; i <= i1; i++) if (G[i] > m) m = G[i];
    return m;
}

double box_cct(double hl, double hh, double dml, double dmh, double xl, double xh, double pl, double ph, double Vf,
               const double *G, int iu, double ds_, double u_lo, double low, double d0_lo, double d0_hi,
               double Ld, double Lx, int nflt, double DT, double TMAX,
               double E, double R, double XV, double IMAX, double W0)
{
    kparams k; double dl = d0_lo, dh = d0_hi, wl = 0.0, wh = 0.0, t = 0.0, fl[4], g[4];
    double Bdl, Bdh, Bwl, Bwh, nd0, nd1, nw0, nw1, pd, pw_, Wsup, w2;
    long step = 0; int it, ok;
    k.E = E; k.R = R; k.XV = XV; k.IMAX = IMAX; k.W0 = W0;
    while (t < TMAX - 1e-12) {
        f_enclose(dl, dh, wl, wh, pl, ph, hl, hh, dml, dmh, Vf, xl, xh, Ld, Lx, nflt, &k, fl);
        Bdl = dl + mn0(DT * fl[0]); Bdh = dh + mx0(DT * fl[1]);
        Bwl = wl + mn0(DT * fl[2]); Bwh = wh + mx0(DT * fl[3]);
        ok = 0;
        for (it = 0; it < 30; it++) {
            f_enclose(Bdl, Bdh, Bwl, Bwh, pl, ph, hl, hh, dml, dmh, Vf, xl, xh, Ld, Lx, nflt, &k, g);
            nd0 = dl + mn0(DT * g[0]); nd1 = dh + mx0(DT * g[1]); nw0 = wl + mn0(DT * g[2]); nw1 = wh + mx0(DT * g[3]);
            if (nd0 >= Bdl && nd1 <= Bdh && nw0 >= Bwl && nw1 <= Bwh) { ok = 1; break; }
            pd = 0.1 * (nd1 - nd0) + 1e-12; pw_ = 0.1 * (nw1 - nw0) + 1e-15;
            if (nd0 - pd < Bdl) Bdl = nd0 - pd;
            if (nd1 + pd > Bdh) Bdh = nd1 + pd;
            if (nw0 - pw_ < Bwl) Bwl = nw0 - pw_;
            if (nw1 + pw_ > Bwh) Bwh = nw1 + pw_;
        }
        if (!ok) return t;
        if (!(Bdl > low && Bdh < u_lo)) return t;
        w2 = Bwl * Bwl > Bwh * Bwh ? Bwl * Bwl : Bwh * Bwh;
        Wsup = hh * w2 + G_sup(G, iu, ds_, Bdl, Bdh);
        if (!(Wsup < 0.0)) return t;
        dl = dl + DT * g[0]; dh = dh + DT * g[1];
        wl = wl + DT * g[2]; wh = wh + DT * g[3];
        step++; t = (double)step * DT;
    }
    return TMAX;
}
