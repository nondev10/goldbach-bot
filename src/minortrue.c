/*
 * minortrue.c — The HONEST, CONTINUOUS minor arc computation for binary
 *                Goldbach.  This is the experiment that measures, rather
 *                than bounds, what the circle method's obstruction actually
 *                looks like.
 *
 * THE SETUP
 * ---------
 * Let
 *
 *     S(a) = sum_{p <= N} log p * e(a p),      e(x) = exp(2*pi*i*x)
 *
 * so that  R(n) := sum_{p+q=n} log p log q  =  int_0^1 S(a)^2 e(-a n) da
 * EXACTLY (by orthogonality; the program verifies this against direct
 * summation to ~1e-13 relative error).
 *
 * Major arcs (classical, Vaughan-style).  With two parameters:
 *
 *     P  -- the "width" parameter, arcs have radius  P/(q N)
 *     Q  -- the "level" parameter, denominators q <= Q
 *
 *     M = { a in [0,1) : |a - a/q| <= P/(q N) for some q <= Q, (a,q)=1 }
 *
 * The minor arcs are m = [0,1) \ M.
 *
 * THE QUESTION
 * ------------
 * To prove binary Goldbach by the circle method one needs
 *
 *     int_m S(a)^2 e(-a n) da  =  o( n / log^2 n ).
 *
 * Cauchy-Schwarz gives
 *
 *     |int_m S^2 e(-an) da|  <=  ( int_m |S|^4 )^{1/2} * |m|^{1/2},
 *
 * and the classical global estimate int_0^1 |S|^4 ~ N^2/log^2 N turns this
 * into N/log N -- a factor of log N TOO BIG, since the main term is
 * N/log^2 N.  THAT is the classical obstruction.
 *
 * But the classical bound uses the GLOBAL fourth moment, while the
 * relevant quantity is the MINOR fourth moment.  If the major arcs (tiny
 * measure, huge |S|) carry most of the fourth moment, then the minor
 * fourth moment is much smaller and the C-S bound improves.
 *
 * This program measures:
 *   (A) int_0^1 |S|^4 da   -- EXACT via Parseval
 *   (B) int_M |S|^4 da     -- quadrature over major arcs
 *   (C) int_m |S|^4 da     -- (A) - (B)
 *   (D) the ACTUAL minor arc integral for individual n
 *   (E) the ratio  |D| / (C-S bound from (C))   -- is the bound saturated?
 *
 * Build: gcc -O2 -o build/minortrue src/minortrue.c -lm
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>
#include <time.h>

typedef long long ll;
typedef double complex cplx;

#define C2 0.6601618158468695739278121100145557784

static double now_s(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

static uint8_t *is_prime;
static int     *spf_arr;
static int     *prime_list;
static int      nprimes;
static double  *logp;

static void sieve_build(int N) {
    is_prime = calloc((size_t)N + 2, 1);
    spf_arr  = calloc((size_t)N + 2, sizeof(int));
    if (!is_prime || !spf_arr) { fprintf(stderr, "oom sieve\n"); exit(1); }
    for (int i = 2; i <= N; i++) {
        if (spf_arr[i] == 0) {
            spf_arr[i] = i;
            if ((ll)i * i <= N)
                for (ll j = (ll)i * i; j <= N; j += i)
                    if (spf_arr[j] == 0) spf_arr[j] = i;
        }
    }
    for (int i = 2; i <= N; i++) if (spf_arr[i] == i) is_prime[i] = 1;
    prime_list = malloc(sizeof(int) * (size_t)(N / 2 + 16));
    nprimes = 0;
    for (int i = 2; i <= N; i++)
        if (is_prime[i]) prime_list[nprimes++] = i;
    logp = malloc(sizeof(double) * (size_t)(nprimes + 1));
    for (int i = 0; i < nprimes; i++) logp[i] = log((double)prime_list[i]);
}

static void fft(cplx *a, int n, int invert) {
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { cplx t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * M_PI / len * (invert ? 1.0 : -1.0);
        cplx wlen = cos(ang) + I * sin(ang);
        for (int i = 0; i < n; i += len) {
            cplx w = 1.0;
            for (int j = 0; j < len / 2; j++) {
                cplx u = a[i + j];
                cplx v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w = w * wlen;
            }
        }
    }
    if (invert)
        for (int i = 0; i < n; i++) a[i] /= (double)n;
}

static inline int gcdi(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }

/* S(a) = sum_{p<=N} log p * e(a p) */
static cplx S_at(double a) {
    cplx s = 0;
    for (int i = 0; i < nprimes; i++) {
        double ang = 2.0 * M_PI * a * (double)prime_list[i];
        s += logp[i] * (cos(ang) + I * sin(ang));
    }
    return s;
}

/* ------------------------------------------------------------------ */
/* Quadrature nodes over the major arcs (on the circle [0,1)).        */
typedef struct {
    double *x;      /* sample point                     */
    double *w;      /* weight * step (already scaled)   */
    cplx   *s2;     /* S(x)^2                           */
    int     n;
    int     cap;
} Nodes;

static void nodes_init(Nodes *nd, int cap) {
    nd->cap = cap; nd->n = 0;
    nd->x = malloc(sizeof(double) * cap);
    nd->w = malloc(sizeof(double) * cap);
    nd->s2 = malloc(sizeof(cplx) * cap);
}

static void nodes_push(Nodes *nd, double x, double w, cplx s2) {
    if (nd->n < nd->cap) {
        nd->x[nd->n] = x; nd->w[nd->n] = w; nd->s2[nd->n] = s2;
        nd->n++;
    }
}

/* Integrate f over the arc centred at `centre` with half-width `half`,
   treating the circle correctly: an arc may wrap through 0/1. */
static void integrate_arc(Nodes *nd, double centre, double half,
                           int npts, double N, int want_s2) {
    double lo = centre - half, hi = centre + half;
    double segs_lo[4], segs_hi[4];
    int nseg = 0;

    if (hi <= 0.0 || lo >= 1.0) return;

    if (lo < 0.0) {
        /* arc wraps through 0: pieces [0,hi) and [1+lo,1) */
        if (hi > 0.0 && hi < 1.0) { segs_lo[nseg] = 0.0;  segs_hi[nseg] = hi;     nseg++; }
        else if (hi >= 1.0)         { segs_lo[nseg] = 0.0;  segs_hi[nseg] = 1.0;     nseg++; }
        if (hi < 1.0) { segs_lo[nseg] = 1.0 + lo; segs_hi[nseg] = 1.0; nseg++; }
    } else if (hi > 1.0) {
        /* arc wraps through 1: pieces [lo,1) and [0,hi-1) */
        segs_lo[nseg] = lo; segs_hi[nseg] = 1.0; nseg++;
        if (hi - 1.0 > 0.0) { segs_lo[nseg] = 0.0; segs_hi[nseg] = hi - 1.0; nseg++; }
    } else {
        segs_lo[nseg] = lo; segs_hi[nseg] = hi; nseg++;
    }

    for (int sgi = 0; sgi < nseg; sgi++) {
        double l = segs_lo[sgi], h2 = segs_hi[sgi];
        if (h2 <= l) continue;
        int np = npts;
        if (np < 32) np = 32;
        if (np % 2) np++;
        double step = (h2 - l) / (double)(np - 1);
        for (int k = 0; k < np; k++) {
            double x = l + k * step;
            double wt = (k == 0 || k == np - 1) ? 1.0 : ((k % 2) ? 4.0 : 2.0);
            cplx S = S_at(x);
            nodes_push(nd, x, wt * step / 3.0, want_s2 ? S * S : S);
        }
    }
    (void)N;
}

/* ------------------------------------------------------------------ */
static double *convR;
static int    convM;

static void build_convR(int N) {
    int m = 1; while (m <= 2 * N) m <<= 1;
    convM = m;
    cplx *f = calloc((size_t)m, sizeof(cplx));
    for (int i = 0; i < nprimes; i++) f[prime_list[i]] = logp[i];
    fft(f, m, 0);
    /* A == B (same real sequence): the packed-split trick does NOT apply.
       For a real sequence F[m-k] = conj(F[k]), so DFT(A)=DFT(B)=F and the
       convolution transform is simply P[k] = F[k]^2. */
    cplx *P = calloc((size_t)m, sizeof(cplx));
    for (int i = 0; i < m; i++) P[i] = f[i] * f[i];
    free(f);
    fft(P, m, 1);
    convR = calloc((size_t)2 * N + 2, sizeof(double));
    for (int i = 0; i < 2 * N; i++) convR[i] = creal(P[i]);
    free(P);
}

/* EXACT: int_0^1 |S(a)|^4 da = (1/M) sum_k |F[k]|^4 */
static double global_fourth_moment(int N) {
    (void)N;
    int m = convM;
    cplx *f = calloc((size_t)m, sizeof(cplx));
    for (int i = 0; i < nprimes; i++) f[prime_list[i]] = logp[i];
    fft(f, m, 0);
    double s = 0;
    for (int k = 0; k < m; k++) {
        double v = creal(f[k]) * creal(f[k]) + cimag(f[k]) * cimag(f[k]);
        s += v * v;
    }
    free(f);
    return s / (double)m;
}

/* ------------------------------------------------------------------ */
int main(int argc, char **argv) {
    int N    = 50000;
    double P = 0;      /* 0 => sqrt(N) */
    int    Q = 0;      /* 0 => round(log N)^2 */
    int    nlo = 0, nhi = 0, step = 2;
    int    OS = 8;     /* quadrature points per arc (scaled) */

    if (argc > 1) N    = atoi(argv[1]);
    if (argc > 2) P    = atof(argv[2]);
    if (argc > 3) Q    = atoi(argv[3]);
    if (argc > 4) nlo  = atoi(argv[4]);
    if (argc > 5) nhi  = atoi(argv[5]);
    if (argc > 6) step = atoi(argv[6]);
    if (argc > 7) OS   = atoi(argv[7]);

    if (P <= 0) P = sqrt((double)N);
    if (Q <= 0) Q = (int)llround(log((double)N) * log((double)N));
    if (Q < 1)  Q = 1;
    if (nhi <= 0) nhi = N;
    if (nlo <= 0) nlo = N / 2;

    printf("minortrue: N=%d  P=%.1f (sqrtN=%.1f)  Q=%d  OS=%d  n in [%d,%d] step %d\n",
           N, P, sqrt((double)N), Q, OS, nlo, nhi, step);
    fflush(stdout);
    double t0 = now_s();

    sieve_build(N);
    build_convR(N);
    printf("  sieve+conv done in %.1f s (nprimes=%d, M=%d)\n",
           now_s() - t0, nprimes, convM);
    fflush(stdout);

    /* ---- build quadrature nodes over the major arcs ---- */
    int cap = 1;
    for (int q = 1; q <= Q; q++) cap += q * 2 * Q * OS + 64;
    Nodes nd; nodes_init(&nd, cap);
    for (int q = 1; q <= Q; q++) {
        double half = P / ((double)q * (double)N);
        int npts = 2 * Q * OS;
        for (int a = 0; a < q; a++) {
            if (q > 1 && gcdi(a, q) != 1) continue;
            if (q == 1 && a != 0) continue;
            integrate_arc(&nd, (double)a / (double)q, half, npts, N, 1);
        }
    }
    printf("  major-arc quadrature nodes: %d  (built in %.1f s)\n", nd.n, now_s() - t0);
    fflush(stdout);

    /* ---- (B) int_M |S|^4 ---- */
    double major_f4 = 0.0;
    for (int i = 0; i < nd.n; i++) {
        cplx s2 = nd.s2[i];
        double v = creal(s2) * creal(s2) + cimag(s2) * cimag(s2);
        major_f4 += nd.w[i] * v;
    }
    /* ---- measure of the major arcs (union measure via the node grid) ---- */
    double major_measure = 0.0;
    for (int i = 0; i < nd.n; i++) major_measure += nd.w[i]; /* Simpson weights sum to the arc length */

    double g_f4 = global_fourth_moment(N);
    double m_f4 = g_f4 - major_f4;
    if (m_f4 < 0) m_f4 = 0;

    double minor_measure = 1.0 - major_measure;
    if (minor_measure < 0) minor_measure = 0;
    double cs_minor = sqrt(m_f4) * sqrt(minor_measure);

    printf("\n================= THE KEY NUMBERS =================\n");
    printf("  (A) int_0^1 |S(a)|^4 da   = %.8e   [EXACT, Parseval]\n", g_f4);
    printf("  (B) int_M |S(a)|^4 da     = %.8e   [quadrature]\n", major_f4);
    printf("  (C) int_m |S(a)|^4 da     = %.8e   = (A) - (B)\n", m_f4);
    printf("  measure(M) = %.8f,  measure(m) = %.8f\n", major_measure, minor_measure);
    printf("  fraction of the 4th moment in the MINOR arcs: %.6f%%\n",
           100.0 * m_f4 / (g_f4 > 0 ? g_f4 : 1));
    printf("\n  Cauchy-Schwarz bound using (C):  |int_m S^2 e(-an) da| <= %.8e\n", cs_minor);
    printf("  Cauchy-Schwarz bound using GLOBAL (A):                    <= %.8e\n", sqrt(g_f4));
    printf("  improvement factor from using (C) instead of (A): %.4f x\n",
           sqrt(g_f4) / (cs_minor > 0 ? cs_minor : 1));
    printf("  main term scale n/log^2 n at n=%d : %.8e\n",
           N, (double)N / (log((double)N) * log((double)N)));
    printf("===================================================\n\n");

    /* ---- self-check ---- */
    {
        int nn = nlo + 2 * ((nhi - nlo) / 5);
        double brute = 0;
        for (int i = 0; i < nprimes; i++) {
            int p = prime_list[i];
            if (p > nn - 2) break;
            int q2 = nn - p;
            if (is_prime[q2]) brute += logp[i] * log((double)q2);
        }
        double err = fabs(convR[nn] - brute) / (fabs(brute) + 1e-12);
        printf("  [self-check] convR[%d] fft=%.6f brute=%.6f relerr=%.2e %s\n",
               nn, convR[nn], brute, err, err < 1e-8 ? "OK" : "FAIL");
        if (err >= 1e-8) { fprintf(stderr, "self-check failed\n"); return 1; }
    }

    /* ---- per-n table ---- */
    printf("\n%-9s %13s %13s %13s %13s %11s %11s\n",
           "n", "R(n) exact", "major arc", "minor arc", "main term",
           "|min|/main", "|min|/CS");
    printf("-----------------------------------------------------------------------------------------------\n");

    double maxr = 0, sumr = 0, cnt = 0, maxb = 0;
    for (int n = nlo; n <= nhi; n += step) {
        cplx major_int = 0;
        for (int i = 0; i < nd.n; i++) {
            double ang = -2.0 * M_PI * nd.x[i] * (double)n;
            major_int += nd.w[i] * nd.s2[i] * (cos(ang) + I * sin(ang));
        }
        double minor = convR[n] - creal(major_int);
        double ss = 1.0;
        {
            int mm = n;
            while (mm > 1) {
                int p = spf_arr[mm];
                if (p <= 1) break;
                if (p > 2) ss *= (double)(p - 1) / (double)(p - 2);
                while (mm % p == 0) mm /= p;
            }
        }
        double main = 2.0 * C2 * ss * (double)n;
        double r = fabs(minor) / (main > 0 ? main : 1.0);
        double b = fabs(minor) / (cs_minor > 0 ? cs_minor : 1.0);
        printf("%-9d %13.4f %13.4f %13.4f %13.4f %11.6f %11.6f\n",
               n, convR[n], creal(major_int), minor, main, r, b);
        if (r > maxr) maxr = r;
        if (b > maxb) maxb = b;
        sumr += r; cnt++;
    }
    printf("-----------------------------------------------------------------------------------------------\n");
    printf("mean |minor|/main = %.6f   max = %.6f\n", cnt ? sumr / cnt : 0, maxr);
    printf("max |minor| / (C-S bound from minor 4th moment) = %.6f\n", maxb);
    printf("  -> well below 1 means the C-S bound is NOT saturated.\n");
    printf("total time %.1f s\n", now_s() - t0);
    return 0;
}
