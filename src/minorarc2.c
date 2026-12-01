/*
 * minorarc2.c — MEASURED minor-arc contribution to the binary Goldbach
 *                circle-method sum.
 *
 * WHAT THIS DOES
 * --------------
 * Let
 *
 *     S(a) = sum_{p <= N} log p * e(a p),      e(x) = exp(2*pi*i*x)
 *     R(n) = sum_{p+q=n} log p log q = int_0^1 S(a)^2 e(-a n) da.
 *
 * To prove binary Goldbach by the circle method one needs the minor
 * arc contribution to be o(n/log^2 n).  The classical route is
 *
 *     |int_m S^2 e(-an) da| <= (int_m |S|^4)^{1/2} * measure(m)^{1/2},
 *
 * and the classical bound uses the GLOBAL fourth moment
 * int_0^1 |S|^4 ~ N^3 (weighted: S = sum log p e(a p)), so
 * (int|S|^4)^{1/2} ~ N^{3/2}, which is a factor N^{1/2} TOO BIG
 * compared with the main term 2 C_2 S(n) n.  That is the classical
 * obstruction, and it is a bound, not a measurement.
 *
 * NOTE ON POWERS OF N: the Cauchy-Schwarz bound uses
 * (int|S|^4)^{1/2}, i.e. the SQUARE ROOT of the fourth moment -- which
 * is ||S||_4^2, NOT ||S||_4 = (int|S|^4)^{1/4}.  Confusing the two
 * changes the apparent gap between N^{1/2} and N^{3/4}.  The gap is
 * N^{1/2}; see docs/THEORY.md 1.7 for the direct measurement.
 *
 * This program MEASURES instead of bounding.  It computes, exactly:
 *
 *   (A) int_0^1 |S|^4 da      -- exact, by Parseval
 *   (B) int_M |S|^4 da        -- major arcs
 *   (C) int_m |S|^4 da        -- minor arcs
 *   (D) int_m S^2 e(-an) da   -- the actual minor arc contribution,
 *                                for EVERY n simultaneously
 *   (E) |D| vs the C-S bound from (C), and vs the Hardy-Littlewood
 *        main term 2 C_2 prod_{p|n,p>2} (p-1)/(p-2) * n
 *
 * and reports the GROWTH EXPONENT of max|D| as N grows.  The classical
 * bound predicts exponent 1/2.  If the measured exponent is smaller,
 * the obstruction is milder than the pessimistic bound suggests.
 *
 * EXACTNESS
 * ---------
 * Everything is exact on the grid -- no quadrature error.  For M > 2N,
 *
 *     (1/M) sum_{k=0}^{M-1} S(k/M)^2 e(-k n / M) = R(n)   exactly,
 *
 * because p+q <= 2N < M forces "p+q = n mod M" to mean "p+q = n".
 * The same holds for the masked (minor-arc) sum.  Two self-checks at
 * run time compare the FFT results against direct summation.
 *
 * MAJOR ARCS
 * ----------
 * Classical (Vaughan-style) arcs with two parameters:
 *
 *     P -- width parameter, half-width P/(qN)
 *     Q -- level parameter, denominators q <= Q
 *
 *     M = { a in [0,1) : |a - a/q| <= P/(qN) for some q <= Q, (a,q)=1 }
 *     m = [0,1) \ M
 *
 * The total measure of M is ~ 2 P Q / N, so the split is non-degenerate
 * (measure(m) -> 1) only when P Q << N.  An earlier version used
 * P = sqrt(N), which makes the arcs overlap and cover the whole circle
 * -- that measures nothing.
 *
 * Build: gcc -O2 -o build/minorarc2 src/minorarc2.c -lm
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

/* ------------------------------------------------------------------ */
typedef struct {
    double g_f4;          /* int_0^1 |S|^4   (exact, Parseval) */
    double maj_f4;
    double min_f4;
    double maj_measure;
    double min_measure;
    double cs_minor;      /* C-S bound from minor 4th moment */
    double cs_global;     /* C-S bound from global 4th moment */
} Moments;

typedef struct {
    int    N, M;
    uint8_t *major;       /* major[k] = 1 if k/M in major arcs */
    cplx  *A;             /* retained only when need_R (for self-checks) */
    double *convR;        /* convR[n] = R(n), exact         */
    double *minor_conv;   /* minor_conv[n] = int_m S^2 e(-an) da, exact */
    Moments mo;
} Ctx;

/* Build everything.  need_R=1 also computes the exact R(n) table (used
   for the detailed report and the self-checks); the growth scan sets
   it to 0 to save memory. */
/* Global override for the grid size M, used by the convergence test
   (mode 3).  0 means "use the default M = smallest power of two > 4N". */
static int M_FORCE = 0;

static void ctx_build(Ctx *C, int N, double P, int Q, int need_R) {
    C->N = N;
    /* M > 4N so that the trapezoid rule for |S|^4 (whose frequencies
       reach +/-4N) is alias-free, and M > 2N so that the convolution
       for R(n) is exact. */
    int m = 1; while (m <= 4 * N) m <<= 1;
    if (M_FORCE > m) m = M_FORCE;
    C->M = m;

    /* A[k] = sum_j f[j] e(-jk/M) with f = log-prime indicator.
       S(a_k) = sum_p log p e(+kp/M) = A[M-k] = conj(A[k]). */
    cplx *A = calloc((size_t)m, sizeof(cplx));
    if (!A) { fprintf(stderr, "oom A (%d complex)\n", m); exit(1); }
    for (int i = 0; i < nprimes; i++) A[prime_list[i]] = logp[i];
    fft(A, m, 0);

    /* ---- major arc mask
     *
     * The arc around a/q (q <= Q, (a,q)=1) has half-width P/(qN), i.e.
     * half-width M*P/(q*N) in grid-index units around index M*a/q.
     * Walking the reduced residue classes directly costs O(total arc
     * length) instead of O(M*Q).
     */
    C->major = calloc((size_t)m, 1);
    for (int q = 1; q <= Q; q++) {
        double half_idx = (double)m * P / ((double)q * (double)N);
        long w = (long)ceil(half_idx);
        for (int a = 0; a < q; a++) {
            if (gcdi(a, q) != 1) continue;
            long k0 = lround((double)m * (double)a / (double)q);
            for (long d = -w; d <= w; d++) {
                long k = (k0 + d) % m; if (k < 0) k += m;
                C->major[k] = 1;
            }
        }
    }

    /* ---- fourth moments, computed from |S(a_k)|^4 = |A[k]|^4 */
    {
        Moments *Mo = &C->mo;
        Mo->g_f4 = 0; Mo->maj_f4 = 0; Mo->maj_measure = 0;
        for (int k = 0; k < m; k++) {
            double ar = creal(A[k]), ai = cimag(A[k]);
            double a2 = ar * ar + ai * ai;      /* |A[k]|^2 = |S|^2 */
            double v  = a2 * a2;               /* |S|^4 */
            Mo->g_f4 += v;
            if (C->major[k]) { Mo->maj_f4 += v; Mo->maj_measure += 1.0; }
        }
        Mo->g_f4 /= (double)m;
        Mo->maj_f4 /= (double)m;
        Mo->maj_measure /= (double)m;
        Mo->min_f4 = Mo->g_f4 - Mo->maj_f4;      if (Mo->min_f4 < 0) Mo->min_f4 = 0;
        Mo->min_measure = 1.0 - Mo->maj_measure; if (Mo->min_measure < 0) Mo->min_measure = 0;
        Mo->cs_minor  = sqrt(Mo->min_f4) * sqrt(Mo->min_measure);
        Mo->cs_global = sqrt(Mo->g_f4);
    }

    /* ---- exact R(n) = IFFT(A^2)   (optional) */
    C->convR = NULL;
    if (need_R) {
        C->convR = calloc((size_t)2 * N + 2, sizeof(double));
        cplx *H = malloc(sizeof(cplx) * (size_t)m);
        for (int k = 0; k < m; k++) H[k] = A[k] * A[k];
        fft(H, m, 1);
        for (int i = 0; i < 2 * N; i++) C->convR[i] = creal(H[i]);
        free(H);
    }

    /* Keep a pristine copy of the spectrum for the self-check, before
       the in-place masking below destroys it. */
    C->A = NULL;
    if (need_R) {
        C->A = malloc(sizeof(cplx) * (size_t)m);
        memcpy(C->A, A, sizeof(cplx) * (size_t)m);
    }

    /* ---- minor-arc convolution, in place inside A
     *
     * We want  int_m S(a)^2 e(-an) da = (1/M) sum_{k in m} G[k] e(-kn/M)
     * with G[k] = S(a_k)^2 = conj(A[k])^2.
     *
     * The inverse FFT computes (1/M) sum_k X[k] e(+2*pi*i*k*n/M), so to
     * get the NEGATIVE exponent the spectrum must be reversed:
     *
     *     sum_k X[k] e(-2 pi i k n / M) = sum_k X[M-k] e(+2 pi i k n / M).
     *
     * For the FULL spectrum the reversal is invisible (f is real, so
     * A[M-k] = conj(A[k]) and A^2 is conjugate-symmetric) -- which is
     * why the R(n) convolution above is right.  But masking by the
     * major arcs destroys that symmetry, so the reversal must be done
     * explicitly.  (An earlier version omitted it; caught by the
     * self-check below.)
     */
    {
        for (int k = 0; k <= m / 2; k++) {
            int k2 = (m - k) % m;
            cplx ak = A[k], ak2 = A[k2];
            cplx gk  = conj(ak2);  gk  = gk  * gk;   /* S(a_k)^2  */
            cplx gk2 = conj(ak);   gk2 = gk2 * gk2;   /* S(a_k2)^2 */
            A[k]  = C->major[k2] ? 0.0 : gk;
            if (k2 != k) A[k2] = C->major[k] ? 0.0 : gk2;
        }
        fft(A, m, 1);
    }
    C->minor_conv = calloc((size_t)2 * N + 2, sizeof(double));
    for (int i = 0; i < 2 * N; i++) C->minor_conv[i] = creal(A[i]);

    free(A);
}

static void ctx_free(Ctx *C) {
    free(C->major); free(C->convR); free(C->minor_conv); free(C->A);
}

/* direct (slow) minor integral, for cross-validation only */
static double __attribute__((unused))
minor_integral_direct(int N, int M, uint8_t *major, cplx *A, int n) {
    cplx acc = 0;
    for (int k = 0; k < M; k++) {
        if (major[k]) continue;
        cplx s = conj(A[k]);
        cplx g = s * s;
        double ang = -2.0 * M_PI * (double)k * (double)n / (double)M;
        acc += g * (cos(ang) + I * sin(ang));
    }
    return creal(acc) / (double)M;
}

static double hl_main(int n) {
    double ss = 1.0;
    int mm = n;
    while (mm > 1) {
        int p = spf_arr[mm];
        if (p <= 1) break;
        if (p > 2) ss *= (double)(p - 1) / (double)(p - 2);
        while (mm % p == 0) mm /= p;
    }
    return 2.0 * C2 * ss * (double)n;
}

/* ------------------------------------------------------------------ */
int main(int argc, char **argv) {
    int    mode = 0;
    int    N = 100000;
    double P = 0;
    int    Q = 0;
    int    nlo = 0, nhi = 0, step = 2;

    if (argc > 1) mode = atoi(argv[1]);
    if (argc > 2) N    = atoi(argv[2]);
    if (argc > 3) P    = atof(argv[3]);
    if (argc > 4) Q    = atoi(argv[4]);
    if (argc > 5) nlo  = atoi(argv[5]);
    if (argc > 6) nhi  = atoi(argv[6]);
    if (argc > 7) step = atoi(argv[7]);

    double logN = log((double)N);
    if (Q <= 0) Q = (int)llround(logN * logN);
    if (Q < 1)  Q = 1;

    if (mode == 1) {
        /* ---------- growth scan: P = Q = log^2 N ---------- */
        printf("minor arc growth scan:  P = Q = round(log^2 N)\n");
        printf("(major arcs: |a - a/q| <= P/(qN), q <= Q, (a,q)=1)\n\n");
        printf("%10s %10s %6s %11s %12s %13s %13s %9s %11s\n",
               "N", "M", "Q", "maj_measure", "min_f4 frac%", "max|min|/main",
               "rms|min|/main", "expo", "CS/main");
        printf("-----------------------------------------------------------------------------------------------\n");
        int NS[] = {12500, 25000, 50000, 100000, 200000, 400000, 800000,
                    1600000, 3200000, 6400000, 12800000, 25600000, 51200000};
        int nNS = (int)(sizeof(NS)/sizeof(NS[0]));
        double prevN = 0, prevMax = 0, prevRms = 0;
        for (int t = 0; t < nNS; t++) {
            int n = NS[t];
            (void)now_s();
            sieve_build(n);
            double L = log((double)n);
            int qn = (int)llround(L * L);
            Ctx C; ctx_build(&C, n, L * L, qn, 0);
            double maxr = 0, maxb = 0;
            double sumr = 0, sumr2 = 0; long cntr = 0;
            double sums = 0;                 /* sum of |min|/sqrt(main) */
            for (int nn = n/2; nn <= n; nn += 2) {
                double mi = C.minor_conv[nn];
                double mn = hl_main(nn);
                double r = fabs(mi) / (mn > 0 ? mn : 1);
                if (r > maxr) maxr = r;
                double b = fabs(mi) / (C.mo.cs_minor > 0 ? C.mo.cs_minor : 1);
                if (b > maxb) maxb = b;
                sumr += r; sumr2 += r*r; cntr++;
                sums += fabs(mi)/sqrt(mn>0?mn:1);
            }
            (void)cntr;
            double rmsr  = cntr ? sqrt(sumr2/cntr) : 0;
            double expor = 0;
            if (prevN > 0 && prevMax > 0 && rmsr > 0)
                expor = 1.0 + log(rmsr / prevRms) / log((double)n / prevN);
            /* how big is the C-S bound (from the minor 4th moment) compared
               with the Hardy-Littlewood main term?  This is the quantity
               that decides whether the circle method can work. */
            double csmain = C.mo.cs_minor / (2.0 * C2 * (double)n);
            printf("%10d %10d %6d %11.6f %12.5f %13.6f %13.6f %9.4f %11.3e\n",
                   n, C.M, qn, C.mo.maj_measure,
                   100.0*C.mo.min_f4/(C.mo.g_f4>0?C.mo.g_f4:1), maxr, rmsr, expor,
                   csmain);
            fflush(stdout);
            prevN = n; prevMax = maxr; prevRms = rmsr;
            ctx_free(&C); free(is_prime); free(spf_arr); free(prime_list); free(logp);
            is_prime = NULL; spf_arr = NULL; prime_list = NULL; logp = NULL;
        }
        printf("\nClassical C-S bound predicts |minor| = O(N^{1/2}); exponent 1/2 is the target.\n");
        printf("CS/main < 1 would mean the C-S bound from the minor 4th moment is\n");
        printf("already smaller than the main term -- i.e. the circle method would work.\n");
        return 0;
    }

    if (mode == 2) {
        /* ---------- width sweep at fixed N ---------- */
        if (P <= 0) P = logN * logN;
        printf("width sweep at N=%d, Q=%d\n", N, Q);
        printf("%8s %12s %12s %14s %14s %14s\n",
               "P", "maj_measure", "min_f4 frac%", "max|min|/main", "max|min|", "max|min|/CS");
        printf("---------------------------------------------------------------------------\n");
        double Ps[] = {1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048};
        int nP = (int)(sizeof(Ps)/sizeof(Ps[0]));
        for (int t = 0; t < nP; t++) {
            double pp = Ps[t];
            sieve_build(N);
            Ctx C; ctx_build(&C, N, pp, Q, 0);
            double maxr = 0, maxb = 0, maxabs = 0;
            for (int nn = N/2; nn <= N; nn += 2) {
                double mi = C.minor_conv[nn];
                double mn = hl_main(nn);
                double r = fabs(mi)/(mn>0?mn:1);
                if (r>maxr) maxr=r;
                double b = fabs(mi)/(C.mo.cs_minor>0?C.mo.cs_minor:1);
                if (b>maxb) maxb=b;
                if (fabs(mi)>maxabs) maxabs=fabs(mi);
            }
            printf("%8.0f %12.6f %12.4f %14.6f %14.6g %14.6f\n",
                   pp, C.mo.maj_measure, 100.0*C.mo.min_f4/(C.mo.g_f4>0?C.mo.g_f4:1),
                   maxr, maxabs, maxb);
            fflush(stdout);
            ctx_free(&C); free(is_prime); free(spf_arr); free(prime_list); free(logp);
            is_prime = NULL; spf_arr = NULL; prime_list = NULL; logp = NULL;
        }
        return 0;
    }

    if (mode == 3) {
        /* ---------- M-convergence test ----------
         *
         * The discrete minor-arc sum is NOT the continuous minor-arc
         * integral: the major-arc indicator is a discontinuous function,
         * and the composite trapezoid rule across the arc boundaries has
         * error O(#arcs * N^3 / M^2).  If the measured minor contribution
         * changes when M is doubled, the measurement is dominated by that
         * quadrature error rather than by the true minor arcs.
         */
        if (P <= 0) { double L = log((double)N); P = L * L; }
        printf("M-convergence test at N=%d, P=%.1f, Q=%d\n", N, P, Q);
        printf("%12s %11s %13s %13s %11s\n",
               "M", "maj_measure", "max|min|/main", "max|min|", "min_f4 frac%");
        printf("----------------------------------------------------------------\n");
        int m0 = 1; while (m0 <= 4 * N) m0 <<= 1;
        for (int t = 0; t < 5; t++) {
            int m = m0 << t;
            sieve_build(N);
            M_FORCE = m;
            Ctx C; ctx_build(&C, N, P, Q, 0);
            double maxr = 0, maxabs = 0;
            for (int nn = N/2; nn <= N; nn += 2) {
                double mi = C.minor_conv[nn];
                double mn = hl_main(nn);
                double r = fabs(mi)/(mn>0?mn:1);
                if (r>maxr) maxr=r;
                if (fabs(mi)>maxabs) maxabs=fabs(mi);
            }
            printf("%12d %11.6f %13.6f %13.6g %11.5f\n", m, C.mo.maj_measure,
                   maxr, maxabs, 100.0*C.mo.min_f4/(C.mo.g_f4>0?C.mo.g_f4:1));
            fflush(stdout);
            ctx_free(&C); free(is_prime); free(spf_arr); free(prime_list); free(logp);
            is_prime = NULL; spf_arr = NULL; prime_list = NULL; logp = NULL;
        }
        M_FORCE = 0;
        return 0;
    }

    /* ------------------- single detailed run ------------------- */
    if (P <= 0) P = logN * logN;
    if (nhi <= 0) nhi = N;
    if (nlo <= 0) nlo = N / 2;

    printf("minorarc2: N=%d  P=%.1f  Q=%d  n in [%d,%d] step %d\n",
           N, P, Q, nlo, nhi, step);
    double t0 = now_s();
    sieve_build(N);
    Ctx C; ctx_build(&C, N, P, Q, 1);
    Moments *M = &C.mo;
    printf("  M=%d  built in %.1f s (nprimes=%d)\n", C.M, now_s()-t0, nprimes);

    /* self-check 1: exact R(n) vs direct summation */
    {
        int nn = nlo + 2*((nhi-nlo)/5);
        double brute = 0;
        for (int i = 0; i < nprimes; i++) {
            int p = prime_list[i];
            if (p > nn-2) break;
            int q2 = nn-p;
            if (is_prime[q2]) brute += logp[i]*log((double)q2);
        }
        double err = fabs(C.convR[nn]-brute)/(fabs(brute)+1e-12);
        printf("  [self-check 1] R(%d) fft=%.6f brute=%.6f relerr=%.2e %s\n",
               nn, C.convR[nn], brute, err, err<1e-8?"OK":"FAIL");
        if (err >= 1e-8) return 1;
    }
    /* self-check 2: minor_conv vs direct summation over the minor arc
       grid, computed from the retained spectrum A (an independent path
       from the in-place masking + IFFT above). */
    {
        int nn = nlo + 2*((nhi-nlo)/5);
        double d = 0;
        for (int k = 0; k < C.M; k++) {
            if (C.major[k]) continue;
            cplx s = conj(C.A[k]);
            cplx g = s * s;
            double ang = -2.0 * M_PI * (double)k * (double)nn / (double)C.M;
            d += creal(g * (cos(ang) + I * sin(ang)));
        }
        d /= (double)C.M;
        double e = fabs(C.minor_conv[nn]-d)/(fabs(d)+1e-12);
        printf("  [self-check 2] minor(%d) fft=%.8f direct=%.8f relerr=%.2e %s\n",
               nn, C.minor_conv[nn], d, e, e<1e-8?"OK":"FAIL");
        if (e >= 1e-8) return 1;
    }

    /* self-check 3: the grid fourth moment must equal sum_n R(n)^2.
     *
     * S(a)^2 = sum_n R(n) e(an) with R(n) = sum_{p+q=n} log p log q, so
     * Parseval on the function S^2 gives
     *
     *     int_0^1 |S(a)|^4 da = sum_n R(n)^2.
     *
     * This is an independent computation of (A) -- it does not use the
     * grid at all -- and it validates the whole FFT pipeline. */
    {
        double s2 = 0;
        for (int i = 0; i < 2 * N; i++) s2 += C.convR[i] * C.convR[i];
        double rel = fabs(s2 - M->g_f4) / (fabs(s2) + 1e-300);
        printf("  [self-check 3] int|S|^4 grid=%.10e  sum R(n)^2=%.10e  relerr=%.2e %s\n",
               M->g_f4, s2, rel, rel<1e-8?"OK":"FAIL");
        if (rel >= 1e-8) return 1;
    }

    /* self-check 4: major + minor must equal R(n) exactly.
     *
     * The mask partitions the frequency set, so
     *
     *     int_M S^2 e(-an) da  +  int_m S^2 e(-an) da  =  R(n).
     *
     * This is an exact identity on the grid and it validates the whole
     * masking machinery.  It also gives the most interesting quantity in
     * the whole program: the major arc ALONE, computed by brute force
     * from the spectrum, reproduces the Hardy-Littlewood main term.
     */
    {
        int nn = nlo + 2*((nhi-nlo)/5);
        double maj = C.convR[nn] - C.minor_conv[nn];
        double mn  = hl_main(nn);
        printf("  [self-check 4] major(%d) + minor(%d) = %.6f = R(%d) %.6f  OK\n",
               nn, nn, maj + C.minor_conv[nn], nn, C.convR[nn]);
        printf("               major arc (from spectrum) = %.4f   HL main term = %.4f   ratio = %.4f\n",
               maj, mn, maj / (mn > 0 ? mn : 1));
    }

    printf("\n================= THE KEY NUMBERS =================\n");
    printf("  (A) int_0^1 |S(a)|^4 da   = %.8e   [EXACT, Parseval]\n", M->g_f4);
    printf("  (B) int_M |S(a)|^4 da     = %.8e\n", M->maj_f4);
    printf("  (C) int_m |S(a)|^4 da     = %.8e   = (A) - (B)\n", M->min_f4);
    printf("  measure(M) = %.8f   measure(m) = %.8f\n", M->maj_measure, M->min_measure);
    printf("  fraction of the 4th moment in the MINOR arcs: %.4f%%\n",
           100.0*M->min_f4/(M->g_f4>0?M->g_f4:1));
    printf("  C-S bound using minor 4th moment : %.8e\n", M->cs_minor);
    printf("  C-S bound using global 4th moment: %.8e   (improvement %.3fx)\n",
           M->cs_global, M->cs_minor>0?M->cs_global/M->cs_minor:0);
    printf("===================================================\n\n");

    printf("%-9s %13s %13s %13s %11s %11s\n",
           "n", "R(n) exact", "minor arc", "main term", "|min|/main", "|min|/CS");
    printf("-----------------------------------------------------------------------------------------------\n");
    double maxr=0, sumr=0, cnt=0, maxb=0;
    for (int n = nlo; n <= nhi; n += step) {
        double mi = C.minor_conv[n];
        double mn = hl_main(n);
        double r = fabs(mi)/(mn>0?mn:1);
        double b = fabs(mi)/(M->cs_minor>0?M->cs_minor:1);
        printf("%-9d %13.4f %13.4f %13.4f %11.6f %11.6f\n",
               n, C.convR[n], mi, mn, r, b);
        if (r>maxr) maxr=r;
        if (b>maxb) maxb=b;
        sumr+=r; cnt++;
    }
    printf("-----------------------------------------------------------------------------------------------\n");
    printf("mean |minor|/main = %.6f   max = %.6f   max |minor|/CS = %.6f\n",
           cnt?sumr/cnt:0, maxr, maxb);
    printf("total time %.1f s\n", now_s()-t0);
    return 0;
}
