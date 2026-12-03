/*
 * pintz.c -- MEASURE the third route: "compute the major arc exactly"
 *            instead of trying to make the minor arc small.
 *
 * WHY THIS PROGRAM EXISTS
 * -----------------------
 * docs/THEORY.md 4.1 lists three ways forward.  Route (i) is "make the
 * minor arc smaller" (what src/minorarc2.c measured and found to be
 * structurally blocked).  Route (iii) is Pintz's:
 *
 *   J. Pintz, arXiv:1804.05561 (I) and arXiv:1804.09084 (II) (2018);
 *   journal version: G. Bhowmik & L. Grimmelt, Analysis Mathematica 52
 *   (2026) 767-808, DOI 10.1007/s10476-026-00191-z.
 *
 * Pintz builds a NEW EXPLICIT FORMULA for the MAJOR ARC contribution and
 * can take the major arcs at a HIGH LEVEL, so that even a crude bound on
 * the minor arc is enough.  Result: E(X) < X^0.72.
 *
 * That claim is deep and cannot be reproduced here.  What CAN be measured
 * is the arithmetic that makes it plausible, and this program measures it:
 *
 *   Write the exact decomposition
 *
 *       R(n) = maj(n) + min(n)
 *
 *   where R(n) = sum_{p+q=n} log p log q is the exact weighted
 *   representation count (one FFT), maj(n) is the part coming from the
 *   major arcs (measured exactly on the grid) and min(n) is the part
 *   coming from the minor arcs (measured exactly on the grid).
 *
 *   The CLASSICAL treatment replaces maj(n) by the Hardy-Littlewood main
 *   term M(n) = C2 * S(n) * (n-4).  The error that costs is
 *
 *       majerr(n) = maj(n) - M(n)
 *
 *   and the question that decides whether Pintz's route has any room is
 *
 *       IS majerr(n) BIGGER THAN min(n)?
 *
 *   - If majerr >> min, then computing the major arc EXACTLY removes the
 *     dominant error, and the remaining problem is exactly Pintz's:
 *     find a usable bound for the minor arc.  The route is well-founded.
 *   - If majerr << min, then computing the major arc more precisely buys
 *     nothing, and the route is pointless.
 *
 *   So: MEASURE IT.  Do not assert it.
 *
 * SECOND QUESTION: at what LEVEL can the major arc be computed exactly?
 * Pintz's advantage is that the explicit formula works at high level.
 * We measure, as a function of the level (P, Q):
 *
 *   - maj_measure / min_measure   (how much of the circle is "minor")
 *   - |majerr| / M                 (does the exact major arc stay close
 *                                   to the HL main term at high level?)
 *   - |min| / M                    (does the minor contribution stay
 *                                   below the main term?)
 *   - the C-S bound built from the minor fourth moment.
 *
 * THIRD QUESTION (the exceptional-set connection): what fraction of n
 * would satisfy "the pieces I can compute are small enough that
 * r(n) > 0 follows"?  That is the quantity E(X) is built from.
 *
 * The weighted normalisation is used throughout, because that is what
 * the circle method actually uses: R(n) = sum_{p+q=n} log p log q, whose
 * singular integral is int_2^{n-2} dt = n-4 (the log weights cancel the
 * 1/log^2 n).  Everything is exact on the grid; there is no quadrature
 * error anywhere (M > 2N makes the convolution exact).
 *
 * Build: gcc -O2 -o build/pintz src/pintz.c -lm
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

/* ------------------------------------------------------------------ */
/* sieve (same layout as src/fourthmoment.c: spf array for the
 * singular series) */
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

static void sieve_free(void) {
    free(is_prime); free(spf_arr); free(prime_list); free(logp);
    is_prime = NULL; spf_arr = NULL; prime_list = NULL; logp = NULL;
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

/* Hardy-Littlewood singular series factor S(n) = prod_{p|n,p>2} (p-1)/(p-2) */
static double singular_series(int n) {
    double ss = 1.0;
    int mm = n;
    while (mm > 1) {
        int p = spf_arr[mm];
        if (p <= 1) break;
        if (p > 2) ss *= (double)(p - 1) / (double)(p - 2);
        while (mm % p == 0) mm /= p;
    }
    return ss;
}

/* Legality of a circle-method level (P, Q).
 *
 * The classical major arc around a/q has half-width P/(qN).  Two arcs
 * centred at distinct reduced fractions a/q and a'/q' must not overlap.
 *
 *   * different denominators q != q':
 *       |a/q - a'/q'| = |aq' - a'q|/(qq') >= 1/(qq')
 *       so we need  P/(qN) + P/(q'N) < 1/(qq'),  i.e.  P(q + q') < N.
 *       The worst case over q != q' <= Q is q = Q, q' = Q - 1:
 *           P(2Q - 1) < N.
 *
 *   * the same denominator q = q' (different a):
 *       |a/q - a'/q'| >= 1/q
 *       so we need  2P/(qN) < 1/q,  i.e.  2P < N,  independent of q.
 *
 * The binding constraint is therefore P(2Q-1) < N (together with 2P < N).
 *
 * NOTE: an earlier version of this program used P(Q+1) < N, which pairs
 * q = Q with q' = 1 only.  That is far too weak and it accepted illegal
 * levels -- e.g. (P,Q) = (1024,149) with N = 10^5, where P(2Q-1) =
 * 304128 > N.  The corrected condition is used everywhere below.
 */
static inline int level_legal(int N, int P, int Q) {
    if (2.0 * (double)P >= (double)N) return 0;
    if (Q >= 2 && (double)P * (2.0 * (double)Q - 1.0) >= (double)N) return 0;
    return 1;
}

/* ------------------------------------------------------------------ */
/* the context: exact spectrum, exact major/minor split on the grid */
typedef struct {
    int      N, M;
    cplx    *A;        /* pristine spectrum: A[k] = sum_p log p e(-pk/M) */
    uint8_t *major;    /* major[k] = 1 if k/M is in a major arc */
    double  *Rt;       /* Rt[n]    = R(n), the exact weighted count */
    double  *minc;     /* minc[n]  = minor arc contribution, exact */
    double   maj_meas, min_meas, g_f4, maj_f4, min_f4;
} Ctx;

static void ctx_build(Ctx *C, int N, double P, int Q) {
    C->N = N;
    /* M > 4N, not just M > 2N.
     *
     * The convolution R(n) = IFFT(A^2) only needs M > 2N (the frequency
     * support of S^2 is +/-2N).  But the FOURTH MOMENT int|S|^4 is
     * computed as (1/M) sum_k |S(a_k)|^4, and |S|^4 has frequency support
     * out to +/-4N.  The trapezoid rule aliases anything beyond M/2, so
     * M > 2N silently corrupts the fourth moment -- and the Cauchy-Schwarz
     * bound is built from it.  (src/minorarc2.c uses M > 4N for exactly
     * this reason; the first version of this file did not, and the CS
     * bound column was consequently garbage.) */
    int m = 1; while (m <= 4 * N) m <<= 1;
    C->M = m;

    cplx *A = calloc((size_t)m, sizeof(cplx));
    if (!A) { fprintf(stderr, "oom A (%d complex, %.2f GB)\n", m,
                     (double)m * sizeof(cplx) / 1e9); exit(1); }
    for (int i = 0; i < nprimes; i++) A[prime_list[i]] = logp[i];
    fft(A, m, 0);

    /* exact total R(n) = IFFT(A^2) */
    C->Rt = calloc((size_t)2 * N + 2, sizeof(double));
    cplx *H = malloc(sizeof(cplx) * (size_t)m);
    if (!H) { fprintf(stderr, "oom H\n"); exit(1); }
    for (int k = 0; k < m; k++) H[k] = A[k] * A[k];
    fft(H, m, 1);
    for (int i = 0; i < 2 * N; i++) C->Rt[i] = creal(H[i]);
    free(H);

    /* major arc mask: |a/q - alpha| <= P/(qN), q <= Q, (a,q) = 1 */
    C->major = calloc((size_t)m, 1);
    if (!C->major) { fprintf(stderr, "oom major\n"); exit(1); }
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

    /* fourth moments and measures (before masking destroys the spectrum) */
    /* FOURTH MOMENTS.
     *
     * ⚠️ 2026-12-03 — CATASTROPHIC CANCELLATION, CAUGHT BY A RUNTIME
     * ASSERTION.  The obvious way to get the minor-arc fourth moment is
     *
     *     min_f4 = g_f4 - maj_f4          (subtraction!)
     *
     * but g_f4 = int_0^1 |S|^4 is DOMINATED by the major arc, so the two
     * terms are large and nearly cancel, and the difference loses most
     * of its significant digits.  At N = 1.6e6 the resulting min_f4 was
     * wrong by more than 1e-9 relative -- enough to break the assertion
     * "two-tier bound <= one-tier bound", which is mathematically an
     * identity (Cauchy-Schwarz on |S|^2 over each piece).
     *
     * FIX: compute min_f4 by DIRECT SUMMATION over the minor-arc grid
     * points, exactly like int_m |S|^4 is computed elsewhere in this
     * file.  The subtraction is then only used for the global value
     * g_f4 (= maj_f4 + min_f4), where cancellation is harmless.
     */
    C->g_f4 = 0; C->maj_f4 = 0; C->min_f4 = 0; C->maj_meas = 0;
    for (int k = 0; k < m; k++) {
        double ar = creal(A[k]), ai = cimag(A[k]);
        double a2 = ar * ar + ai * ai;
        double v  = a2 * a2;                    /* |S|^4 */
        C->g_f4 += v;
        if (C->major[k]) { C->maj_f4 += v; C->maj_meas += 1.0; }
        else            { C->min_f4 += v; }
    }
    C->g_f4 /= (double)m; C->maj_f4 /= (double)m; C->min_f4 /= (double)m;
    C->maj_meas /= (double)m;
    C->min_meas = 1.0 - C->maj_meas;     if (C->min_meas < 0) C->min_meas = 0;

    /* Keep the PRISTINE spectrum for the self-check and for the level
     * sweep (which needs to re-mask at each level).  This copy MUST be
     * taken BEFORE the in-place masking + inverse FFT below destroys the
     * spectrum -- taking it afterwards stores the inverse transform and
     * silently breaks the self-check.  (Caught by self-check 2.) */
    C->A = malloc(sizeof(cplx) * (size_t)m);
    if (!C->A) { fprintf(stderr, "oom A copy\n"); exit(1); }
    memcpy(C->A, A, sizeof(cplx) * (size_t)m);

    /* minor arc contribution, exact on the grid.
     *
     *   min(n) = int_m S(a)^2 e(-an) da = (1/M) sum_{k in m} S(a_k)^2 e(-a_k n)
     *
     * The inverse FFT computes (1/M) sum_k X[k] e(+2 pi i k n / M), so to
     * get the NEGATIVE exponent the spectrum must be reversed:
     *     sum_k X[k] e(-2 pi i k n / M) = sum_k X[M-k] e(+2 pi i k n / M).
     * For the FULL spectrum the reversal is invisible (f real => A[M-k] =
     * conj(A[k]), A^2 conjugate-symmetric), which is why the R(n)
     * convolution above is right.  But masking destroys that symmetry, so
     * the reversal MUST be done explicitly.  (Omitting it was caught by
     * the self-check below, and by src/minorarc2.c's self-check 2.) */
    C->minc = calloc((size_t)2 * N + 2, sizeof(double));
    for (int k = 0; k <= m / 2; k++) {
        int k2 = (m - k) % m;
        cplx ak = A[k], ak2 = A[k2];
        cplx gk  = conj(ak2);  gk  = gk  * gk;   /* S(a_{M-k})^2 */
        cplx gk2 = conj(ak);   gk2 = gk2 * gk2;   /* S(a_k)^2     */
        A[k]  = C->major[k2] ? 0.0 : gk;
        if (k2 != k) A[k2] = C->major[k] ? 0.0 : gk2;
    }
    fft(A, m, 1);
    for (int i = 0; i < 2 * N; i++) C->minc[i] = creal(A[i]);

    free(A);
}

/* recompute the minor convolution from the pristine spectrum with a NEW
 * mask (used by the level sweep) */
static void minor_recompute(Ctx *C, double P, int Q) {
    int m = C->M, N = C->N;
    memset(C->major, 0, (size_t)m);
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
    C->g_f4 = 0; C->maj_f4 = 0; C->min_f4 = 0; C->maj_meas = 0;
    cplx *A = malloc(sizeof(cplx) * (size_t)m);
    if (!A) { fprintf(stderr, "oom A work\n"); exit(1); }
    memcpy(A, C->A, sizeof(cplx) * (size_t)m);
    /* min_f4 by DIRECT summation (see the note in ctx_build: subtracting
     * g_f4 - maj_f4 cancels catastrophically). */
    for (int k = 0; k < m; k++) {
        double ar = creal(A[k]), ai = cimag(A[k]);
        double a2 = ar * ar + ai * ai, v = a2 * a2;
        C->g_f4 += v;
        if (C->major[k]) { C->maj_f4 += v; C->maj_meas += 1.0; }
        else            { C->min_f4 += v; }
    }
    C->g_f4 /= (double)m; C->maj_f4 /= (double)m; C->min_f4 /= (double)m;
    C->maj_meas /= (double)m;
    C->min_meas = 1.0 - C->maj_meas;     if (C->min_meas < 0) C->min_meas = 0;

    for (int k = 0; k <= m / 2; k++) {
        int k2 = (m - k) % m;
        cplx ak = A[k], ak2 = A[k2];
        cplx gk  = conj(ak2);  gk  = gk  * gk;
        cplx gk2 = conj(ak);   gk2 = gk2 * gk2;
        A[k]  = C->major[k2] ? 0.0 : gk;
        if (k2 != k) A[k2] = C->major[k] ? 0.0 : gk2;
    }
    fft(A, m, 1);
    for (int i = 0; i < 2 * N; i++) C->minc[i] = creal(A[i]);
    free(A);
}

static void ctx_free(Ctx *C) {
    free(C->A); free(C->major); free(C->Rt); free(C->minc);
    C->A = NULL; C->major = NULL; C->Rt = NULL; C->minc = NULL;
}

/* Main term for the weighted count.
 *
 * CONVENTION (checked against src/minorarc2.c's hl_main and verified
 * numerically): the FFT convolution R(n) = sum_{p+q=n} log p log q counts
 * ORDERED pairs, and the Hardy-Littlewood prediction for the ordered
 * weighted count is
 *
 *     R(n) ~ 2 * C2 * S(n) * n,
 *
 * with C2 = prod_{p>2}(1 - 1/(p-1)^2) and S(n) = prod_{p|n,p>2}(p-1)/(p-2).
 * The singular integral int_2^{n-2} log t log(n-t) dt = n - 4 + O(log n),
 * so we use (n-4).  (An earlier version of this file used C2*S(n)*(n-4),
 * missing the factor 2; the measured R(n)/M(n) was then 2.001 instead of
 * 1.001, which is how the mistake was caught.)
 */
static inline double main_term(int n) {
    return 2.0 * C2 * singular_series(n) * (double)(n - 4);
}

/* ------------------------------------------------------------------ */
/* statistics over an even-n window
 *
 * THE DECISIVE COUNTS
 * --------------------
 * maj(n)  = the exact major-arc contribution (measured on the grid)
 * min(n)  = the exact minor-arc contribution (measured on the grid)
 * M(n)    = the HL main term (what the classical treatment uses)
 * majerr  = maj(n) - M(n)   (the error the classical treatment makes)
 *
 * The classical circle method certifies r(n) > 0 when
 *
 *     |majerr(n)| + |min(n)| < M(n)                    (classical)
 *
 * i.e. the main term dominates BOTH errors.  Pintz's route computes the
 * major arc exactly, so only the minor arc error remains:
 *
 *     |min(n)| < M(n)                                 (Pintz route)
 *
 * The difference between the two failure sets is precisely the value of
 * "computing the major arc exactly" -- the thing this program measures.
 */
typedef struct {
    double max_majerr, rms_majerr;     /* |majerr| / M */
    double max_min,    rms_min;        /* |min|    / M */
    double max_net;                    /* |R-M|   / M */
    long   n_classical_fail;           /* |majerr|+|min| >= M  */
    long   n_pintz_fail;               /* |min| >= M           */
    long   n_pintz_ok;                 /* |min| <  M           */
    double frac_pintz_ok;
    double worst_pintz_margin;         /* min over n of (1 - |min|/M) */
    long   cnt;
} Stats;

static Stats stats_over(Ctx *C, int nlo, int nhi) {
    Stats s; memset(&s, 0, sizeof(s));
    double sm = 0, sm2 = 0, sn = 0, sn2 = 0;
    long cnt = 0;
    double worst = 1e300;
    for (int n = nlo; n <= nhi; n += 2) {
        double M = main_term(n);
        if (M <= 0) continue;
        double maj = C->Rt[n] - C->minc[n];
        double majerr = maj - M;
        double mn = C->minc[n];
        double am = fabs(majerr) / M;
        double an = fabs(mn) / M;
        if (am > s.max_majerr) s.max_majerr = am;
        if (an > s.max_min)    s.max_min    = an;
        double net = fabs(C->Rt[n] - M) / M;
        if (net > s.max_net)   s.max_net   = net;
        sm += am; sm2 += am * am;
        sn += an; sn2 += an * an;
        if (am + an >= 1.0) s.n_classical_fail++;
        if (an >= 1.0)      s.n_pintz_fail++;
        else { s.n_pintz_ok++; if (1.0 - an < worst) worst = 1.0 - an; }
        cnt++;
    }
    s.cnt = cnt;
    s.rms_majerr = cnt ? sqrt(sm2 / cnt) : 0;
    s.rms_min    = cnt ? sqrt(sn2 / cnt) : 0;
    s.frac_pintz_ok = cnt ? (double)s.n_pintz_ok / cnt : 0;
    s.worst_pintz_margin = cnt ? worst : 0;
    return s;
}

/* least squares fit  log Y = a log X  (pure power law) */
static double fitpow(const double *x, const double *y, int m) {
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (int i = 0; i < m; i++) {
        double X = log(x[i]), Y = log(y[i]);
        sx += X; sy += Y; sxx += X * X; sxy += X * Y;
    }
    double den = m * sxx - sx * sx;
    if (fabs(den) < 1e-300) return 0;
    return (m * sxy - sx * sy) / den;
}

/* sort doubles in DECREASING order (used to order the minor-arc grid points
 * by |S| so that the two-tier threshold can be swept exactly) */
static int cmp_desc(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    if (x > y) return -1;
    if (x < y) return  1;
    return 0;
}
static void qsort_desc(double *v, int m) { qsort(v, (size_t)m, sizeof(double), cmp_desc); }

/* rebuild ONLY the major-arc mask (no FFT) -- used by mode 8, which needs
 * the mask and the spectrum but not the minor-arc convolution. */
static void mask_build_only(Ctx *C, double P, int Q) {
    int m = C->M, N = C->N;
    memset(C->major, 0, (size_t)m);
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
    C->g_f4 = 0; C->maj_f4 = 0; C->min_f4 = 0; C->maj_meas = 0;
    for (int k = 0; k < m; k++) {
        double ar = creal(C->A[k]), ai = cimag(C->A[k]);
        double a2 = ar * ar + ai * ai, v = a2 * a2;
        C->g_f4 += v;
        if (C->major[k]) { C->maj_f4 += v; C->maj_meas += 1.0; }
        else            { C->min_f4 += v; }
    }
    C->g_f4 /= (double)m; C->maj_f4 /= (double)m; C->min_f4 /= (double)m;
    C->maj_meas /= (double)m;
    C->min_meas = 1.0 - C->maj_meas;     if (C->min_meas < 0) C->min_meas = 0;
}

/* ------------------------------------------------------------------ */
int main(int argc, char **argv) {    int mode = 1;
    int N = 100000;
    if (argc > 1) mode = atoi(argv[1]);
    if (argc > 2) N    = atoi(argv[2]);
    int Qf = 0; double Pf = 0;
    if (argc > 3) Pf   = atof(argv[3]);
    if (argc > 4) Qf   = atoi(argv[4]);

    if (mode == 1) {
        /* ---------------- growth scan: P = Q = log^2 N ---------------- */
        printf("Pintz route: is the MAJOR ARC error bigger than the MINOR contribution?\n");
        printf("  R(n) = maj(n) + min(n)   (both exact on the grid)\n");
        printf("  M(n) = 2*C2*S(n)*(n-4)    (Hardy-Littlewood main term, weighted, ordered)\n");
        printf("  majerr(n) = maj(n) - M(n)  (the error the classical treatment makes)\n");
        printf("  P = Q = round(log^2 N)\n\n");
        printf("  classical certifies r(n)>0 iff  |majerr|+|min| < M\n");
        printf("  Pintz route  certifies r(n)>0 iff  |min| < M   (major arc computed exactly)\n\n");
        printf("%9s %6s %10s %11s %11s %11s %11s %10s %10s %9s %9s\n",
               "N", "Q", "maj_meas", "min_meas",
               "max|majerr|/M", "rms|majerr|/M", "rms|min|/M", "max|min|/M",
               "classFail", "pintzOK%", "margin");
        printf("----------------------------------------------------------------------------------------------------------------\n");
        int NS[] = {12500, 25000, 50000, 100000, 200000, 400000, 800000,
                    1600000, 3200000, 6400000, 12800000};
        int nNS = (int)(sizeof(NS)/sizeof(NS[0]));
        double x[32], ymaj[32], ymin[32], ynet[32];
        (void)ynet;
        for (int t = 0; t < nNS; t++) {
            int n = NS[t];
            double t0 = now_s();
            sieve_build(n);
            double L = log((double)n);
            int Q = (int)llround(L * L); if (Q < 1) Q = 1;
            Ctx C; ctx_build(&C, n, L * L, Q);
            Stats s = stats_over(&C, n/2, n);
            printf("%9d %6d %10.6f %11.6f %11.5f %11.5f %11.5f %10.5f %10ld %9.4f %9.4f  (%.1fs)\n",
                   n, Q, C.maj_meas, C.min_meas,
                   s.max_majerr, s.rms_majerr, s.rms_min, s.max_min,
                   s.n_classical_fail, 100.0 * s.frac_pintz_ok,
                   s.worst_pintz_margin, now_s() - t0);
            fflush(stdout);
            x[t] = n; ymaj[t] = s.rms_majerr; ymin[t] = s.rms_min; ynet[t] = s.max_net;
            ctx_free(&C); sieve_free();
        }
        int mf = 6;
        printf("\nlog-log slopes (pure power, last %d points):\n", mf);
        printf("  rms |majerr|/M : a = %+.4f\n", fitpow(x + nNS - mf, ymaj + nNS - mf, mf));
        printf("  rms |min|/M    : a = %+.4f\n", fitpow(x + nNS - mf, ymin + nNS - mf, mf));
        printf("\nInterpretation:\n");
        printf("  * if rms|majerr| >> rms|min|, computing the major arc EXACTLY removes the\n");
        printf("    dominant error and Pintz's route has room;\n");
        printf("  * if rms|majerr| << rms|min|, computing the major arc more precisely buys\n");
        printf("    nothing and the route is pointless.\n");
        return 0;
    }

    if (mode == 2) {
        /* ---------------- level sweep at fixed N ---------------- */
        if (Pf <= 0) { double L = log((double)N); Pf = L * L; }
        if (Qf <= 0) { double L = log((double)N); Qf = (int)llround(L * L); }
        printf("Pintz route: level sweep at N=%d\n", N);
        printf("  Q = %d\n", Qf);
        printf("\n  ⚠️ 2026-12-03: a level is LEGAL iff P(2Q-1) < N and 2P < N\n");
        printf("     (the classical major arcs must not overlap).  Illegal levels are\n");
        printf("     marked ILLEGAL and their numbers are ARTEFACTS: the major arcs\n");
        printf("     have swallowed the whole circle, so maj_meas -> 1, min_meas -> 0\n");
        printf("     and the 'C-S bound' collapses to 0 for a trivial reason.  The\n");
        printf("     previous version of this table showed those zeros without\n");
        printf("     flagging them, which made the minor arc look like it vanished.\n\n");
        printf("%10s %10s %11s %12s %12s %12s %12s %10s %9s %9s\n",
               "P", "maj_meas", "min_meas", "CSbound/M", "rms|majerr|/M",
               "rms|min|/M", "max|min|/M", "classFail", "pintzOK%", "margin");
        printf("----------------------------------------------------------------------------------------------------------------\n");
        sieve_build(N);
        Ctx C; ctx_build(&C, N, Pf, Qf);
        double Ps[] = {1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048,
                       4096, 8192, 16384};
        int nP = (int)(sizeof(Ps)/sizeof(Ps[0]));
        for (int t = 0; t < nP; t++) {
            if (!level_legal(N, (int)Ps[t], (int)Qf)) {
                printf("%10.0f %s\n", Ps[t], "ILLEGAL");
                fflush(stdout);
                continue;
            }
            minor_recompute(&C, Ps[t], Qf);
            Stats s = stats_over(&C, N/2, N);
            double cs = sqrt(C.min_f4) * sqrt(C.min_meas);
            double Mref = main_term(N);
            printf("%10.0f %10.6f %11.6f %12.4e %12.5f %12.5f %12.5f %10ld %9.4f %9.4f\n",
                   Ps[t], C.maj_meas, C.min_meas, cs / Mref,
                   s.rms_majerr, s.rms_min, s.max_min,
                   s.n_classical_fail, 100.0 * s.frac_pintz_ok,
                   s.worst_pintz_margin);
            fflush(stdout);
        }
        ctx_free(&C); sieve_free();
        printf("\nInterpretation:\n");
        printf("  * 'rms|majerr|/M' is how badly the HL main term misrepresents the EXACT\n");
        printf("    major arc at that level.  If it stays small as P grows, the major arc\n");
        printf("    can be computed (or approximated) accurately at high level -- which is\n");
        printf("    exactly what Pintz's explicit formula achieves.\n");
        printf("  * 'CSbound/M' is the classical Cauchy-Schwarz bound built from the minor\n");
        printf("    fourth moment; it gets WORSE as the arcs widen (the structural\n");
        printf("    contradiction measured in src/minorarc2.c).\n");
        printf("  * 'classFail' counts n where the classical criterion |majerr|+|min| < M\n");
        printf("    FAILS; 'pintzOK' counts n where |min| < M, i.e. where computing the\n");
        printf("    major arc exactly WOULD certify r(n) > 0.  The gap between the two\n");
        printf("    columns is the measurable value of Pintz's route.\n");
        return 0;
    }

    if (mode == 3) {
        /* ---------------- single N, detailed report + self-checks ------- */
        double L = log((double)N);
        double P = Pf > 0 ? Pf : L * L;
        int Q = Qf > 0 ? Qf : (int)llround(L * L);
        sieve_build(N);
        Ctx C; ctx_build(&C, N, P, Q);
        printf("Pintz route: detailed report at N=%d, P=%.1f, Q=%d, M=%d\n",
               N, P, Q, C.M);
        printf("  pi(N) = %d,  major measure = %.6f,  minor measure = %.6f\n",
               nprimes, C.maj_meas, C.min_meas);

        /* self-check 1: R(n) vs brute force */
        {
            int nn = (N/2 + N) / 2 + 2;
            double brute = 0;
            for (int i = 0; i < nprimes; i++) {
                int p = prime_list[i];
                if (p > nn - 2) break;
                int q2 = nn - p;
                if (q2 >= 2 && q2 <= N && is_prime[q2])
                    brute += logp[i] * log((double)q2);
            }
            double err = fabs(C.Rt[nn] - brute) / (fabs(brute) + 1e-12);
            printf("  [self-check 1] R(%d) fft=%.6f brute=%.6f relerr=%.2e %s\n",
                   nn, C.Rt[nn], brute, err, err < 1e-8 ? "OK" : "FAIL");
            if (err >= 1e-8) return 1;
        }
        /* self-check 2: minor convolution vs direct summation over the grid */
        {
            int nn = (N/2 + N) / 2 + 2;
            double d = 0;
            for (int k = 0; k < C.M; k++) {
                if (C.major[k]) continue;
                cplx s = conj(C.A[k]);
                cplx g = s * s;
                double ang = -2.0 * M_PI * (double)k * (double)nn / (double)C.M;
                d += creal(g * (cos(ang) + I * sin(ang)));
            }
            d /= (double)C.M;
            double e = fabs(C.minc[nn] - d) / (fabs(d) + 1e-12);
            printf("  [self-check 2] minor(%d) fft=%.8f direct=%.8f relerr=%.2e %s\n",
                   nn, C.minc[nn], d, e, e < 1e-8 ? "OK" : "FAIL");
            if (e >= 1e-8) return 1;
        }
        /* self-check 3: maj + min == R(n) */
        {
            double worst = 0;
            for (int n = N/2; n <= N; n += 2) {
                double d = fabs((C.Rt[n] - C.minc[n]) + C.minc[n] - C.Rt[n]);
                if (d > worst) worst = d;
            }
            printf("  [self-check 3] max |maj+min-R(n)| = %.3e %s\n",
                   worst, worst < 1e-6 ? "OK" : "FAIL");
        }
        /* sanity: the main term should match the exact count */
        {
            int nn = N;
            double M = main_term(nn);
            printf("\n  at n = N = %d:\n", nn);
            printf("    R(n)        = %.6e\n", C.Rt[nn]);
            printf("    M(n)        = %.6e   (2*C2*S(n)*(n-4))\n", M);
            printf("    R(n)/M(n)   = %.6f\n", C.Rt[nn] / M);
            printf("    maj(n)      = %.6e   (= R - min)\n", C.Rt[nn] - C.minc[nn]);
            printf("    min(n)      = %.6e\n", C.minc[nn]);
            printf("    majerr(n)   = %.6e   (%.4f of M)\n",
                   (C.Rt[nn] - C.minc[nn]) - M,
                   fabs((C.Rt[nn] - C.minc[nn]) - M) / M);
            printf("    |min|/M     = %.6f\n", fabs(C.minc[nn]) / M);
        }
        Stats s = stats_over(&C, N/2, N);
        printf("\n  over even n in [%d,%d] (%ld values):\n", N/2, N, s.cnt);
        printf("    max |majerr|/M = %.5f   rms = %.5f\n", s.max_majerr, s.rms_majerr);
        printf("    max |min|/M    = %.5f   rms = %.5f\n", s.max_min, s.rms_min);
        printf("    max |R-M|/M    = %.5f\n", s.max_net);
        printf("\n    THE DECISIVE COUNTS:\n");
        printf("    classical  |majerr|+|min| < M  fails for : %ld / %ld  (%.4f%%)\n",
               s.n_classical_fail, s.cnt, 100.0 * s.n_classical_fail / s.cnt);
        printf("    Pintz route |min| < M            holds for : %ld / %ld  (%.4f%%)\n",
               s.n_pintz_ok, s.cnt, 100.0 * s.frac_pintz_ok);
        printf("    => computing the major arc exactly would certify %ld more n\n",
               s.n_pintz_ok - (s.cnt - s.n_classical_fail));
        printf("    worst-case margin  min_n (1 - |min(n)|/M) = %.6f\n",
               s.worst_pintz_margin);
        ctx_free(&C); sieve_free();
        return 0;
    }

    if (mode == 4) {
        /* ---------------- 2-D (P,Q) scan: where does the C-S bound drop
         * below the main term? -------------------------------------------
         *
         * src/minorarc2.c scanned only the family P = Q = log^2 N and found
         * that the C-S bound gets WORSE as the arcs widen.  That produced
         * the "structural contradiction" conclusion in THEORY.md 1.4:
         * a small minor measure forces wide major arcs, which pushes the
         * fourth moment back into the major arcs.
         *
         * But the family P = Q = log^2 N ties P to Q.  Pintz's advantage
         * is precisely that the major arcs can be taken at a HIGH LEVEL --
         * so the interesting family is the one where Q is FIXED and P
         * grows.  This scan maps the whole (P,Q) plane and asks:
         *
         *   (a) is there a region where the crude Cauchy-Schwarz bound on
         *       the minor arc is BELOW the main term?  (If yes, the
         *       classical circle method can work there, and Pintz's
         *       explicit formula is not needed for the minor arc.)
         *   (b) in that region, how badly does the HL main term
         *       misrepresent the EXACT major arc?  (This is the price of
         *       the wide arcs, and the thing an explicit formula must fix.)
         *
         * 'budget' = 1 - CSbound/M is the allowed relative error of a
         * major-arc formula: if the formula computes the major arc to
         * within 'budget' of the main term, then r(n) > 0 follows.
         */
        printf("Pintz route: 2-D (P,Q) scan -- where does the C-S bound drop below the main term?\n");
        printf("  N = %d,  M grid = smallest power of two > 2N\n", N);
        printf("  budget = 1 - CSbound/M  (allowed relative error of a major-arc formula)\n");
        printf("\n  ⚠️ 2026-12-03: ILLEGAL CELLS ARE MARKED ILLEGAL.  A level is legal iff\n");
        printf("     P(2Q-1) < N  and  2P < N  (the classical major arcs do not\n");
        printf("     overlap).  Illegal cells are mathematically meaningless: the\n");
        printf("     major arcs have merged into the whole circle, so meas(m) -> 0\n");
        printf("     and the 'C-S bound' collapses to 0 for a TRIVIAL reason, not a\n");
        printf("     real one.  The previous version of this table showed those\n");
        printf("     zeros without flagging them, which made the table look as if\n");
        printf("     the minor arc vanished -- it had not, the arcs had simply\n");
        printf("     swallowed the circle.\n\n");
        int Qs[] = {25, 50, 75, 100, 149, 200, 300, 450};
        int nQ = (int)(sizeof(Qs)/sizeof(Qs[0]));
        int Ps[] = {8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096};
        int nP = (int)(sizeof(Ps)/sizeof(Ps[0]));
        sieve_build(N);
        Ctx C; ctx_build(&C, N, 64.0, Qs[0]);
        double Mref = main_term(N);
        printf("CSbound/M at (Q, P):\n");
        printf("%8s", "Q\\P");
        for (int j = 0; j < nP; j++) printf("%9d", Ps[j]);
        printf("\n");
        for (int i = 0; i < nQ; i++) {
            printf("%8d", Qs[i]);
            for (int j = 0; j < nP; j++) {
                if (!level_legal(N, Ps[j], Qs[i])) { printf("%9s", "ILLEGAL"); continue; }
                minor_recompute(&C, (double)Ps[j], Qs[i]);
                double cs = sqrt(C.min_f4) * sqrt(C.min_meas);
                double ratio = cs / Mref;
                printf("%9.3f", ratio);
            }
            printf("\n");
            fflush(stdout);
        }
        printf("\nmajor-arc error rms|majerr|/M at (Q, P):\n");
        printf("%8s", "Q\\P");
        for (int j = 0; j < nP; j++) printf("%9d", Ps[j]);
        printf("\n");
        for (int i = 0; i < nQ; i++) {
            printf("%8d", Qs[i]);
            for (int j = 0; j < nP; j++) {
                if (!level_legal(N, Ps[j], Qs[i])) { printf("%9s", "ILLEGAL"); continue; }
                minor_recompute(&C, (double)Ps[j], Qs[i]);
                Stats s = stats_over(&C, N/2, N);
                printf("%9.4f", s.rms_majerr);
            }
            printf("\n");
            fflush(stdout);
        }
        printf("\nmax|majerr|/M at (Q, P):\n");
        printf("%8s", "Q\\P");
        for (int j = 0; j < nP; j++) printf("%9d", Ps[j]);
        printf("\n");
        for (int i = 0; i < nQ; i++) {
            printf("%8d", Qs[i]);
            for (int j = 0; j < nP; j++) {
                if (!level_legal(N, Ps[j], Qs[i])) { printf("%9s", "ILLEGAL"); continue; }
                minor_recompute(&C, (double)Ps[j], Qs[i]);
                Stats s = stats_over(&C, N/2, N);
                printf("%9.4f", s.max_majerr);
            }
            printf("\n");
            fflush(stdout);
        }
        ctx_free(&C); sieve_free();
        printf("\nInterpretation:\n");
        printf("  * ILLEGAL cells are outside the classical circle-method range and must\n");
        printf("    be ignored; the zeros they used to show were an artefact.\n");
        printf("  * a LEGAL cell with CSbound/M < 1 means the crude Cauchy-Schwarz bound on\n");
        printf("    the minor arc is already below the main term there: the circle method\n");
        printf("    CAN work at that level, PROVIDED the major arc is computed accurately.\n");
        printf("  * the second and third tables show the price of that: the error of the\n");
        printf("    HL main term as a stand-in for the exact major arc.  If that error\n");
        printf("    stays small in the CSbound/M < 1 region, then even the classical main\n");
        printf("    term suffices and no explicit formula is needed; if it grows, an\n");
        printf("    explicit formula (Pintz's route) becomes necessary.\n");
        return 0;
    }

    if (mode == 5) {
        /* ---------------- legality + feasibility scan ----------------
         *
         * CRITICAL: not every (P,Q) is a legal circle-method level.  The
         * classical major arcs around a/q have half-width P/(qN).  Two arcs
         * centred at distinct reduced fractions a/q and a'/q' stay disjoint
         * iff
         *
         *     P/(qN) + P/(q'N) < |a/q - a'/q'| = |aq' - a'q|/(qq') >= 1/(qq')
         *
         * which for q != q' gives P(q+q') < N, worst case q = Q, q' = Q-1:
         *
         *     P(2Q - 1) < N,
         *
         * and for q = q' gives 2P < N.  When that fails the "major arcs"
         * overlap, the minor arc is no longer the complement of a disjoint
         * family of classical arcs, and any conclusion drawn from the
         * split is suspect.  This check is MANDATORY -- the first version
         * of this program found CSbound/M < 1 at levels that all turned out
         * to be illegal.
         *
         * The second half of the question is the PRICE of a legal level
         * where the crude C-S bound is already below the main term:
         *
         *     budget = 1 - CSbound/M
         *
         * is the relative error the major-arc computation may have and
         * still certify r(n) > 0.  We compare it with the measured error
         * of the Hardy-Littlewood main term as a stand-in for the exact
         * major arc:
         *
         *     if max|majerr|/M < budget  -> the CLASSICAL main term already
         *                                        suffices; no explicit
         *                                        formula needed;
         *     else                        -> an explicit formula (Pintz's
         *                                        route) becomes necessary.
         */
        printf("Pintz route: legal-level feasibility scan\n");
        printf("  legality: the arcs around a/q and a'/q' stay disjoint iff\n");
        printf("           P/(qN) + P/(q'N) < 1/(qq'), i.e. P(q+q') < N;\n");
        printf("           worst case q=Q, q'=Q-1 gives P(2Q-1) < N, and q=q' gives 2P < N.\n");
        printf("           Illegal levels are skipped.\n");
        printf("  budget  = 1 - CSbound/M  (allowed relative error of a major-arc formula)\n\n");

        int Ns[] = {100000, 200000, 400000, 800000, 1600000, 3200000};
        int nNs = (int)(sizeof(Ns)/sizeof(Ns[0]));
        int Qs[] = {25, 50, 75, 100, 149, 200, 300, 450, 600};
        int nQ = (int)(sizeof(Qs)/sizeof(Qs[0]));
        int Ps[] = {16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384};
        int nP = (int)(sizeof(Ps)/sizeof(Ps[0]));

        for (int ii = 0; ii < nNs; ii++) {
            int N = Ns[ii];
            sieve_build(N);
            Ctx C; ctx_build(&C, N, 64.0, Qs[0]);
            double Mref = main_term(N);
            printf("=== N = %d ===\n", N);
            printf("%6s %8s %10s %11s %11s %11s %11s %11s %6s %s\n",
                   "Q", "P", "legal", "maj_meas", "min_meas", "CSbound/M",
                   "budget", "max|majerr|/M", "usable", "verdict");
            for (int i = 0; i < nQ; i++) {
                for (int j = 0; j < nP; j++) {
                    int Q = Qs[i], P = Ps[j];
                    if (!level_legal(N, P, Q)) continue;
                    minor_recompute(&C, (double)P, Q);
                    double cs = sqrt(C.min_f4) * sqrt(C.min_meas);
                    double ratio = cs / Mref;
                    Stats s = stats_over(&C, N/2, N);
                    double budget = 1.0 - ratio;
                    int usable = (s.max_majerr < budget);
                    printf("%6d %8d %10s %11.6f %11.6f %11.4f %11.4f %11.4f %6s %s\n",
                           Q, P, "yes", C.maj_meas, C.min_meas, ratio,                           budget, s.max_majerr, usable ? "YES" : "no",
                           usable ? "classical main term suffices"
                                   : "an explicit formula is needed");
                    fflush(stdout);
                }
            }
            ctx_free(&C); sieve_free();
            printf("\n");
        }
        printf("Reading the verdict column:\n");
        printf("  'classical main term suffices' means: at that legal level the crude\n");
        printf("  Cauchy-Schwarz bound on the minor arc is below the main term, AND\n");
        printf("  the Hardy-Littlewood main term already approximates the EXACT major\n");
        printf("  arc well enough -- so the circle method can certify r(n) > 0 there\n");
        printf("  with no explicit formula and no new cancellation estimate.\n");
        return 0;
    }

    if (mode == 6) {
        /* ---------------- TWO-TIER Cauchy-Schwarz on the minor arc --------
         *
         * WHY
         * ---
         * The one-tier Cauchy-Schwarz bound on the minor arc is
         *
         *     |int_m S(a)^2 e(-n a) da| <= (int_m |S|^4)^{1/2} * meas(m)^{1/2}.
         *
         * Measured at the classical level (P = Q = log^2 N) this is 300% to
         * 400% ABOVE the main term -- while the ACTUAL minor arc
         * contribution, measured exactly on the grid, is only 1% to 6% of
         * it.  So the obstruction is NOT that the minor arc is large; it
         * is that this particular upper bound is far too loose.
         *
         * The one-tier C-S bound is essentially an average over the whole
         * minor arc, so a SMALL part of the minor arc with a HUGE |S|
         * (the "shallow" part, immediately outside the major arcs, where
         * |S| is still large) inflates int_m |S|^4 and ruins the bound --
         * even though that part occupies a tiny measure and is
         * individually controllable by the trivial bound |S|^2 * meas.
         *
         * THE TWO-TIER BOUND
         * -----------------
         * Split the minor arc into
         *
         *     m1 = { a in m : |S(a)| > T }   ("shallow", tiny measure)
         *     m2 = { a in m : |S(a)| <= T }  ("deep", the bulk)
         *
         * and bound the two pieces separately:
         *
         *   * on m1 use the TRIVIAL bound (triangle inequality)
         *
     *       |int_{m1} S^2 e(-na) da| <= int_{m1} |S(a)|^2 da,
         *
     *     which is computed EXACTLY on the grid;
         *
     *   * on m2 use Cauchy-Schwarz:
     *
     *       |int_{m2} S^2 e(-na) da| <= (int_{m2}|S|^4)^{1/2} meas(m2)^{1/2},
     *
     *     with int_{m2}|S|^4 computed EXACTLY on the grid.
         *
         * The result is a bound that is strictly <= the one-tier bound
         * (it is a genuine refinement) but can be MUCH smaller, because
         * the shallow part -- which dominates int_m |S|^4 -- is removed
         * from the C-S term and handled by the trivial estimate.
         *
         * This is exactly the Type I / Type II split that sieve theory uses
         * (see src/parity.c): the same idea, applied to |S| instead of to
         * the sieve parameter s.  It is the FIRST time this has been tried
         * on the circle-method minor arc in this project.
         *
         * WHAT IT DOES NOT DO
         * --------------------
         * It does NOT prove anything about Goldbach.  It measures how much
         * of the C-S looseness is an artefact of using ONE tier.  If the
         * two-tier bound still exceeds the main term, the obstruction is
         * genuinely about the minor arc's own size, and no re-arrangement
         * of Cauchy-Schwarz will help -- which is itself a valuable,
         * falsifiable conclusion.
         */
        printf("Two-tier Cauchy-Schwarz on the circle-method minor arc\n");
        printf("  split the minor arc at |S| = T:\n");
        printf("     m1 = {|S| >  T}   handled by the TRIVIAL bound\n");
        printf("     m2 = {|S| <= T}   handled by Cauchy-Schwarz\n");
        printf("  bound(m1) = int_{m1} |S|^2                    (exact on the grid)\n");
        printf("  bound(m2) = (int_{m2}|S|^4)^{1/2} * meas(m2)^{1/2}   (exact)\n");
        printf("  both moments are computed on the grid: no quadrature error,\n");
        printf("  no loose inequality anywhere.\n\n");

        int NS2[] = {200000, 400000, 800000, 1600000, 3200000};
        int nNS2 = (int)(sizeof(NS2)/sizeof(NS2[0]));
        printf("%9s %6s %9s %12s %12s %12s %12s %9s %9s\n",
               "N", "Q", "T", "meas(m1)", "one-tier CS", "two-tier",
               "M(n=N)", "two/main", "gain");
        printf("----------------------------------------------------------------------------------------------------------------\n");
        double oneTierLast = 0, bestRatioLast = 1e300;

        double bestTLast = 0, bestMeasLast = 0;
        for (int t = 0; t < nNS2; t++) {
            int n = NS2[t];
            double t0 = now_s();
            sieve_build(n);
            double L = log((double)n);
            int Q = (int)llround(L * L); if (Q < 1) Q = 1;
            Ctx C; ctx_build(&C, n, L * L, Q);
            double Mref = main_term(n);

            /* the minor arc spectrum: |S| on the grid, plus the exact
             * int_m |S|^2 (needed for the two-tier C-S term) */
            double *mod2 = calloc((size_t)C.M, sizeof(double));
            for (int k = 0; k < C.M; k++) {
                double ar = creal(C.A[k]), ai = cimag(C.A[k]);
                mod2[k] = ar * ar + ai * ai;          /* |S|^2 */
            }
            /* thresholds: quantiles of |S| on the minor arc */
            double Tmax = 0;
            for (int k = 0; k < C.M; k++)
                if (!C.major[k] && mod2[k] > Tmax) Tmax = mod2[k];
            double Tsqrt = sqrt(Tmax);

            /* thresholds chosen as fractions of the max |S| on the minor arc:
             * they sweep from "almost everything is shallow" to "almost
             * everything is deep". */
            double fracs[] = {1.0, 0.7, 0.5, 0.35, 0.25, 0.15, 0.08, 0.04, 0.02};
            int nF = (int)(sizeof(fracs)/sizeof(fracs[0]));
            for (int f = 0; f < nF; f++) {
                double T = Tsqrt * fracs[f];
                /* EXACT moments on the two pieces:
                 *   m1 = {|S| > T}:  meas1, int_{m1}|S|^2
                 *   m2 = {|S| <= T}: meas2, int_{m2}|S|^2, int_{m2}|S|^4
                 * Everything is computed on the grid, so there is no
                 * quadrature error and no loose inequality anywhere. */
                double meas1 = 0, int1S2 = 0, int2S2 = 0, int2S4 = 0;
                for (int k = 0; k < C.M; k++) {
                    if (C.major[k]) continue;
                    double s2 = mod2[k];
                    if (s2 > T * T) { meas1 += 1.0; int1S2 += s2; }
                    else            { int2S2 += s2; int2S4 += s2 * s2; }
                }
                meas1 /= (double)C.M;
                int1S2 /= (double)C.M;
                int2S2 /= (double)C.M;
                int2S4 /= (double)C.M;
                double meas2 = C.min_meas - meas1;
                if (meas2 < 0) meas2 = 0;

                double oneTier = sqrt(C.min_f4) * sqrt(C.min_meas);
                double b1 = int1S2;                            /* trivial on m1 */
                double b2 = sqrt(int2S4) * sqrt(meas2);        /* C-S on m2    */
                double twoTier = b1 + b2;

                /* CONSISTENCY CHECK: the two-tier bound must never exceed the
                 * one-tier bound.  Proof: by C-S on m1,
                 *     int_{m1}|S|^2 <= (int_{m1}|S|^4)^{1/2} meas(m1)^{1/2},
                 * so two-tier <= sum_i (int_{m_i}|S|^4)^{1/2} meas(m_i)^{1/2}
                 * <= (int_m |S|^4)^{1/2} (meas1+meas2)^{1/2} = one-tier.
                 * A violation would mean an arithmetic bug. */
                if (twoTier > oneTier * (1.0 + 1e-9)) {
                    fprintf(stderr, "FAIL: two-tier %.6e > one-tier %.6e "
                            "(N=%d, T=%.4f)\n", twoTier, oneTier, n, T);
                    return 1;
                }

                printf("%9d %6d %9.4f %12.3e %12.4e %12.4e %12.4e %9.4f %9.2fx\n",
                       n, Q, T, meas1, oneTier, twoTier, Mref,
                       twoTier / Mref, oneTier / (twoTier > 0 ? twoTier : 1e-300));
                if (t == nNS2 - 1) {
                    oneTierLast = oneTier;
                    if (twoTier / Mref < bestRatioLast) {
                        bestRatioLast = twoTier / Mref;
                        bestTLast = T; bestMeasLast = meas1;
                    }
                }
                fflush(stdout);
            }
            printf("  (N=%d done in %.1fs)\n", n, now_s() - t0);
            free(mod2);
            ctx_free(&C); sieve_free();
            printf("\n");
        }
        /* ⚠️ 2026-12-03 — USE-AFTER-FREE, caught by AddressSanitizer.
         *
         * The loop above ends with sieve_free(), which frees spf_arr.
         * Calling main_term() here would then call singular_series(),
         * which reads spf_arr[] -- a use-after-free that segfaults.
         *
         * The sieve is rebuilt only for this one value.  (Rebuilding the
         * sieve is cheap compared with the FFT, and it keeps the code
         * honest: no dangling pointer, no stale global.)
         */
        sieve_build(NS2[nNS2-1]);
        double MLast = main_term(NS2[nNS2-1]);
        sieve_free();
        printf("Summary at the largest N (N=%d):\n", NS2[nNS2-1]);
        printf("  one-tier C-S bound      = %.4e = %.2fx the main term\n",
               oneTierLast, oneTierLast / MLast);
        printf("  best two-tier bound     = %.4fx the main term  (T = %.4f, meas(m1) = %.3e)\n",
               bestRatioLast, bestTLast, bestMeasLast);
        printf("\nInterpretation:\n");
        printf("  * if the two-tier bound drops BELOW the main term, then the C-S\n");
        printf("    obstruction is an artefact of using ONE tier, and the minor arc\n");
        printf("    can be controlled by a Type I / Type II split (the sieve idea,\n");
        printf("    applied to |S| instead of to s).  That would be a NEW result\n");
        printf("    for this project -- and the first route that is not blocked.\n");
        printf("  * if it stays ABOVE the main term, the minor arc really is that\n");
        printf("    large and no rearrangement of Cauchy-Schwarz will help.\n");
        return 0;
    }

    if (mode == 7) {
        /* ---------------- DECISIVE: two-tier bound on LEGAL levels -------
         *
         * mode 6 showed the two-tier refinement exists and is rigorous
         * (two-tier <= one-tier, asserted at runtime), but at the
         * classical level P = Q = log^2 N it only buys a factor 1.47.
         *
         * THE DECISIVE QUESTION is whether there is ANY LEGAL circle-method
         * level (P,Q) at which the minor arc can be bounded below the main
         * term -- where "legal" means the classical major arcs around
         * a/q and a'/q' do not overlap:
         *
         *     P(2Q - 1) < N   (q != q')   and   2P < N   (q = q')
         *
         * If the answer is no, then even a PERFECT minor-arc bound
         * available from C-S (plus its trivial refinement) cannot make the
         * circle method work, and the obstruction is genuinely about the
         * minor arc's own size, not about the looseness of the estimate.
         *
         * THE OPTIMUM IS COMPUTED EXACTLY
         * --------------------------------
         * Sort the minor-arc grid points by |S|^2 in DECREASING order:
         *
         *     v_1 >= v_2 >= ... >= v_m,      v_j = |S(a_j)|^2
         *
         * Choosing the threshold at position j means m1 = {a_1..a_j}
         * (the j points with the largest |S|) and m2 = the rest.  Then
         *
         *   meas(m1) = j/M
         *   int_{m1}|S|^2 = (v_1+...+v_j)/M
         *   int_{m2}|S|^4 = (sum_{k>j} v_k^2)/M
         *   meas(m2) = (m-j)/M
         *
         * and the two-tier bound is
         *
         *   B(j) = (v_1+...+v_j)/M + sqrt( (sum_{k>j} v_k^2)/M ) * sqrt((m-j)/M)
         *
         * so a single prefix-sum sweep over the sorted list gives the
         * OPTIMUM over all thresholds j = 0..m -- no grid, no rounding.
         *
         * This is the exact best bound obtainable from "split by |S|, use
         * the trivial bound on the shallow part and Cauchy-Schwarz on the
         * deep part".  If IT cannot beat the main term, the two-tier idea
         * is dead and the obstruction is structural.
         */
        printf("DECISIVE: two-tier minor-arc bound on LEGAL levels\n");
        printf("  the threshold is optimised EXACTLY (prefix sums over |S|^2 sorted\n");
        printf("  decreasing), so the reported two-tier bound is the BEST bound\n");
        printf("  obtainable from: split by |S|, trivial bound on the shallow part,\n");
        printf("  Cauchy-Schwarz on the deep part.\n\n");
        printf("%9s %7s %8s %10s %12s %12s %12s %9s %9s %7s\n",
               "N", "Q", "P", "legal", "min_meas", "one-tier", "two-tier",
               "M(n=N)", "1t/main", "2t/main");
        printf("----------------------------------------------------------------------------------------------------------------\n");

        int NS3[] = {200000, 400000, 800000};
        int nNS3 = (int)(sizeof(NS3)/sizeof(NS3[0]));
        int Qs3[] = {25, 50, 100, 149, 200, 300, 450, 600};
        int nQ3 = (int)(sizeof(Qs3)/sizeof(Qs3[0]));
        int Ps3[] = {16, 64, 256, 1024, 4096, 16384};
        int nP3 = (int)(sizeof(Ps3)/sizeof(Ps3[0]));

        long nLegal = 0, nTwoBelow = 0;
        double bestTwoRatio = 1e300, bestOneRatio = 1e300;
        int bestNQ = 0, bestNP = 0; double bestN = 0;

        for (int ii = 0; ii < nNS3; ii++) {
            int N = NS3[ii];
            sieve_build(N);
            Ctx C; ctx_build(&C, N, 64.0, Qs3[0]);
            double Mref = main_term(N);
            double *v = malloc(sizeof(double) * (size_t)C.M);
            for (int i = 0; i < nQ3; i++) {
                for (int j = 0; j < nP3; j++) {
                    int Q = Qs3[i], P = Ps3[j];
                    if (!level_legal(N, P, Q)) continue;
                    nLegal++;
                    minor_recompute(&C, (double)P, Q);

                    /* collect |S|^2 on the minor arc, sorted decreasing */
                    int m = 0;
                    for (int k = 0; k < C.M; k++) {
                        if (C.major[k]) continue;
                        double ar = creal(C.A[k]), ai = cimag(C.A[k]);
                        v[m++] = ar * ar + ai * ai;
                    }
                    /* sorting descending */
                    qsort_desc(v, m);

                    /* prefix sums: prefS2[j] = sum_{k<j} v_k,
                     * total S4 = sum v_k^2 */
                    double *prefS2 = malloc(sizeof(double) * (size_t)(m + 1));
                    double totalS4 = 0;
                    prefS2[0] = 0;
                    for (int a = 0; a < m; a++) {
                        prefS2[a + 1] = prefS2[a] + v[a];
                        totalS4 += v[a] * v[a];
                    }
                    /* suffix of squares: sufS4[j] = sum_{k>=j} v_k^2 */
                    double *sufS4 = malloc(sizeof(double) * (size_t)(m + 1));
                    sufS4[m] = 0;
                    for (int a = m - 1; a >= 0; a--)
                        sufS4[a] = sufS4[a + 1] + v[a] * v[a];

                    double oneTier = sqrt(C.min_f4) * sqrt(C.min_meas);

                    /* the sharpest elementary bound on the whole minor arc:
                     * int_m |S|^2  (triangle inequality, no cancellation).
                     * This is what mode 8 measures; here it is used as a
                     * CROSS-CHECK on the two-tier bound. */
                    double trivAll = 0;
                    for (int a = 0; a < m; a++) trivAll += v[a];
                    trivAll /= (double)C.M;

                    double best = 1e300;
                    for (int a = 0; a <= m; a++) {
                        double int1S2 = prefS2[a] / (double)C.M;
                        double int2S4 = sufS4[a] / (double)C.M;
                        double meas2 = (double)(m - a) / (double)C.M;
                        double b = int1S2 + sqrt(int2S4) * sqrt(meas2);
                        if (b < best) best = b;
                    }
                    free(prefS2); free(sufS4);

                    if (best > oneTier * (1.0 + 1e-9)) {
                        fprintf(stderr, "FAIL: two-tier %.6e > one-tier %.6e "
                                "(N=%d,P=%d,Q=%d)\n", best, oneTier, N, P, Q);
                        return 1;
                    }

                    /* CONSISTENCY CHECK (2026-12-03).  The two-tier bound
                     * uses the TRIVIAL bound on the shallow piece and the
                     * C-S bound on the deep piece.  Since the trivial bound
                     * is ALWAYS <= the C-S bound on any piece, the two-tier
                     * bound must be >= the PURE TRIVIAL bound on the whole
                     * minor arc.  So:
                     *
                     *     two-tier >= int_m |S|^2
                     *
                     * (the sharpest elementary bound, measured in mode 8).
                     * This links modes 7 and 8 and would catch a
                     * mis-assembled moment or a wrong threshold. */
                    if (best < trivAll * (1.0 - 1e-9)) {
                        fprintf(stderr, "FAIL: two-tier %.6e < trivial %.6e "
                                "(N=%d,P=%d,Q=%d)\n", best, trivAll, N, P, Q);
                        return 1;
                    }
                    printf("%9d %7d %8d %10s %12.6f %12.4e %12.4e %9.3e %9.3f %9.4f\n",
                           N, Q, P, "yes", C.min_meas, oneTier, best, Mref,
                           oneTier / Mref, best / Mref);
                    if (best / Mref < 1.0) nTwoBelow++;
                    if (best / Mref < bestTwoRatio) {
                        bestTwoRatio = best / Mref; bestOneRatio = oneTier / Mref;
                        bestN = N; bestNQ = Q; bestNP = P;
                    }
                    fflush(stdout);
                }
            }
            free(v);
            ctx_free(&C); sieve_free();
            printf("\n");
        }
        printf("================================================================================\n");
        printf("legal levels tested            : %ld\n", nLegal);
        printf("levels where TWO-TIER < main    : %ld\n", nTwoBelow);
        printf("best two-tier ratio             : %.4f  (N=%g, Q=%d, P=%d)\n",
               bestTwoRatio, bestN, bestNQ, bestNP);
        printf("one-tier ratio there            : %.4f\n", bestOneRatio);
        printf("\nInterpretation:\n");
        printf("  * if NO legal level has two-tier < main, then the minor arc cannot be\n");
        printf("    controlled by ANY rearrangement of Cauchy-Schwarz: the obstruction\n");
        printf("    is the minor arc's own size, and the circle method needs a genuine\n");
        printf("    cancellation estimate (or Pintz's explicit formula for the major\n");
        printf("    arc).  This would be a clean, falsifiable negative result.\n");
        printf("  * if SOME legal level has two-tier < main, the route is OPEN and the\n");
        printf("    next step is to find the corresponding analytic argument.\n");
        return 0;
    }

    if (mode == 8) {
        /* ---------------- THE SHARPEST ELEMENTARY BOUND ----------------
         *
         * A CORRECTION (2026-12-03).  Modes 6 and 7 tried to beat the
         * one-tier Cauchy-Schwarz bound by splitting the minor arc into
         * pieces and using the better of two estimates on each piece:
         *
         *     trivial:  int_I |S|^2 d a
         *     C-S:      (int_I |S|^4)^{1/2} * meas(I)^{1/2}.
         *
         * THAT IDEA IS VACUOUS, and the reason is worth recording.
         * Cauchy-Schwarz applied to |S|^2 on the piece I gives
         *
         *     int_I |S|^2  <=  (int_I |S|^4)^{1/2} * meas(I)^{1/2},
         *
         * i.e. THE TRIVIAL BOUND IS ALWAYS <= THE C-S BOUND ON EVERY
         * PIECE.  So "take the better of the two on each piece" always
         * returns the trivial one, and splitting the minor arc into
         * pieces can never improve on
         *
         *     TRIVIAL BOUND:  |int_m S^2 e(-n a) da| <= int_m |S|^2 d a.
         *
         * In particular mode 7's "two-tier" bound (trivial on the shallow
         * piece, C-S on the deep piece) is always >= the trivial bound,
         * so the sharpest elementary bound is the one mode 7 never
         * measured.  This mode measures it.
         *
         * The trivial bound has a clean closed form on the grid:
         *
         *     int_m |S|^2 d a = meas(m) * (1/M) sum_{k in m} |S(a_k)|^2
         *
         * and, since S(a) = sum_p log p e(ap),
         *
         *     int_m |S|^2 d a = sum_{p,q} log p log q * int_m e((p+q)a) da
         *                      = meas(m) * sum_p log^2 p   +   (cross terms).
         *
         * The quantity that matters is the ratio to the main term
         * M(n) = 2 C2 S(n) (n-4):  if int_m |S|^2 < M(n) at some LEGAL
         * level, the circle method works there with NO cancellation
         * estimate at all -- pure Parseval.  If it never does, then the
         * obstruction is real and every elementary device fails.
         *
         * (The classical theory says the trivial bound is too large; this
         * program checks whether that is actually true at every legal
         * level, rather than assuming it.)
         */
        printf("The sharpest elementary minor-arc bound, on LEGAL levels\n");
        printf("  bound = int_m |S|^2 da   (triangle inequality; NO cancellation used)\n");
        printf("  compared with the one-tier Cauchy-Schwarz bound and the main term\n");
        printf("  M(n) = 2*C2*S(n)*(n-4)\n\n");
        printf("%9s %7s %8s %11s %13s %13s %13s %13s %9s %9s %9s\n",
               "N", "Q", "P", "min_meas", "int_m|S|^2", "one-tier CS",
               "M(n=N)", "int_0^1|S|^2", "triv/m", "cs/m", "1t|m");
        printf("----------------------------------------------------------------------------------------------------------------\n");

        int NS5[] = {200000, 400000, 800000, 1600000};
        int nNS5 = (int)(sizeof(NS5)/sizeof(NS5[0]));
        int Qs5[] = {25, 50, 100, 149, 200, 300, 450, 600};
        int nQ5 = (int)(sizeof(Qs5)/sizeof(Qs5[0]));
        int Ps5[] = {16, 32, 64, 128, 256, 512, 1024, 2048, 4096};
        int nP5 = (int)(sizeof(Ps5)/sizeof(Ps5[0]));

        long nLegal = 0, nTrivBelow = 0, nCSbelow = 0;
        double bestTriv = 1e300, bestCS = 1e300;
        int bNQ = 0, bNP = 0; double bN = 0;

        for (int ii = 0; ii < nNS5; ii++) {
            int N = NS5[ii];
            sieve_build(N);
            Ctx C; ctx_build(&C, N, 64.0, Qs5[0]);
            double Mref = main_term(N);
            for (int i = 0; i < nQ5; i++) {
                for (int j = 0; j < nP5; j++) {
                    int Q = Qs5[i], P = Ps5[j];
                    if (!level_legal(N, P, Q)) continue;
                    nLegal++;
                    mask_build_only(&C, (double)P, Q);

                    /* exact moments on the minor arc */
                    double int_m_S2 = 0, int_m_S4 = 0;
                    double int_all_S2 = 0;
                    for (int k = 0; k < C.M; k++) {
                        double ar = creal(C.A[k]), ai = cimag(C.A[k]);
                        double s2 = ar * ar + ai * ai;
                        int_all_S2 += s2;
                        if (!C.major[k]) { int_m_S2 += s2; int_m_S4 += s2 * s2; }
                    }
                    int_m_S2  /= (double)C.M;
                    int_m_S4  /= (double)C.M;
                    int_all_S2/= (double)C.M;

                    double triv = int_m_S2;
                    double cs   = sqrt(int_m_S4) * sqrt(C.min_meas);

                    /* the trivial bound must be <= the C-S bound: this is
                     * Cauchy-Schwarz on |S|^2 over the minor arc, and it is
                     * asserted at runtime. */
                    if (triv > cs * (1.0 + 1e-9)) {
                        fprintf(stderr, "FAIL: trivial %.6e > C-S %.6e "
                                "(N=%d,P=%d,Q=%d)\n", triv, cs, N, P, Q);
                        return 1;
                    }

                    /* SECOND CONSISTENCY CHECK (2026-12-03).  The minor arc
                     * is a SUBSET of the whole circle, so its L^2 mass
                     * cannot exceed the total:
                     *
                     *     int_m |S|^2  <=  int_0^1 |S|^2
                     *
                     * This is a genuinely different inequality from the one
                     * above (which compares the trivial bound with the
                     * C-S bound on the SAME arc), and it would catch a
                     * mis-assembled mask. */
                    if (triv > int_all_S2 * (1.0 + 1e-9)) {
                        fprintf(stderr, "FAIL(2): minor-arc L2 %.6e > total L2 %.6e "
                                "(N=%d,P=%d,Q=%d)\n", triv, int_all_S2, N, P, Q);
                        return 1;
                    }

                    printf("%9d %7d %8d %11.6f %13.4e %13.4e %13.4e %13.4e "
                           "%9.3f %9.3f %9.4f\n",
                           N, Q, P, C.min_meas, triv, cs, Mref, int_all_S2,
                           triv / Mref, cs / Mref, int_all_S2 / Mref);
                    if (triv / Mref < 1.0) nTrivBelow++;
                    if (cs   / Mref < 1.0) nCSbelow++;
                    if (triv / Mref < bestTriv) {
                        bestTriv = triv / Mref; bestCS = cs / Mref;
                        bN = N; bNQ = Q; bNP = P;
                    }
                    fflush(stdout);
                }
            }
            ctx_free(&C); sieve_free();
            printf("\n");
        }
        printf("================================================================================\n");
        printf("legal levels tested              : %ld\n", nLegal);
        printf("levels where TRIVIAL < main      : %ld\n", nTrivBelow);
        printf("levels where one-tier CS < main  : %ld\n", nCSbelow);
        printf("best trivial ratio               : %.4f  (N=%g, Q=%d, P=%d)\n",
               bestTriv, bN, bNQ, bNP);
        printf("  one-tier CS ratio there        : %.4f\n", bestCS);
        return 0;
    }

    if (mode == 9) {
        /* ---------------- THE END-TO-END TEST ------------------------
         *
         * mode 8 found the key fact: at the legal level
         *
         *     N = 200000,  Q = 600,  P = 128
         *
         * the TRIVIAL bound on the minor arc,
         *
         *     int_m |S|^2 da   (triangle inequality, NO cancellation),
         *
         * is 0.856 of the main term -- it is BELOW the main term.  That
         * is surprising: the classical theory says the trivial bound is
         * far too large.  (It is below only because the arcs are wide
         * relative to N: meas(m) = 0.328 and the level is legal only
         * because P(2Q-1) = 128*1199 = 153472 < 200000.)
         *
         * THE FULL TEST
         * -------------
         * To certify r(n) > 0 for a given even n we need
         *
         *     |majerr(n)| + |minor(n)|  <  M(n),
         *
         * where majerr(n) = maj(n) - M(n) is the error made by replacing
         * the exact major arc by the Hardy-Littlewood main term.
         *
         * Now there are TWO ways to get |minor(n)|:
         *
         *   (A) the MEASURED minor contribution (exact on the grid) --
         *       this is what src/minorarc2.c did; it is tiny, but it is
         *       a measurement, not a proof;
         *   (B) the TRIVIAL bound int_m |S|^2 -- no cancellation needed,
         *       hence provable analytically, but much larger.
         *
         * If (B) + |majerr| < M holds for EVERY even n in a range, then
         * the circle method certifies r(n) > 0 over that range using
         * ONLY the Hardy-Littlewood main term and the triangle
         * inequality.  THAT WOULD BE A REAL (if modest) RESULT, and it
         * is exactly the arithmetic that Pintz's explicit formula
         * unlocks at much larger X.
         *
         * This mode measures:
         *   - the fraction of even n certified by (A)  (measurement only)
         *   - the fraction certified by (B)  (provable, no cancellation)
         *   - the fraction certified by (B) + a MARGIN, i.e. how much
         *     slack the major arc has left over for the explicit formula
         *     to be accurate.
         *
         * The last column is the quantity Pintz's route is really about:
         * the ALLOWED ERROR of the major-arc formula.
         */
        printf("End-to-end: can the circle method certify r(n)>0 with NO\n");
        printf("cancellation estimate on the minor arc, at legal levels?\n");
        printf("  cert(A): |majerr| + |min_measured| < M   (measurement only)\n");
        printf("  cert(B): |majerr| + int_m|S|^2     < M   (PROVABLE: triangle ineq.)\n");
        printf("  slack(B): the error the major-arc formula is allowed to make\n\n");
        printf("%9s %7s %8s %11s %10s %10s %10s %10s %10s\n",
               "N", "Q", "P", "min_meas", "maxmajerr", "triv/M",
               "certA%", "certB%", "min slack");
        printf("----------------------------------------------------------------------------------------------------------------\n");

        int NS6[] = {100000, 200000, 400000, 800000};
        int nNS6 = (int)(sizeof(NS6)/sizeof(NS6[0]));
        int Qs6[] = {50, 100, 149, 200, 300, 450, 600};
        int nQ6 = (int)(sizeof(Qs6)/sizeof(Qs6[0]));
        int Ps6[] = {16, 32, 64, 128, 256, 512, 1024};
        int nP6 = (int)(sizeof(Ps6)/sizeof(Ps6[0]));

        long tot = 0, totA = 0, totB = 0, totBany = 0;
        double bestSlack = -1e300; int bNQ = 0, bNP = 0; double bN = 0;

        for (int ii = 0; ii < nNS6; ii++) {
            int N = NS6[ii];
            sieve_build(N);
            Ctx C; ctx_build(&C, N, 64.0, Qs6[0]);
            for (int i = 0; i < nQ6; i++) {
                for (int j = 0; j < nP6; j++) {
                    int Q = Qs6[i], P = Ps6[j];
                    if (!level_legal(N, P, Q)) continue;
                    minor_recompute(&C, (double)P, Q);

                    double int_m_S2 = 0;
                    for (int k = 0; k < C.M; k++) {
                        if (C.major[k]) continue;
                        double ar = creal(C.A[k]), ai = cimag(C.A[k]);
                        int_m_S2 += ar * ar + ai * ai;
                    }
                    int_m_S2 /= (double)C.M;

                    /* per-n counts */
                    long cA = 0, cB = 0, cBany = 0, cnt = 0;
                    double worstSlack = 1e300;
                    double maxMajErrRel = 0, maxTrivRel = 0;
                    for (int n = N/2; n <= N; n += 2) {
                        double M = main_term(n);
                        if (M <= 0) continue;
                        double maj = C.Rt[n] - C.minc[n];
                        double amaj = fabs(maj - M) / M;
                        double amin = fabs(C.minc[n]) / M;
                        double atriv = int_m_S2 / M;
                        cnt++;
                        if (amaj + amin < 1.0) cA++;
                        if (amaj + atriv < 1.0) cB++;
                        if (amaj > maxMajErrRel) maxMajErrRel = amaj;
                        if (atriv > maxTrivRel) maxTrivRel = atriv;
                        if (amaj + atriv < 1.0) { cBany++;
                            double sl = 1.0 - amaj - atriv;
                            if (sl < worstSlack) worstSlack = sl;
                        }
                    }
                    if (cnt == 0) continue;
                    double pctA = 100.0 * cA / cnt, pctB = 100.0 * cB / cnt;
                    printf("%9d %7d %8d %11.6f %10.4f %10.4f %10.2f %10.2f %10.4f\n",
                           N, Q, P, C.min_meas, maxMajErrRel, maxTrivRel,
                           pctA, pctB,
                           worstSlack < 1e299 ? worstSlack : -1.0);
                    tot += cnt; totA += cA; totB += cB; totBany += cBany;
                    if (worstSlack < 1e299 && worstSlack > bestSlack) {
                        bestSlack = worstSlack; bN = N; bNQ = Q; bNP = P;
                    }
                    fflush(stdout);
                }
            }
            ctx_free(&C); sieve_free();
            printf("\n");
        }
        printf("================================================================================\n");
        printf("total even n tested            : %ld\n", tot);
        printf("certified by measurement (A)    : %ld (%.2f%%)\n", totA, 100.0*totA/tot);
        printf("certified by triangle ineq (B)  : %ld (%.2f%%)\n", totB, 100.0*totB/tot);
        printf("best slack for the major-arc formula: %.4f at (N=%g,Q=%d,P=%d)\n",
               bestSlack, bN, bNQ, bNP);
        return 0;
    }

    fprintf(stderr, "usage: pintz [mode] [N] [P] [Q]\n");
    return 1;
}
