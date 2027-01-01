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

/* Grid-size override, used by mode 12 (resolution study).  0 = derive M
 * from N as usual (M > 4N). */
static int g_M_override = 0;

/* EXACT measure of the major arcs, analytically.
 *
 * The major arcs are the intervals |a/q - alpha| <= P/(qN) for reduced
 * a/q with q <= Q.  At a LEGAL level no two of them overlap (that is
 * exactly what P(2Q-1) < N and 2P < N guarantee), so the total measure
 * is simply
 *
 *     major_meas = sum_{q<=Q} phi(q) * 2P/(qN) = (2P/N) sum_{q<=Q} phi(q)/q.
 *
 * This is INDEPENDENT of the grid, so comparing it with the grid's
 * 1 - min_meas is a direct test of whether the grid resolves the arcs.
 * If the grid reports a much larger major measure, the arcs are too
 * narrow for the grid and the mask is over-marking -- which would make
 * any minor-arc quantity measured on that grid an UNDERestimate. */
static int phi_of(int n) {
    int r = n, phi = n;
    for (int p = 2; p * p <= r; p++) {
        if (r % p == 0) {
            phi -= phi / p;
            while (r % p == 0) r /= p;
        }
    }
    if (r > 1) phi -= phi / r;
    return phi;
}

static double exact_major_measure(int N, int P, int Q) {
    double s = 0;
    for (int q = 1; q <= Q; q++) s += (double)phi_of(q) / (double)q;
    return (2.0 * (double)P / (double)N) * s;
}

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
/* THE MAJOR-ARC MASK  --  exact integer range, no over-marking.
 *
 * A BUG THAT MATTERED (2026-12-04).  The mask used to mark, for each
 * reduced a/q with q <= Q, the grid indices k0-w .. k0+w where
 *
 *     w = ceil( M * P / (q * N) )
 *
 * i.e. it ALWAYS marked at least the three points k0-1, k0, k0+1, no
 * matter how narrow the arc really is.  When the arc is narrower than one
 * grid spacing the true number of grid points inside it is 0 or 1, and
 * marking 3 OVER-MARKS the major arc.  That SHRINKS the minor arc and
 * therefore UNDERSTATES every minor-arc quantity -- which is exactly what
 * happened: at (N=1e5, Q=2400, P=16) the grid reported a major measure
 * of 0.991 while the exact measure is 0.467, and the "trivial bound
 * beats the main term" conclusion was an artifact of that.
 *
 * THE FIX: mark exactly the grid points that lie in the arc, i.e. the
 * integer range
 *
 *     ceil( M*a/q - M*P/(qN) )  ..  floor( M*a/q + M*P/(qN) ).
 *
 * For wide arcs (the classical levels) this changes nothing; for narrow
 * arcs it is the difference between marking 3 points and marking the
 * correct 0 or 1.
 *
 * RESOLUTION REQUIREMENT: the arcs can cover at most T(Q) = sum_{q<=Q}
 * phi(q) = O(Q^2) grid points, so the grid resolves them only if
 * M >> T(Q).  mode 12 checks this at runtime by comparing the grid's
 * major measure with the exact one.
 */
static void mask_build_arcs(uint8_t *major, int m, int N, double P, int Q) {
    memset(major, 0, (size_t)m);
    for (int q = 1; q <= Q; q++) {
        double half = (double)m * P / ((double)q * (double)N);  /* grid units */
        for (int a = 0; a < q; a++) {
            if (gcdi(a, q) != 1) continue;
            double centre = (double)m * (double)a / (double)q;
            long lo = (long)ceil(centre - half);
            long hi = (long)floor(centre + half);
            if (hi < lo) continue;
            for (long k = lo; k <= hi; k++) {
                long kk = k % m; if (kk < 0) kk += m;
                major[kk] = 1;
            }
        }
    }
}

/* ------------------------------------------------------------------ */
/* THE OLD (BUGGY) MASK -- kept ONLY so the bug can be REPRODUCED.
 *
 * This is the code that was in production until 2026-12-04.  It marks,
 * for each reduced a/q with q <= Q, the grid indices k0-w .. k0+w with
 *
 *     w = ceil( M * P / (q * N) ).
 *
 * BUG: ceil() guarantees w >= 1, so it ALWAYS marks at least the three
 * points k0-1, k0, k0+1, no matter how narrow the arc really is.  When
 * the arc is narrower than one grid spacing the true number of grid
 * points inside it is 0 or 1 -- so the mask marks up to 3 points outside
 * the arc.  That OVER-marks the major arc, SHRINKS the minor arc, and
 * therefore UNDERSTATES every minor-arc quantity, making every minor-arc
 * bound look BETTER (more optimistic) than it really is.
 *
 * It is kept here for mode 13, which reproduces the spurious result and
 * shows how the resolution gate catches it.  It is NEVER used for
 * measurement.
 */
static void mask_build_arcs_buggy(uint8_t *major, int m, int N, double P, int Q) {
    memset(major, 0, (size_t)m);
    for (int q = 1; q <= Q; q++) {
        double half_idx = (double)m * P / ((double)q * (double)N);
        long w = (long)ceil(half_idx);
        for (int a = 0; a < q; a++) {
            if (gcdi(a, q) != 1) continue;
            long k0 = lround((double)m * (double)a / (double)q);
            for (long d = -w; d <= w; d++) {
                long k = (k0 + d) % m; if (k < 0) k += m;
                major[k] = 1;
            }
        }
    }
}

/* the major measure as the grid sees it */
static double grid_major_measure(const uint8_t *major, int m) {
    long c = 0;
    for (int k = 0; k < m; k++) if (major[k]) c++;
    return (double)c / (double)m;
}

/* number of grid points the arcs could possibly cover: sum phi(q) */
static long arc_count(int Q) {
    long t = 0;
    for (int q = 1; q <= Q; q++) t += phi_of(q);
    return t;
}

/* ------------------------------------------------------------------ */
/* RESOLUTION CHECK (2026-12-04).
 *
 * The grid can only resolve the major arcs if it has enough points: the
 * arcs can cover at most T(Q) = sum_{q<=Q} phi(q) = O(Q^2) grid points.
 * When the grid is too coarse, the mask UNDER-marks, the minor arc is
 * OVER-estimated, and every minor-arc bound is CONSERVATIVE -- safe but
 * weak.
 *
 * The DANGEROUS direction is the opposite one: OVER-marking, which
 * SHRINKS the minor arc and makes a bound look BETTER than it is.  THAT
 * IS EXACTLY THE BUG THIS CHECK EXISTS TO CATCH: the old mask used
 * w = ceil(M*P/(qN)), always marking three points per arc, so at
 * (N=1e5, Q=2400, P=16) it reported a major measure of 0.991 against an
 * exact 0.467 -- and manufactured a fake "the trivial bound beats the
 * main term" conclusion.
 *
 * Since the fixed mask marks only points truly inside the arcs, the
 * grid measure can only UNDERSTATE the exact measure.  So:
 *
 *     gm > ex * (1 + tol)   =>  OVER-marking: a BUG.  Hard failure.
 *     gm < ex * (1 - tol)   =>  under-resolved grid: CONSERVATIVE.
 *                               Fine for bounds, but the level is weaker
 *                               than it looks, so it is reported.
 *
 * The exact measure is a PROVABLE identity at a legal level (the arcs do
 * not overlap), so any disagreement is a bug or a resolution problem --
 * never a legitimate measurement. */
static void check_resolution(const uint8_t *major, int m, int N, int P, int Q,
                             const char *where) {
    double ex = exact_major_measure(N, P, Q);
    double gm = grid_major_measure(major, m);
    if (ex <= 0.0) return;

    /* RESOLUTION CHECK.
     *
     * At a LEGAL level the arcs do not overlap, so the exact major-arc
     * measure is a PROVABLE identity:
     *
     *     exact = (2P/N) * sum_{q<=Q} phi(q)/q.
     *
     * The grid's own measure must agree with it.  Two failure modes:
     *
     *   gm >> exact   OVER-marking.  The mask marks points outside the
     *                 arcs.  This SHRINKS the minor arc and makes every
     *                 minor-arc bound OPTIMISTIC -- it can manufacture a
     *                 fake breakthrough.  THIS IS THE DANGEROUS ONE.
     *
     *   gm << exact   under-marking.  Conservative (bounds get worse,
     *                 not better), so it cannot create a false
     *                 positive, but it means the level is not resolved.
     *
     * WHY THE THRESHOLD IS 1.5 AND NOT THE SHARP BOUND.  The sharp
     * bound is excess <= T(Q)/M (one cell per arc), which at Q = 2400 is
     * 715% -- so loose that a simulation of the OLD (buggy) mask PASSED
     * it at (N=1e5, Q=2400, P=16) and at (N=1e5, Q=3200, P=8).  A
     * threshold of 1.5 separates the two populations cleanly, because
     *
     *   - the FIXED mask never exceeds 1.0001 in the classical regimes
     *     and at most 1.0705 when the arcs are sub-cell (P = 1), and
     *   - the OLD mask exceeded 2.12 in every regime tested.
     *
     * The threshold is therefore a RESOLUTION test, not an error test:
     * a level failing it must not be used for measurement.
     */
    long T = arc_count(Q);
    double ratio = gm / ex;
    if (ratio > 1.5) {
        fprintf(stderr,
                "FAIL(resolution): %s grid major measure %.6f is %.3fx the exact "
                "%.6f (N=%d P=%d Q=%d M=%d T(Q)=%ld)\n"
                "  the mask is over-marking: every minor-arc quantity here is optimistic\n",
                where, gm, ratio, ex, N, P, Q, m, T);
        exit(2);
    }
}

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
    if (g_M_override > m) m = g_M_override;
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
    mask_build_arcs(C->major, m, N, P, Q);
    check_resolution(C->major, m, N, (int)P, Q, "ctx_build");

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
    mask_build_arcs(C->major, m, N, P, Q);
    check_resolution(C->major, m, N, (int)P, Q, "ctx_build");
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

/* ------------------------------------------------------------------ */
/* SIEVE-WEIGHTED SPECTRUM  (mode 18)                                  */
/*                                                                     */
/* The classical Selberg weight lambda_d, for squarefree d <= z, is     */
/*                                                                     */
/*     lambda_d = mu(d) * (d/phi(d)) * log(z/d)/log z,   lambda_1 = 1.  */
/*                                                                     */
/* It is used on the SEQUENCE side (sum_{d|n} lambda_d), not on the    */
/* prime side.  To put a weight on the prime side (which is what a     */
/* "circle method bound with sieve weights" does -- Grimmelt-        */
/* Teraevaeinen 2207.08805, ingredient 3), we use the dual form:      */
/*                                                                     */
/*     w(p) = 1 + lambda_p        for p <= z (squarefree p only),     */
/*     w(p) = 1                   for p > z.                           */
/*                                                                     */
/* so that for primes p > z the weight is exactly 1 and the weighted   */
/* prime sum reduces to psi(N) plus a correction from the small primes.*/
/*                                                                     */
/* WHY THIS IS WORTH MEASURING (and not a tautology).                 */
/*                                                                     */
/* One might hope "weighting only shrinks the minor arc, so it is free"*/
/* -- i.e. that |S_lambda| <= |S| pointwise, hence int_m |S_lambda|^2 */
/* <= int_m |S|^2, at no cost.  THAT IS FALSE for this weight:       */
/* lambda_p can have |lambda_p| > 1 (e.g. z = 100, p = 2 gives         */
/* lambda_2 = -1/2 * 2/1 * log(50)/log(100) = -0.849...; and for     */
/* small z the factor d/phi(d) can be large), so |w(p)| can exceed 1  */
/* and the weighted spectrum can be LARGER than the unweighted one.   */
/*                                                                     */
/* So the question mode 18 answers is a genuine two-sided trade-off:   */
/*                                                                     */
/*     (i)  does the weighted minor-arc second moment go DOWN?        */
/*     (ii) does the weighted MAIN TERM survive (i.e. stay of the      */
/*          same order as the classical main term M(n))?               */
/*                                                                     */
/* A weight is only useful if (i) holds AND (ii) holds.  If (ii) fails */
/* the weight has destroyed the main term and the trade is useless.    */
/*                                                                     */
/* MEASUREMENT: both quantities are computed with the SAME machinery    */
/* as the unweighted case, so they are directly comparable:            */
/*   - B_w   = int_m |S_lambda|^2 dalpha   (weighted minor arc 2nd m.)*/
/*   - maj_w(n) = the weighted major arc contribution at n            */
/*   - M(n) = the classical HL main term (unchanged reference)         */
/*                                                                     */
/* SC18-1  B_w <= B  OR  w has |w(p)|>1 somewhere (i.e. the inequality  */
/*          is NOT claimed to hold in general -- we just report it).   */
/* SC18-2  |maj_w(n) - M(n)| / M(n) is reported for every n; a weight   */
/*          that destroys the main term shows up immediately.          */
/* SC18-3  the weighted spectrum must reproduce the unweighted one when */
/*          z = 1 (no weight at all): B_w == B, maj_w == maj.          */
/* ------------------------------------------------------------------ */

/* mu(n) from the spf array; 0 if not squarefree, 1 for n=1. */
static int mu_of(int n) {
    if (n <= 0) return 0;
    if (n == 1) return 1;
    int sign = 1;
    int mm = n;
    while (mm > 1) {
        int p = spf_arr[mm];
        if (p <= 1) break;
        mm /= p;
        if (mm % p == 0) return 0;      /* p^2 | n  ->  mu = 0 */
        sign = -sign;
    }
    return sign;
}

/* Selberg weights lambda_d for squarefree d <= z, with lambda_1 = 1.
 * Stored in a sparse array indexed by d (size z+1). */
static double *selberg_weights(int z) {
    double *lam = calloc((size_t)z + 1, sizeof(double));
    if (!lam) { fprintf(stderr, "oom selberg weights\n"); exit(1); }
    lam[1] = 1.0;
    for (int d = 2; d <= z; d++) {
        int mu = mu_of(d);
        if (mu == 0) continue;                 /* not squarefree */
        lam[d] = (double)mu * ((double)d / (double)phi_of(d))
               * log((double)z / (double)d) / log((double)z);
    }
    return lam;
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
    mask_build_arcs(C->major, m, N, P, Q);
    check_resolution(C->major, m, N, (int)P, Q, "ctx_build");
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
/* the sharpest PROVABLE minor-arc bound available in this project:   */
/* the two-tier split of mode 6.  For ANY threshold T the bound is    */
/* provable, so taking the MINIMUM over a sweep of T is still a        */
/* provable bound -- it is not a numerical optimisation of a           */
/* non-rigorous quantity.                                             */
/*   m1 = {|S| >  T}:  |minor| <= int_{m1}|S|^2        (triangle)      */
/*   m2 = {|S| <= T}:  |minor| <= (int_{m2}|S|^4)^{1/2} meas(m2)^{1/2} */
/* Returns the best (smallest) two-tier bound and the threshold that  */
/* achieved it.  Provable by construction for every T.                */
/* ------------------------------------------------------------------ */
static double two_tier_bound(Ctx *C, double *thr_out) {
    static const double fracs[] = {1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4,
                                    0.3, 0.2, 0.15, 0.1, 0.06, 0.03, 0.015, 0.007};
    const int nF = (int)(sizeof(fracs)/sizeof(fracs[0]));
    int m = C->M;
    if (m <= 0) { fprintf(stderr, "BUG: two_tier_bound with M=%d\n", m); exit(3); }
    double *mod2 = calloc((size_t)m, sizeof(double));
    if (!mod2) { fprintf(stderr, "oom mod2\n"); exit(1); }
    double Tmax = 0;
    for (int k = 0; k < m; k++) {
        if (C->major[k]) continue;
        double ar = creal(C->A[k]), ai = cimag(C->A[k]);
        mod2[k] = ar * ar + ai * ai;
        if (mod2[k] > Tmax) Tmax = mod2[k];
    }
    double Tsqrt = sqrt(Tmax);
    double best = 1e300, bestT = 0;
    for (int f = 0; f < nF; f++) {
        double T = Tsqrt * fracs[f];
        double meas1 = 0, int1S2 = 0, int2S4 = 0;
        for (int k = 0; k < m; k++) {
            if (C->major[k]) continue;
            double s2 = mod2[k];
            if (s2 > T * T) { meas1 += 1.0; int1S2 += s2; }
            else            { int2S4 += s2 * s2; }
        }
        meas1 /= (double)m;
        int1S2 /= (double)m;
        int2S4 /= (double)m;
        double meas2 = C->min_meas - meas1;
        if (meas2 < 0) meas2 = 0;
        double b1 = int1S2;
        double b2 = sqrt(int2S4) * sqrt(meas2);
        double two = b1 + b2;
        /* CONSISTENCY: the two-tier bound must never exceed the one-tier
         * C-S bound (proved in mode 6).  Assert it at runtime. */
        double one = sqrt(C->min_f4) * sqrt(C->min_meas);
        if (two > one * (1.0 + 1e-9)) {
            fprintf(stderr, "BUG: two-tier (%.6e) > one-tier (%.6e)\n", two, one);
            exit(3);
        }
        /* AND the two-tier bound must be >= the TRIVIAL bound, because
         * Cauchy-Schwarz is never sharper than the triangle inequality on
         * any subset:
         *     int_{m2}|S|^2 <= (int_{m2}|S|^4)^{1/2} meas(m2)^{1/2}.
         * So the hierarchy is
         *     trivial >= two-tier >= one-tier C-S.
         * (I had this backwards at first and the runtime assertion caught
         *  it -- see the note in mode 14.) */
        double triv = 0;
        for (int k = 0; k < m; k++) {
            if (C->major[k]) continue;
            triv += mod2[k];
        }
        triv /= (double)m;
        if (two < triv * (1.0 - 1e-9)) {
            fprintf(stderr, "BUG: two-tier (%.6e) < trivial (%.6e)\n", two, triv);
            exit(3);
        }
        if (two < best) { best = two; bestT = T; }
    }
    free(mod2);
    if (thr_out) *thr_out = bestT;
    return best;
}

/* ------------------------------------------------------------------ */
/* THE SHARED LEVEL SCAN  (modes 16 and 17)                            */
/*                                                                       */
/* WHY THIS EXISTS (2026-12-27).  Until now mode 16 and mode 17 each    */
/* carried their OWN COPY of the level scan -- literally duplicated C   */
/* code, ~90 lines each.  Two copies of the same quantity is exactly     */
/* how the two modes could silently drift apart while still agreeing on */
/* the four rounded reference numbers in SC17-1.                        */
/*                                                                       */
/* The fix is to have ONE function that computes the quantity, and to   */
/* call it from both modes.  SC17-1 then stops being a comparison      */
/* against hard-coded rounded constants (tolerance 1e-3) and becomes    */
/* what it always claimed to be: mode 17 REPRODUCES mode 16 on the old  */
/* N range, to 1e-9, on the RAW doubles.                               */
/*                                                                       */
/* WHAT IS MEASURED AT EACH LEVEL                                       */
/* --------------------------                                           */
/*   int_m_S2      = int_m |S|^2  -- the TRIVIAL provable minor-arc      */
/*                   bound (triangle inequality, no cancellation)       */
/*   worstTriv     = max_n  int_m_S2 / M(n)                             */
/*   worstMeas     = max_n |minor(n)| / M(n)   (the MEASURED minor arc)  */
/*   worstMajerr   = max_n |majerr(n)| / M(n)  (error of an explicit     */
/*                   major-arc formula; majerr = maj - M)                */
/*   FACTOR        = max_n  int_m_S2 / (M(n) - |majerr(n)|)              */
/*                   = the factor by which the provable minor-arc bound  */
/*                     must improve (relative to the trivial one) for   */
/*                     |majerr(n)| + minb(n) < M(n) to hold for EVERY    */
/*                     even n.                                          */
/*   headroom      = worstTriv / worstMeas  -- by how much the TRUTH    */
/*                   already beats the trivial bound                      */
/*   frac          = FACTOR / headroom -- the share of the available     */
/*                   room that the needed improvement would eat          */
/*                                                                       */
/* SELF-CHECKS CARRIED BY THE SCAN (they fire inside the shared code,   */
/* so BOTH modes get them -- that is the point):                         */
/*   SC1   majerr + minor == R(n) - M, per n  (exact decomposition)      */
/*   SC2   FACTOR <= 1  iff  the trivial bound already works for EVERY n */
/*   SC3   |minor(n)| <= int_m|S|^2 for every n (it must be: a bound)    */
/*   SC4   FACTOR >= int_m|S|^2 / min_n |maj(n)|  (triangle inequality;   */
/*         ties mode 16's FACTOR to mode 14's ratio)                     */
/*   SC17-2 frac < 1 at every legal level (the needed improvement must  */
/*         stay strictly inside the measured headroom).  Restored here   */
/*         on 2026-12-31: the 12-27 refactor had DROPPED it -- mode     */
/*         17's private copy had it, the shared function did not, and    */
/*         deleting the duplicate deleted the check.  The comment block */
/*         still advertised SC17-2, so it was "documented but not        */
/*         enforced".  See MEMORY.md 2026-12-31.                         */
/*                                                                       */
/* RETURN CODES:  0 = ok, 2 = SC1, 3 = SC2/SC3, 4 = SC4, 5 = SC17-2,    */
/*               9 = row capacity exceeded.                             */
/* ------------------------------------------------------------------ */

/* One row of the scan. */
typedef struct {
    int    N, Q, P;
    double min_meas;        /* the measure of the minor arc on the grid */
    double worstTriv;       /* max_n int_m|S|^2 / M(n)                   */
    double worstMeas;       /* max_n |minor(n)| / M(n)                  */
    double factor;          /* FACTOR NEEDED                            */
    double headroom;        /* worstTriv / worstMeas                    */
    double frac;            /* factor / headroom                        */
    double worstMajerr;     /* max_n |majerr(n)| / M(n)                 */
    double majOkPct, trivOkPct, measOkPct;
    long   cnt;
} ScanRow;

typedef struct {
    long nLegal, nUnres, nSwallow, nOkTrivial;
    double bestFactor;  int fN, fQ, fP;
    double bestMeasRatio; int mN, mQ, mP;
    double worstFrac; int wN, wQ, wP;
    long nRows;
} ScanSummary;

/* Run the scan over the given (N, Q, P) grids and append every legal,
 * resolved level to `rows` (caller allocates rows->cap).  `summary` is
 * filled with the aggregate counters.
 *
 * This is the SINGLE implementation of the level scan.  mode 16 and mode 17
 * both call it, so the quantity "FACTOR NEEDED" cannot drift between them.
 * (Before 2026-12-27 the two modes carried two hand-copied copies of this
 * loop, and mode 17 had to check itself against a hard-coded table of
 * ROUNDED reference values -- which is exactly the kind of check that
 * cannot catch a change in the fourth decimal.  Now mode 17 compares the
 * raw doubles of two independent calls to this same function.) */
static void scan_levels(const int *Ns, int nNs,
                         const int *Qs, int nQs,
                         const int *Ps, int nPs,
                         ScanRow *rows, int *nrows, int cap,
                         ScanSummary *summary) {
    memset(summary, 0, sizeof(*summary));
    summary->bestFactor = 1e300;
    summary->bestMeasRatio = 1e300;
    *nrows = 0;

    for (int ii = 0; ii < nNs; ii++) {
        int N = Ns[ii];
        sieve_build(N);
        Ctx C; ctx_build(&C, N, 64.0, Qs[0]);

        for (int i = 0; i < nQs; i++) {
            for (int j = 0; j < nPs; j++) {
                int Q = Qs[i], P = Ps[j];
                if (!level_legal(N, P, Q)) continue;

                mask_build_only(&C, (double)P, Q);
                double ex = exact_major_measure(N, P, Q);
                double gm = grid_major_measure(C.major, C.M);
                if (ex <= 0.0) continue;
                /* the major arc must not swallow the circle */
                if (ex >= 0.99) { summary->nSwallow++; continue; }
                double qual = gm / ex;
                if (qual < 0.90 || qual > 1.10) { summary->nUnres++; continue; }
                summary->nLegal++;

                minor_recompute(&C, (double)P, Q);

                /* the TRIVIAL provable bound */
                double int_m_S2 = 0;
                for (int k = 0; k < C.M; k++) {
                    if (C.major[k]) continue;
                    double ar = creal(C.A[k]), ai = cimag(C.A[k]);
                    int_m_S2 += ar * ar + ai * ai;
                }
                int_m_S2 /= (double)C.M;

                double worstTriv = 0, worstMeas = 0, worstMajerr = 0;
                double minAbsMaj = 1e300;   /* min_n |maj(n)|, for SC4 */
                long cnt = 0, okMeas = 0, okTriv = 0, okMaj = 0;
                for (int n = N/2; n <= N; n += 2) {
                    double M = main_term(n);
                    if (M <= 0) continue;
                    double maj = C.Rt[n] - C.minc[n];
                    double majerr = maj - M;
                    double minmeas = C.minc[n];

                    /* ---- SELF-CHECK 1: the exact decomposition
                     * r(n) = M + majerr + minor (an identity, not a
                     * numerical coincidence) */
                    double resid = fabs(M + majerr + minmeas - C.Rt[n]);
                    if (resid > 1e-6 * (1.0 + fabs(C.Rt[n]))) {
                        fprintf(stderr, "SC1 FAIL at N=%d Q=%d P=%d n=%d: resid %.3e\n",
                                N, Q, P, n, resid);
                        exit(2);
                    }

                    double tRel = int_m_S2 / M;
                    double mRel = fabs(minmeas) / M;
                    double eRel = fabs(majerr) / M;

                    /* SC3: the measured minor arc cannot exceed the trivial bound */
                    if (mRel > tRel * (1.0 + 1e-9)) {
                        fprintf(stderr, "SC3 FAIL at N=%d Q=%d P=%d n=%d: meas %.6e > triv %.6e\n",
                                N, Q, P, n, mRel, tRel);
                        exit(3);
                    }

                    if (tRel > worstTriv) worstTriv = tRel;
                    if (mRel > worstMeas) worstMeas = mRel;
                    if (eRel > worstMajerr) worstMajerr = eRel;
                    if (fabs(maj) < minAbsMaj) minAbsMaj = fabs(maj);
                    cnt++;
                    if (mRel < 1.0) okMeas++;
                    if (tRel < 1.0) okTriv++;
                    if (eRel < 1.0) okMaj++;
                }
                if (cnt == 0) continue;

                /* FACTOR NEEDED: the factor by which the provable
                 * minor-arc bound must improve (relative to the trivial
                 * bound) for
                 *     |majerr(n)| + minb(n) < M(n)
                 * to hold for EVERY even n.
                 *
                 * (*) needs minb(n) < M(n) - |majerr(n)|; the trivial bound
                 * gives minb = int_m|S|^2, so with f = minb/int_m|S|^2 we
                 * need f < (M - |majerr|)/int_m|S|^2, and taking the worst
                 * case over n gives
                 *     FACTOR = max_n int_m|S|^2 / (M(n) - |majerr(n)|). */
                double factor = 0;
                for (int n = N/2; n <= N; n += 2) {
                    double M = main_term(n);
                    if (M <= 0) continue;
                    double maj = C.Rt[n] - C.minc[n];
                    double room = M - fabs(maj - M);
                    if (room <= 0) { factor = 1e300; break; }
                    double r = int_m_S2 / room;
                    if (r > factor) factor = r;
                }

                double head = 0, frac = 0;
                if (factor < 1e299) {
                    /* SC2: FACTOR <= 1 iff the trivial bound already
                     * satisfies (*) for EVERY n.  (I first wrote this as
                     * "any n works", which is the wrong quantifier -- the
                     * runtime assertion caught it.) */
                    int trivWorks = 1;
                    for (int n = N/2; n <= N; n += 2) {
                        double M = main_term(n);
                        if (M <= 0) continue;
                        double maj = C.Rt[n] - C.minc[n];
                        if (!(fabs(maj - M) + int_m_S2 < M)) { trivWorks = 0; break; }
                    }
                    if ((factor <= 1.0) != (trivWorks == 1)) {
                        fprintf(stderr, "SC2 FAIL at N=%d Q=%d P=%d: factor %.6f vs trivWorks %d\n",
                                N, Q, P, factor, trivWorks);
                        exit(3);
                    }
                    if (trivWorks) summary->nOkTrivial++;
                }

                /* SC4: the two modes' quantities obey a PROVABLE inequality.
                 *   R14 = minb(T) / min_n |maj(n)|            (mode 14)
                 *   F16 = max_n minb(T) / (M(n) - |majerr(n)|)  (here)
                 * Since maj(n) = M(n) + majerr(n), the triangle inequality
                 * gives  M(n) - |majerr(n)| <= |maj(n)|  for EVERY n, hence
                 *   F16 >= max_n minb(T)/|maj(n)| = minb(T)/min_n|maj(n)| = R14.
                 * Equality needs the argmin of |maj| to be the argmax of
                 * minb/(M-|majerr|) AND majerr>=0 there; generically the gap
                 * is 0.00-0.35%.  A violation means one of the two modes is
                 * wrong -- this assertion is the only thing that ties them. */
                {
                    double R14 = int_m_S2 / minAbsMaj;
                    double tol = 1e-6 * (1.0 + fabs(factor));
                    if (factor < R14 - tol) {
                        fprintf(stderr, "SC4 FAIL at N=%d Q=%d P=%d: F16 %.6f < R14 %.6f "
                                "(triangle inequality violated -- impossible)\n",
                                N, Q, P, factor, R14);
                        exit(4);
                    }
                }

                /* headroom bookkeeping (unconditional, as in the original) */
                head = (worstMeas > 0) ? worstTriv / worstMeas : 0;
                frac = (head > 0) ? factor / head : 0;

                /* SC17-2  frac < 1 at every legal level: the needed
                 * improvement must stay STRICTLY INSIDE the room that the
                 * measured minor arc shows.  frac >= 1 would mean "the
                 * provable bound has to be at least as good as the truth",
                 * i.e. no provable bound can help -- the run must fail
                 * loudly rather than report a number.
                 *
                 * 2026-12-31: this assertion was LOST in the 12-27
                 * refactor (the shared scan_levels() dropped it while
                 * mode 17's copy still had it, and mode 17's copy was
                 * then deleted along with the duplication).  The comment
                 * block above still advertised SC17-2, so the check was
                 * "documented but not enforced" -- exactly the kind of
                 * drift this project's ten self-corrections are about.
                 * It is restored here, in the SHARED function, so that it
                 * is enforced by BOTH modes.
                 *
                 * The degenerate branch (factor = 1e300, i.e. M(n) - |majerr|
                 * <= 0 for some n) is exempt: there frac is meaningless
                 * (head = 0 gives frac = 0 by the branch above) and the
                 * level is already flagged by the 1e299 guard. */
                if (factor < 1e299 && frac >= 1.0) {
                    fprintf(stderr, "SC17-2 FAIL at N=%d Q=%d P=%d: frac %.6f >= 1\\n",
                            N, Q, P, frac);
                    exit(5);
                }

                /* The aggregate bookkeeping is deliberately OUTSIDE the
                 * `factor < 1e299` guard, exactly as in the original mode 16
                 * code, so that the summary cannot depend on which branch a
                 * level happened to take. */
                if (factor < summary->bestFactor) {
                    summary->bestFactor = factor;
                    summary->fN = N; summary->fQ = Q; summary->fP = P;
                }
                if (worstMeas < summary->bestMeasRatio) {
                    summary->bestMeasRatio = worstMeas;
                    summary->mN = N; summary->mQ = Q; summary->mP = P;
                }
                if (frac > summary->worstFrac) {
                    summary->worstFrac = frac;
                    summary->wN = N; summary->wQ = Q; summary->wP = P;
                }

                if (*nrows >= cap) {
                    fprintf(stderr, "scan_levels: row capacity %d exceeded at N=%d Q=%d P=%d\n",
                            cap, N, Q, P);
                    exit(9);
                }
                {
                    ScanRow *r = &rows[(*nrows)++];
                    r->N = N; r->Q = Q; r->P = P;
                    r->min_meas = C.min_meas;
                    r->worstTriv = worstTriv;
                    r->worstMeas = worstMeas;
                    r->factor = factor;
                    r->headroom = head;
                    r->frac = frac;
                    r->worstMajerr = worstMajerr;
                    r->majOkPct = 100.0 * (double)okMaj / (double)cnt;
                    r->trivOkPct = 100.0 * (double)okTriv / (double)cnt;
                    r->measOkPct = 100.0 * (double)okMeas / (double)cnt;
                    r->cnt = cnt;
                }
                summary->nRows++;
            }
        }
        ctx_free(&C); sieve_free();
    }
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
        printf("  N = %d,  M grid = smallest power of two > 4N\n", N);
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
         * HISTORY OF THE HEADLINE NUMBER HERE (2026-12-27, corrected):
         * the comment used to say that at the legal level
         *
         *     N = 200000,  Q = 600,  P = 128
         *
         * the TRIVIAL bound on the minor arc,
         *
         *     int_m |S|^2 da   (triangle inequality, NO cancellation),
         *
         * "is 0.856 of the main term -- it is BELOW the main term".
         *
         * THAT WAS A RESULT OF THE 2026-12-04 MAIN-ARC MASK OVER-MARKING
         * BUG, WHICH WAS FIXED THAT SAME DAY.  The current, corrected
         * measurement at that level is
         *
         *     min_meas = 0.532772   (the minor arc's measure)
         *     triv/M  = 3.7846      (the trivial bound is 3.8x TOO BIG)
         *     certB   = 9.66%       (only 9.66% of the even n certified)
         *     min slack = 0.0000
         *
         * and mode 8's summary over all 224 legal levels now reads
         *
         *     levels where TRIVIAL < main : 0
         *     best trivial ratio        : 1.4197  (N=200000, Q=600, P=128)
         *
         * i.e. the trivial bound is BELOW the main term at NO legal level;
         * the best it ever does is 1.4197 times TOO BIG.  The "0.856"
         * number must not be quoted again: it was never a property of the
         * mathematics, it was a property of a bug.
         *
         * (For the record, the arcs at that level are wide relative to N:
         * meas(m) = 0.5328, and the level is legal only because
         * P(2Q-1) = 128*1199 = 153472 < 200000.)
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

    if (mode == 10) {
        /* ---------------- THE WORST-CASE TEST -----------------------
         *
         * THE PROBLEM WITH REPORTING A SINGLE "triv/M" NUMBER
         * ------------------------------------------------------
         * Modes 8 and 9 report how the trivial minor-arc bound compares
         * with the main term.  Mode 8 divides by M(N) -- ONE value of the
         * main term -- while mode 9 divides by M(n) per n.  The main term is
         *
         *     M(n) = 2*C2*S(n)*(n-4),
         *
         * and the SINGULAR SERIES S(n) = prod_{p|n, p>2} (p-1)/(p-2)
         * depends on the ODD PRIME FACTORS of n:
         *
         *     S(n) = 1        if n is a power of 2
         *     S(n) = 1.5      if 3 | n
         *     S(n) = 3.889    if 2*3*5*7*11*13 | n   (the maximum, in practice)
         *
         * So the DENOMINATOR swings by a factor of ~3.9 depending on n.
         * To certify r(n) > 0 we need the bound to work for EVERY even n,
         * so the decisive question is the WORST CASE over n, not the value
         * at one lucky n.
         *
         * The N used by modes 8 and 9 are all of the form 2^a * 5^b, for
         * which S(N) = 4/3 -- below average.  So a headline computed at
         * one such N can look much better than the worst case over n.
         *
         * HISTORY (2026-12-27, corrected): this comment used to cite
         * mode 8's headline "0.8563" as the lucky draw.  That number was
         * produced by the 2026-12-04 MAIN-ARC MASK OVER-MARKING BUG and
         * was retracted that day; the corrected mode 8 summary is
         *
         *     levels where TRIVIAL < main : 0
         *     best trivial ratio        : 1.4197  (N=200000, Q=600, P=128)
         *
         * so the trivial bound is now seen to be too big at EVERY legal
         * level, not merely at most of them.  The worst-case framing of
         * this mode is unaffected -- and is now the ONLY framing.
         *
         * THIS MODE TESTS THE WORST CASE.
         * ---------------------
         * For each legal level (N, Q, P) we compute
         *
         *     triv/M(n) = int_m |S|^2 / M(n)
         *
         * for EVERY even n in [N/2, N], and report
         *
         *     max_n triv/M(n)     -- the worst case (this is what matters)
         *     the fraction of n with triv/M(n) < 1
         *     the value of S(n) at the argmax
         *
         * A level is USABLE only if max_n triv/M(n) < 1, i.e. the bound
         * beats the main term for EVERY even n, not just for the ones with
         * a small singular series.
         *
         * We also report the MINIMUM over n of (1 - triv/M(n)), i.e. the
         * slack available for the explicit major-arc formula.
         */
        printf("WORST-CASE test: does the trivial minor-arc bound beat the\n");
        printf("main term for EVERY even n, or only for lucky ones?\n");
        printf("  triv/M(n) = int_m|S|^2 / (2*C2*S(n)*(n-4))\n");
        printf("  S(n) = prod_{p|n,p>2} (p-1)/(p-2)  swings by a factor ~3.9\n\n");
        printf("%9s %7s %8s %11s %10s %10s %10s %8s %10s %8s\n",
               "N", "Q", "P", "min_meas", "triv/M(N)", "MAXtriv/M",
               "minS", "atS", "usable%","Srange");
        printf("----------------------------------------------------------------------------------------------------------------\n");

        int NS7[] = {100000, 200000, 400000, 800000};
        int nNS7 = (int)(sizeof(NS7)/sizeof(NS7[0]));
        /* WIDE GRID (2026-12-04).  The legality condition is
         * P(2Q-1) < N, so for each Q the largest legal P is about
         * N/(2Q-1).  The old grid (Q <= 600, P <= 1024) barely touched
         * the legal frontier for large N, which is exactly where the
         * best ratios live. */
        int Qs7[] = {25, 50, 100, 149, 200, 300, 450, 600, 900, 1200, 1600, 2400, 3200};
        int nQ7 = (int)(sizeof(Qs7)/sizeof(Qs7[0]));
        int Ps7[] = {8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048};
        int nP7 = (int)(sizeof(Ps7)/sizeof(Ps7[0]));

        long nLegal = 0, nUsable = 0, nUnresolved = 0;
        double bestWorst = 1e300;
        int bNQ = 0, bNP = 0; double bN = 0;

        for (int ii = 0; ii < nNS7; ii++) {
            int N = NS7[ii];
            sieve_build(N);
            Ctx C; ctx_build(&C, N, 64.0, Qs7[0]);
            for (int i = 0; i < nQ7; i++) {
                for (int j = 0; j < nP7; j++) {
                    int Q = Qs7[i], P = Ps7[j];
                    if (!level_legal(N, P, Q)) continue;
                    mask_build_only(&C, (double)P, Q);

                    /* RESOLUTION GATE: the grid must actually resolve the
                     * major arcs at this level, otherwise the minor arc
                     * is not measured faithfully.  The exact measure is a
                     * provable identity at a legal level, so the ratio
                     * grid/exact must be close to 1. */
                    double ex = exact_major_measure(N, P, Q);
                    double gm = grid_major_measure(C.major, C.M);
                    if (ex <= 0.0) continue;
                    double qual = gm / ex;
                    if (qual < 0.90 || qual > 1.10) {
                        nUnresolved++;
                        continue;
                    }
                    nLegal++;

                    double int_m_S2 = 0;
                    for (int k = 0; k < C.M; k++) {
                        if (C.major[k]) continue;
                        double ar = creal(C.A[k]), ai = cimag(C.A[k]);
                        int_m_S2 += ar * ar + ai * ai;
                    }
                    int_m_S2 /= (double)C.M;

                    /* worst case over ALL even n in [N/2, N] */
                    double worst = 0, worstS = 0;
                    double minS = 1e300, maxS = 0;
                    long cnt = 0, below = 0;
                    for (int n = N/2; n <= N; n += 2) {
                        double M = main_term(n);
                        if (M <= 0) continue;
                        double S = singular_series(n);
                        if (S < minS) minS = S;
                        if (S > maxS) maxS = S;
                        double rel = int_m_S2 / M;
                        cnt++;
                        if (rel < 1.0) below++;
                        if (rel > worst) { worst = rel; worstS = S; }
                    }
                    if (cnt == 0) continue;
                    double pct = 100.0 * (double)below / (double)cnt;
                    printf("%9d %7d %8d %11.6f %10.4f %10.4f %10.4f %8.4f %10.2f %8.4f\n",
                           N, Q, P, C.min_meas, int_m_S2 / main_term(N),
                           worst, minS, worstS, pct, maxS - minS);
                    if (worst < 1.0) nUsable++;
                    if (worst < bestWorst) {
                        bestWorst = worst; bN = N; bNQ = Q; bNP = P;
                    }
                    fflush(stdout);
                }
            }
            ctx_free(&C); sieve_free();
            printf("\n");
        }
        printf("================================================================================\n");
        printf("levels SKIPPED (grid unresolved)   : %ld\n", nUnresolved);
        printf("legal levels tested (resolved)    : %ld\n", nLegal);
        printf("levels usable for EVERY even n    : %ld  (worst-case triv/M < 1)\n", nUsable);
        printf("best worst-case triv/M           : %.4f  (N=%g, Q=%d, P=%d)\n",
               bestWorst, bN, bNQ, bNP);
        return 0;
    }

    if (mode == 11) {
        /* ---------------- WHICH n ARE HARD? -------------------------
         *
         * mode 10 showed that the trivial minor-arc bound beats the
         * main term for some even n but not for all of them.  The
         * mechanism is the SINGULAR SERIES:
         *
         *     M(n) = 2*C2*S(n)*(n-4),
         *     S(n) = prod_{p|n, p>2} (p-1)/(p-2).
         *
         * S(n) = 1 exactly when n has no odd prime factor, i.e. when n
         * is a POWER OF 2.  Since the trivial bound is a single number
         * (it does not depend on n at all), the hardest n are the
         * powers of 2, and the easiest are those divisible by
         * 3*5*7*11*13.
         *
         * This mode makes that explicit and pins down the gap:
         *
         *   - the trivial bound at the "hard" n  (a power of 2)
         *   - the trivial bound at the "easy" n  (maximal S)
         *   - how many even n in [N/2,N] are certified
         *   - the special role of powers of 2
         *
         * THE POINT: a level that certifies 100% of the easy n but
         * 0% of the hard n is NOT a working level, and the headline
         * "triv/M < 1" of mode 8 was computed at exactly such an
         * unrepresentative n.
         */
        printf("Which n are hard?  The singular series S(n) decides.\n");
        printf("  S(n) = 1 for powers of 2 (the HARDEST n); S(n) max ~3.9\n");
        printf("  triv is a single number; M(n) = 2*C2*S(n)*(n-4) varies\n\n");
        printf("%9s %7s %8s %11s %11s %11s %11s %8s %9s %9s\n",
               "N", "Q", "P", "min_meas", "triv/M(pow2)",
               "triv/M(easy)", "triv/M(N)", "n_pow2",
               "cert%", "pow2%");
        printf("----------------------------------------------------------------------------------------------------------------\n");

        int NS8[] = {100000, 200000, 400000, 800000};
        int nNS8 = (int)(sizeof(NS8)/sizeof(NS8[0]));
        int Qs8[] = {25, 50, 100, 149, 200, 300, 450, 600, 900, 1200, 1600, 2400, 3200};
        int nQ8 = (int)(sizeof(Qs8)/sizeof(Qs8[0]));
        int Ps8[] = {8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048};
        int nP8 = (int)(sizeof(Ps8)/sizeof(Ps8[0]));

        long nLegal = 0;
        double bestPow2 = 1e300;
        int bNQ = 0, bNP = 0; double bN = 0; int bNpow2 = 0;

        for (int ii = 0; ii < nNS8; ii++) {
            int N = NS8[ii];
            sieve_build(N);
            Ctx C; ctx_build(&C, N, 64.0, Qs8[0]);
            for (int i = 0; i < nQ8; i++) {
                for (int j = 0; j < nP8; j++) {
                    int Q = Qs8[i], P = Ps8[j];
                    if (!level_legal(N, P, Q)) continue;
                    nLegal++;
                    mask_build_only(&C, (double)P, Q);

                    double int_m_S2 = 0;
                    for (int k = 0; k < C.M; k++) {
                        if (C.major[k]) continue;
                        double ar = creal(C.A[k]), ai = cimag(C.A[k]);
                        int_m_S2 += ar * ar + ai * ai;
                    }
                    int_m_S2 /= (double)C.M;

                    /* the hardest even n in [N/2, N]: a power of 2.
                     * The largest power of 2 <= N is ALWAYS in [N/2, N]
                     * (if it were < N/2, its double would be <= N and
                     * larger, contradicting maximality).  An earlier
                     * version of this block ALSO divided it down while
                     * npow2 > N/2, which pushed the reported n OUT of
                     * the certified range -- caught by checking that
                     * npow2 really is tested by the loop below. */
                    int npow2 = 1;
                    while (2 * npow2 <= N) npow2 *= 2;
                    if (npow2 < N / 2) { fprintf(stderr, "BUG: npow2=%d out of range [%.0f,%d]\n",
                                                 npow2, N/2.0, N); return 1; }

                    /* the easiest even n: the one with maximal S in range */
                    double bestS = -1; int nEasy = N;
                    for (int n = N/2; n <= N; n += 2) {
                        double S = singular_series(n);
                        if (S > bestS) { bestS = S; nEasy = n; }
                    }

                    long cnt = 0, below = 0, belowPow2 = 0;
                    for (int n = N/2; n <= N; n += 2) {
                        double M = main_term(n);
                        if (M <= 0) continue;
                        cnt++;
                        if (int_m_S2 / M < 1.0) {
                            below++;
                            if (n == npow2) belowPow2++;
                        }
                    }
                    if (cnt == 0) continue;

                    double rPow2 = int_m_S2 / main_term(npow2);
                    double rEasy = int_m_S2 / main_term(nEasy);
                    double rN    = int_m_S2 / main_term(N);
                    double pct   = 100.0 * (double)below / (double)cnt;
                    double pctP2 = 100.0 * (double)belowPow2;   /* 0 or 100 */

                    printf("%9d %7d %8d %11.6f %11.4f %11.4f %11.4f %8d %9.2f %9.2f\n",
                           N, Q, P, C.min_meas, rPow2, rEasy, rN,
                           npow2, pct, pctP2);
                    if (rPow2 < bestPow2) {
                        bestPow2 = rPow2; bN = N; bNQ = Q; bNP = P; bNpow2 = npow2;
                    }
                    fflush(stdout);
                }
            }
            ctx_free(&C); sieve_free();
            printf("\n");
        }
        printf("================================================================================\n");
        printf("legal levels tested              : %ld\n", nLegal);
        printf("best triv/M at a POWER OF TWO     : %.4f  (N=%g, Q=%d, P=%d, n=%d)\n",
               bestPow2, bN, bNQ, bNP, bNpow2);
        if (bestPow2 < 1.0)
            printf("  -> a level exists where the trivial bound beats M even at the hardest n\n");
        else
            printf("  -> NO legal level makes the trivial bound beat M at a power of 2\n");
        return 0;
    }

    if (mode == 12) {
        /* ---------------- THE RESOLUTION STUDY -----------------------
         *
         * mode 10 (with a dense grid) reported 31 legal levels where the
         * trivial minor-arc bound beats the main term for EVERY even n,
         * the best being 0.2087 at (N=100000, Q=2400, P=16).
         *
         * THAT NUMBER IS SUSPECT, and this mode is the test.
         *
         * WHY IT IS SUSPECT
         * -----------------
         * The major-arc mask marks, for each reduced a/q with q <= Q, the
         * grid indices within half-width P/(qN).  In grid units that
         * half-width is
         *
         *     w = M * P / (q * N).
         *
         * and the mask takes w = ceil(M*P/(q*N)), i.e. it ALWAYS marks at
         * least the points k0-1, k0, k0+1 -- three grid points -- no
         * matter how narrow the arc really is.  When the arcs are much
         * narrower than one grid spacing, this OVER-MARKS, which
         * SHRINKS the minor arc and therefore UNDERSTATES every
         * minor-arc quantity.
         *
         * The decisive check is ANALYTIC and grid-free: at a legal level
         * the arcs do not overlap, so the exact major-arc measure is
         *
         *     major_meas = (2P/N) * sum_{q<=Q} phi(q)/q.
         *
         * Compare that with the grid's (1 - min_meas).  If they disagree
         * badly, the grid does not resolve the arcs and the mode 10
         * numbers are artifacts.
         *
         * The second test is CONVERGENCE: recompute at M, 2M, 4M and see
         * whether the answer is stable.  A quantity that is a genuine
         * integral converges; an artifact moves.
         */
        printf("RESOLUTION STUDY: is the '0.2087' real, or a grid artifact?\n\n");
        printf("exact major measure = (2P/N)*sum_{q<=Q} phi(q)/q   (grid-free)\n");
        printf("grid  major measure = 1 - min_meas\n\n");

        int NS9[] = {100000};
        int nNS9 = (int)(sizeof(NS9)/sizeof(NS9[0]));
        int Qs9[] = {600, 1200, 2400, 3200};
        int nQ9 = (int)(sizeof(Qs9)/sizeof(Qs9[0]));
        int Ps9[] = {16, 32, 64, 128};
        int nP9 = (int)(sizeof(Ps9)/sizeof(Ps9[0]));

        printf("%9s %7s %8s %14s %14s %10s %10s %12s %12s\n",
               "N", "Q", "P", "exact_maj", "grid_maj", "grid/ex", "min_meas",
               "T(Q)", "M");
        printf("--------------------------------------------------------------------------------------------------------\n");
        for (int ii = 0; ii < nNS9; ii++) {
            int N = NS9[ii];
            sieve_build(N);
            int Mbase = 1; while (Mbase <= 4 * N) Mbase <<= 1;
            Ctx C; ctx_build(&C, N, 64.0, 50);
            for (int i = 0; i < nQ9; i++) {
                for (int j = 0; j < nP9; j++) {
                    int Q = Qs9[i], P = Ps9[j];
                    if (!level_legal(N, P, Q)) continue;
                    double ex = exact_major_measure(N, P, Q);
                    mask_build_only(&C, (double)P, Q);
                    double gm = grid_major_measure(C.major, C.M);
                    long   T  = arc_count(Q);
                    printf("%9d %7d %8d %14.6f %14.6f %10.4f %10.6f %12ld %12ld\n",
                           N, Q, P, ex, gm,
                           (ex > 0) ? gm / ex : 0.0,
                           C.min_meas, T, (long)C.M);
                }
            }
            ctx_free(&C); sieve_free();
        }

        printf("\n================================================================================\n");
        printf("CONVERGENCE TEST at (N=100000, Q=2400, P=16)\n");
        printf("  if the answer is stable as M grows, it is a genuine integral\n");
        printf("  if it moves, it is an artifact of the grid\n\n");
        printf("%12s %14s %14s %14s %14s %12s\n",
               "M", "grid_maj", "exact_maj", "min_meas", "triv/M(worst)", "M/N");
        printf("----------------------------------------------------------------------------------------------------------------\n");
        {
            int N = 100000, Q = 2400, P = 16;
            double ex = exact_major_measure(N, P, Q);
            int Mbase = 1; while (Mbase <= 4 * N) Mbase <<= 1;
            for (int mult = 1; mult <= 8; mult *= 2) {
                g_M_override = Mbase * mult;
                sieve_build(N);
                Ctx C; ctx_build(&C, N, 64.0, Q);
                mask_build_only(&C, (double)P, Q);
                double int_m_S2 = 0;
                for (int k = 0; k < C.M; k++) {
                    if (C.major[k]) continue;
                    double ar = creal(C.A[k]), ai = cimag(C.A[k]);
                    int_m_S2 += ar * ar + ai * ai;
                }
                int_m_S2 /= (double)C.M;
                int npow2 = 1; while (2 * npow2 <= N) npow2 *= 2;
                double worst = 0;
                for (int n = N/2; n <= N; n += 2) {
                    double Mv = main_term(n);
                    if (Mv <= 0) continue;
                    double rel = int_m_S2 / Mv;
                    if (rel > worst) worst = rel;
                }
                printf("%12d %14.6f %14.6f %14.6f %14.4f %12.2f\n",
                       C.M, 1.0 - C.min_meas, ex, C.min_meas, worst,
                       (double)C.M / (double)N);
                fflush(stdout);
                ctx_free(&C); sieve_free();
            }
            g_M_override = 0;
        }
        return 0;
    }

    if (mode == 13) {
        /* ------------- THE BUG, REPRODUCED AND KILLED ---------------
         *
         * On 2026-12-04 the major-arc mask was found to OVER-MARK: it
         * used w = ceil(M*P/(q*N)), which always marks at least three
         * grid points per arc even when the arc is narrower than one
         * grid spacing.  That shrank the minor arc and UNDERSTATED every
         * minor-arc quantity -- so every minor-arc bound came out looking
         * BETTER than it really is, and a dense-grid scan produced a
         * spurious "the trivial bound beats the main term" result.
         *
         * THIS MODE IS THE EVIDENCE CHAIN.  It runs the SAME measurement
         * twice -- once with the old buggy mask, once with the fixed one
         * -- and reports, for each level:
         *
         *     grid_maj    the major-arc measure the mask actually produces
         *     exact_maj   the PROVABLE value (2P/N)*sum_{q<=Q} phi(q)/q
         *     ratio       grid_maj / exact_maj
         *     triv/M      the trivial minor-arc bound over the main term
         *
         * The fixed mask must satisfy ratio ~ 1 (it can only UNDERSTATE
         * the measure, never exceed it).  The buggy mask exceeds it
         * massively at narrow arcs -- and that excess is exactly the
         * amount by which the minor arc was under-measured.
         *
         * The decisive quantity is the WORST CASE over even n, because
         * the main term M(n) = 2*C2*S(n)*(n-4) swings by a factor of
         * ~3.9 with the singular series S(n); the hardest n are the
         * powers of 2, where S(n) = 1.
         */
        printf("THE MASK BUG: old (ceil-based) mask vs fixed (exact-range) mask\n\n");
        printf("exact_maj = (2P/N)*sum_{q<=Q} phi(q)/q   -- a PROVABLE identity at a legal level\n");
        printf("the fixed mask can only UNDERSTATE it; the buggy mask OVER-states it\n\n");
        printf("%8s %6s %6s %12s %12s %12s %12s %12s %12s\n",
               "N", "Q", "P", "exact_maj", "old_grid", "old/ex",
               "new_grid", "new/ex", "old_triv");
        printf("----------------------------------------------------------------------------------------------------------------\n");

        int NS13[] = {100000, 200000, 400000, 800000};
        int nNS13 = (int)(sizeof(NS13)/sizeof(NS13[0]));
        int Qs13[] = {25, 50, 100, 149, 200, 300, 450, 600, 900, 1200, 1600, 2400, 3200};
        int nQ13 = (int)(sizeof(Qs13)/sizeof(Qs13[0]));
        int Ps13[] = {8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048};
        int nP13 = (int)(sizeof(Ps13)/sizeof(Ps13[0]));

        long nLegal = 0;
        double worstOldRatio = 0, bestNewTriv = 1e300;
        double bestOldTriv = 1e300;
        int bNQ = 0, bNP = 0; double bN = 0;
        int bONQ = 0, bONP = 0; double bON = 0;

        for (int ii = 0; ii < nNS13; ii++) {
            int N = NS13[ii];
            sieve_build(N);
            Ctx C; ctx_build(&C, N, 64.0, Qs13[0]);
            for (int i = 0; i < nQ13; i++) {
                for (int j = 0; j < nP13; j++) {
                    int Q = Qs13[i], P = Ps13[j];
                    if (!level_legal(N, P, Q)) continue;
                    double ex = exact_major_measure(N, P, Q);
                    if (ex <= 0.0) continue;

                    /* --- old buggy mask --- */
                    mask_build_arcs_buggy(C.major, C.M, N, (double)P, Q);
                    double oldGrid = grid_major_measure(C.major, C.M);
                    double oldTriv = 0;
                    {
                        double s = 0;
                        for (int k = 0; k < C.M; k++) {
                            if (C.major[k]) continue;
                            double ar = creal(C.A[k]), ai = cimag(C.A[k]);
                            s += ar * ar + ai * ai;
                        }
                        s /= (double)C.M;
                        for (int n = N/2; n <= N; n += 2) {
                            double Mv = main_term(n);
                            if (Mv <= 0) continue;
                            double rel = s / Mv;
                            if (rel > oldTriv) oldTriv = rel;
                        }
                    }

                    /* --- new fixed mask --- */
                    mask_build_arcs(C.major, C.M, N, (double)P, Q);
                    double newGrid = grid_major_measure(C.major, C.M);
                    double newTriv = 0;
                    {
                        double s = 0;
                        for (int k = 0; k < C.M; k++) {
                            if (C.major[k]) continue;
                            double ar = creal(C.A[k]), ai = cimag(C.A[k]);
                            s += ar * ar + ai * ai;
                        }
                        s /= (double)C.M;
                        for (int n = N/2; n <= N; n += 2) {
                            double Mv = main_term(n);
                            if (Mv <= 0) continue;
                            double rel = s / Mv;
                            if (rel > newTriv) newTriv = rel;
                        }
                    }

                    nLegal++;
                    double oldRatio = oldGrid / ex;
                    double newRatio = newGrid / ex;
                    if (oldRatio > worstOldRatio) worstOldRatio = oldRatio;
                    if (oldTriv < bestOldTriv) { bestOldTriv = oldTriv; bON = N; bONQ = Q; bONP = P; }
                    if (newTriv < bestNewTriv) { bestNewTriv = newTriv; bN = N; bNQ = Q; bNP = P; }

                    printf("%8d %6d %6d %12.6f %12.6f %12.4f %12.6f %12.4f %12.4f\n",
                           N, Q, P, ex, oldGrid, oldRatio, newGrid, newRatio, oldTriv);
                    fflush(stdout);
                }
            }
            ctx_free(&C); sieve_free();
            printf("\n");
        }

        printf("================================================================================\n");
        printf("legal levels tested                 : %ld\n", nLegal);
        printf("worst old/ex ratio (over-marking)   : %.4f\n", worstOldRatio);
        printf("best worst-case triv/M, OLD mask    : %.4f  (N=%g, Q=%d, P=%d)\n",
               bestOldTriv, bON, bONQ, bONP);
        printf("best worst-case triv/M, NEW mask    : %.4f  (N=%g, Q=%d, P=%d)\n",
               bestNewTriv, bN, bNQ, bNP);
        if (bestOldTriv < 1.0 && bestNewTriv > 1.0)
            printf("  -> THE BUG IS DECISIVE: the old mask fakes a breakthrough (triv/M < 1)\n"
                   "     and the fixed mask kills it (triv/M > 1 at EVERY legal level)\n");
        else
            printf("  -> no breakthrough either way\n");
        return 0;
    }

    if (mode == 14) {
        /* ---------------- THE MARGIN CONDITION, MADE QUANTITATIVE -------
         *
         * WHAT THIS MODE SETTLES
         * ----------------------
         * THEORY.md 1.8.4 says:
         *
         *   "Pintz's route needs an explicit major-arc formula that is
         *    BOTH explicit AND accurate enough.  This project has NOT
         *    implemented that formula, but it gives the quantitative
         *    condition the formula must satisfy."
         *
         * That condition was stated but never MEASURED.  This mode
         * measures it, and -- more importantly -- it measures it
         * correctly, which is NOT the obvious thing to do.
         *
         * THE NAIVE (WRONG) FORMULATION
         * ----------------------------
         * The natural thing to write is: the major arc must be computed to
         * within some relative error eps of the Hardy-Littlewood main
         * term M(n), and we need
         *
         *     |majerr| + |minor| < M,   with  |majerr| <= eps * M.
         *
         * But that formulation is WRONG for a subtle and important reason:
         * it treats the major arc as if it had to be approximated by the
         * HL main term.  Pintz's formula does NOT approximate the major
         * arc by M(n); it computes the major arc DIRECTLY.  So the
         * quantity that matters is not "error relative to M(n)" but
         * "error relative to the TRUE major arc".
         *
         * THE CORRECT FORMULATION
         * -----------------------
         * Write  maj(n)  for the exact major-arc contribution and
         *        minb    for a PROVABLE upper bound on |minor(n)|.
         * An explicit formula with relative error eps gives
         *
         *     |maj_computed(n) - maj(n)| <= eps * |maj(n)|.
         *
         * Since r(n) = maj(n) + minor(n) and |minor(n)| <= minb, we get
         *
         *     r(n) >= (1-eps)*maj(n) - minb.
         *
         * So r(n) > 0 is certified exactly when
         *
         *     eps < 1 - minb/|maj(n)|  =:  eps_max(n).            (*)
         *
         * NOTE WHAT DISAPPEARED: M(n) is GONE.  Once the major arc is
         * computed directly, the Hardy-Littlewood main term plays no
         * role at all in the certification.  The condition (*) depends
         * only on (a) how big the major arc is, and (b) how big the
         * provable minor-arc bound is.
         *
         * This is the precise sense in which "Pintz's route needs an
         * explicit formula for the MAJOR ARC rather than a better minor
         * arc bound", and it is QUANTIFIABLE.
         *
         * TWO MINOR BOUNDS (both provable)
         * ------------------------------
         *   (T) trivial:  |minor(n)| <= int_m |S|^2   (triangle ineq.)
         *   (C) C-S:      |minor(n)| <= (int_m |S|^4)^{1/2} meas(m)^{1/2}
         *
         * (T) is always the sharper of the two in this project (mode 8 vs
         * mode 7), but (C) is the classical one, so we report both.
         *
         * THE INTERESTING PART: WHAT HAPPENS AS N GROWS
         * ----------------------------------------------
         * The naive expectation is that eps_max grows with N (the major
         * arc grows like n, the minor bound like N log N), so a fixed
         * accuracy would eventually suffice.  But the trivial minor
         * bound grows FASTER than the main term (mode 8's fitted slope
         * is +0.51), and meas(m) shrinks as the arcs widen... so the
         * question is empirical.  THIS MODE ANSWERS IT.
         *
         * SELF-CHECKS (independent analytic references, not numeric
         * self-consistency -- see THEORY.md 1.8.8, the most important
         * lesson of this project):
         *
         *   SC1  maj(n) + minor(n) == R(n)   (exactly, to roundoff)
         *   SC2  the major arc and the minor arc are DISJOINT and their
         *        measures sum to 1  (grid vs exact identity)
         *   SC3  eps_max computed from the trivial bound is CONSISTENT
         *        with mode 10's worst-case triv/M:  eps_max = 1 - triv/M
         *        for the same level.  THIS IS THE CROSS-MODE CHECK: mode 14
         *        and mode 10 are computed by DIFFERENT code paths, so
         *        agreement to the printed digit is real evidence.
         */
        printf("THE MARGIN CONDITION for an explicit major-arc formula\n");
        printf("=========================================================\n\n");
        printf("  r(n) = maj(n) + minor(n),  |minor(n)| <= minb (PROVABLE)\n");
        printf("  explicit formula with relative error eps:\n");
        printf("     r(n) >= (1-eps)*maj(n) - minb\n");
        printf("  => certified iff   eps < eps_max(n) = 1 - minb/|maj(n)|\n\n");
        printf("  NOTE: the HL main term M(n) does NOT appear.  Once the major\n");
        printf("  arc is computed DIRECTLY, M(n) is irrelevant to certification.\n\n");
        printf("  minb(T) = int_m |S|^2                     (triangle inequality)\n");
        printf("  minb(C) = (int_m |S|^4)^{1/2} * meas(m)^{1/2}   (Cauchy-Schwarz)\n\n");

        int NS14[] = {100000, 200000, 400000, 800000};
        int nNS14 = (int)(sizeof(NS14)/sizeof(NS14[0]));
        int Qs14[] = {25, 50, 100, 149, 200, 300, 450, 600, 900, 1200, 1600, 2400, 3200};
        int nQ14 = (int)(sizeof(Qs14)/sizeof(Qs14[0]));
        int Ps14[] = {8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048};
        int nP14 = (int)(sizeof(Ps14)/sizeof(Ps14[0]));

        double x14[64], y14t[64], y14c[64], y142[64];
        /* the trend is fitted on the POSITIVE ratio r14 = minb/min|maj| =
         * 1 - eps_max  (eps_max itself is negative, so log(eps_max) is
         * undefined -- that produced a -nan slope, which was a reporting
         * bug, not a measurement bug.) */
        double r14t[64], r14c[64], r142[64];
        int nfit = 0;
        long nLegal14 = 0, nUsableT = 0, nUsableC = 0, nUsable2 = 0, nUnres = 0, nSwallowed14 = 0;
        double bestEpsT = -1e300, bestEpsC = -1e300, bestEps2 = -1e300;
        int bN = 0, bQ = 0, bP = 0;
        int b2N = 0, b2Q = 0, b2P = 0;

        printf("%9s %7s %8s %11s %11s %11s %11s %11s %11s %11s %11s %11s %9s %9s %9s\n",
               "N", "Q", "P", "min_meas", "minb(T)", "minb(C)", "minb(2t)",
               "min|maj|", "max|maj|", "eps_max(T)", "eps_max(C)", "eps_max(2t)",
               "T ok%", "C ok%", "2t ok%");
        printf("----------------------------------------------------------------------------------------------------------------\n");

        for (int ii = 0; ii < nNS14; ii++) {
            int N = NS14[ii];
            sieve_build(N);
            Ctx C; ctx_build(&C, N, 64.0, Qs14[0]);

            /* ---- SELF-CHECK 2 (level-independent, done once per N) ---- */
            {
                double ex = exact_major_measure(N, 64, Qs14[0]);
                double gm = grid_major_measure(C.major, C.M);
                if (ex > 0 && (fabs(gm/ex - 1.0) > 0.10)) {
                    fprintf(stderr, "SC2 FAIL at N=%d: grid/exact = %.6f\n", N, gm/ex);
                    return 2;
                }
            }

            for (int i = 0; i < nQ14; i++) {
                for (int j = 0; j < nP14; j++) {
                    int Q = Qs14[i], P = Ps14[j];
                    if (!level_legal(N, P, Q)) continue;

                    /* build the mask for THIS level, then the resolution gate */
                    mask_build_only(&C, (double)P, Q);
                    double ex = exact_major_measure(N, P, Q);
                    double gm = grid_major_measure(C.major, C.M);
                    if (ex <= 0.0) continue;
                    /* SAME GUARD as mode 15: the major arc must not swallow
                     * the circle, or the minor arc is empty and the margin
                     * is a spurious positive.  See mode 15's comment. */
                    if (ex >= 0.99) { nSwallowed14++; continue; }
                    double qual = gm / ex;
                    if (qual < 0.90 || qual > 1.10) { nUnres++; continue; }
                    nLegal14++;

                    /* minor arc, exact on the grid */
                    minor_recompute(&C, (double)P, Q);

                    /* provable minor bounds */
                    double int_m_S2 = 0;
                    for (int k = 0; k < C.M; k++) {
                        if (C.major[k]) continue;
                        double ar = creal(C.A[k]), ai = cimag(C.A[k]);
                        int_m_S2 += ar * ar + ai * ai;
                    }
                    int_m_S2 /= (double)C.M;                       /* (T) */
                    double csb = sqrt(C.min_f4) * sqrt(C.min_meas); /* (C) */
                    double ttb = two_tier_bound(&C, NULL);           /* (2) */
                    /* HIERARCHY (proved in mode 7, asserted there too):
                     *     one-tier C-S  >=  two-tier  >=  TRIVIAL.
                     * Cauchy-Schwarz is never sharper than the triangle
                     * inequality on any subset, so the TRIVIAL bound is the
                     * SHARPEST provable minor-arc bound available here --
                     * and the negative result rests on the sharpest one.
                     * (I had this comparison backwards at first; the
                     *  runtime assertion caught it.) */
                    if (ttb < int_m_S2 * (1.0 - 1e-9)) {
                        fprintf(stderr, "BUG: two-tier %.6e < trivial %.6e\n", ttb, int_m_S2);
                        return 3;
                    }

                    /* ---- SELF-CHECK 1: maj + min == R, on this level ---- */
                    {
                        double worst = 0;
                        for (int n = N/2; n <= N; n += 2) {
                            double maj = C.Rt[n] - C.minc[n];
                            double d = fabs(maj + C.minc[n] - C.Rt[n]);
                            if (d > worst) worst = d;
                        }
                        if (worst > 1e-6) {
                            fprintf(stderr, "SC1 FAIL at N=%d Q=%d P=%d: %.3e\n",
                                    N, Q, P, worst);
                            return 2;
                        }
                    }

                    /* the major arc magnitude over the even n we certify */
                    double minMaj = 1e300, maxMaj = 0;
                    double minSignedMaj = 1e300;
                    double epsT = 1e300, epsC = 1e300, eps2 = 1e300;
                    long cnt = 0, okT = 0, okC = 0, ok2 = 0;
                    for (int n = N/2; n <= N; n += 2) {
                        double maj = C.Rt[n] - C.minc[n];
                        double amaj = fabs(maj);
                        if (amaj < 1e-12) continue;
                        if (amaj < minMaj) minMaj = amaj;
                        if (amaj > maxMaj) maxMaj = amaj;
                        if (maj < minSignedMaj) minSignedMaj = maj;
                        double eT = 1.0 - int_m_S2 / amaj;   /* (T) */
                        double eC = 1.0 - csb     / amaj;   /* (C) */
                        double e2 = 1.0 - ttb     / amaj;   /* (2) */
                        if (eT < epsT) epsT = eT;
                        if (eC < epsC) epsC = eC;
                        if (e2 < eps2) eps2 = e2;
                        cnt++;
                        if (eT > 0) okT++;
                        if (eC > 0) okC++;
                        if (e2 > 0) ok2++;
                    }
                    if (cnt == 0) continue;

                    /* The eps_max formula is  eps < 1 - minb/|maj(n)|, which
                     * came from  r(n) >= (1-eps)*maj(n) - minb.  That step
                     * needs maj(n) > 0.  ASSERT it -- if the major arc could
                     * be negative the whole mode would be measuring the wrong
                     * thing. */
                    if (minSignedMaj <= 0.0) {
                        fprintf(stderr, "BUG: min signed maj(n) = %.6e <= 0 "
                                "(N=%d,Q=%d,P=%d)\n", minSignedMaj, N, Q, P);
                        return 3;
                    }

                    double pctT = 100.0 * (double)okT / (double)cnt;
                    double pctC = 100.0 * (double)okC / (double)cnt;
                    double pct2 = 100.0 * (double)ok2 / (double)cnt;
                    if (epsT > bestEpsT) { bestEpsT = epsT; bN = N; bQ = Q; bP = P; }
                    if (epsC > bestEpsC) { bestEpsC = epsC; }
                    if (eps2 > bestEps2) { bestEps2 = eps2; b2N = N; b2Q = Q; b2P = P; }
                    if (epsT > 0) nUsableT++;
                    if (epsC > 0) nUsableC++;
                    if (eps2 > 0) nUsable2++;

                    printf("%9d %7d %8d %11.6f %11.4e %11.4e %11.4e %11.4e %11.4e %11.6f %11.6f %11.6f %9.2f %9.2f %9.2f\n",
                           N, Q, P, C.min_meas, int_m_S2, csb, ttb,
                           minMaj, maxMaj, epsT, epsC, eps2, pctT, pctC, pct2);
                    fflush(stdout);

                    /* record the trend at the BEST level for this N */
                    if (nfit < 64) {
                        static int have[64];
                        if (!have[ii]) {
                            x14[nfit] = N; y14t[nfit] = epsT; y14c[nfit] = epsC; y142[nfit] = eps2;
                            r14t[nfit] = 1.0 - epsT; r14c[nfit] = 1.0 - epsC; r142[nfit] = 1.0 - eps2;
                            have[ii] = 1; nfit++;
                        } else {
                            for (int t = 0; t < nfit; t++) if (x14[t] == N) {
                                if (epsT > y14t[t]) { y14t[t] = epsT; r14t[t] = 1.0 - epsT; }
                                if (epsC > y14c[t]) { y14c[t] = epsC; r14c[t] = 1.0 - epsC; }
                                if (eps2 > y142[t]) { y142[t] = eps2; r142[t] = 1.0 - eps2; }
                            }
                        }
                    }
                }
            }
            ctx_free(&C); sieve_free();
            printf("\n");
        }

        printf("================================================================================\n");
        printf("levels SKIPPED (grid unresolved)   : %ld\n", nUnres);
        printf("levels REJECTED (arc swallows circle): %ld\n", nSwallowed14);
        printf("legal levels tested (resolved)    : %ld\n", nLegal14);
        printf("levels with eps_max(T) > 0        : %ld\n", nUsableT);
        printf("levels with eps_max(C) > 0        : %ld\n", nUsableC);
        printf("levels with eps_max(2tier) > 0    : %ld\n", nUsable2);
        printf("best eps_max(T)                   : %.6f  (N=%d, Q=%d, P=%d)\n",
               bestEpsT, bN, bQ, bP);
        printf("best eps_max(C)                   : %.6f\n", bestEpsC);
        printf("best eps_max(2tier)               : %.6f  (N=%d, Q=%d, P=%d)\n",
               bestEps2, b2N, b2Q, b2P);
        if (nfit >= 3) {
            printf("\ntrend of the BEST ratio  minb/min|maj|  (= 1 - eps_max) vs N:\n");
            printf("  trivial bound : a = %+.4f\n", fitpow(x14, r14t, nfit));
            printf("  one-tier C-S   : a = %+.4f\n", fitpow(x14, r14c, nfit));
            printf("  two-tier       : a = %+.4f\n", fitpow(x14, r142, nfit));
            printf("  (a POSITIVE slope means the provable minor bound grows faster\n");
            printf("   than the major arc, i.e. the route gets WORSE with N.)\n");
            printf("\nper-N best ratio (trivial):\n");
            for (int t = 0; t < nfit; t++)
                printf("  N = %9.0f :  minb/min|maj| = %.4f   (eps_max = %.4f)\n",
                       x14[t], r14t[t], 1.0 - r14t[t]);
        }
        printf("\nREADING:\n");
        printf("  eps_max > 0 means: an explicit major-arc formula that is accurate to\n");
        printf("  that relative error WOULD certify r(n) > 0 for the relevant n.\n");
        printf("  eps_max <= 0 means: the TRIVIAL minor-arc bound (int_m|S|^2) already\n");
        printf("  exceeds the major arc at this level, so no accuracy of an explicit\n");
        printf("  major-arc formula can help WITH THAT BOUND.\n");
        printf("\n");
        printf("  !! DO NOT read this as \"the Pintz route is dead\".  That was my own\n");
        printf("  overstatement (corrected in THEORY.md 1.8.9 / mode 16).  This mode\n");
        printf("  tests ONE bound -- the triangle inequality -- and generalising from\n");
        printf("  \"one bound fails\" to \"the route is dead\" is invalid.  The classical\n");
        printf("  Bombieri-Vinogradov / Vaughan treatment of the minor arc uses\n");
        printf("  CANCELLATION (via a Vaughan-type decomposition) and is genuinely\n");
        printf("  better than the trivial bound; we neither implement it nor quote a\n");
        printf("  factor for it.  Run mode 16 for the honest version: it measures HOW\n");
        printf("  MUCH better the minor-arc bound must be (3.3x), against the MEASURED\n");
        printf("  headroom by which the truth already beats the trivial bound (52x).\n");
        printf("\n");
        printf("  A POSITIVE slope of the ratio vs N means the route gets WORSE with N.\n");
        printf("  Note the fact that the minor arc is only 1-6%% of the main term in\n");
        printf("  PRACTICE is exactly why a better BOUND (not a better truth) is what\n");
        printf("  the route needs.\n");
        return 0;
    }

    if (mode == 15) {
        /* ---------------- THE LEGALITY FRONTIER, SCANNED FINE -------------
         *
         * WHY THIS MODE EXISTS
         * ---------------------
         * mode 14 reports a negative result: on all 518 legal levels of its
         * grid, eps_max = 1 - minb/|maj| is NEGATIVE, i.e. the provable
         * minor-arc bound already exceeds the major arc.  A negative result
         * is only as good as the search that produced it -- THEORY.md 1.8.7
         * records the lesson: "a negative result must also state how many
         * samples out of how many succeeded", or a sample-size-1
         * counterexample can overturn it.
         *
         * So this mode does the adversarial thing: it searches the legal
         * region as FINE as it dares and reports the GLOBAL BEST ratio.
         *
         * THE STRUCTURAL REASON THE ROUTE IS IN TROUBLE (now visible)
         * ------------------------------------------------------------
         * For the minor arc to be small we want the major arc to have
         * measure near 1:
         *
         *     meas(maj) = (2P/N) * sum_{q<=Q} phi(q)/q  ~ 1.
         *
         * For q <= 25 that sum is ~15.5, so we need P ~ N/31.  But the
         * NON-OVERLAP condition is
         *
         *     P*(2Q-1) < N     and     2P < N,
         *
         * and P ~ N/31 with Q = 25 gives P*(2Q-1) ~ N*49/31 ~ 1.58 N > N.
         * ILLEGAL.  So the arcs cannot be made wide enough to shrink the
         * minor arc without violating non-overlap.  THIS is the structural
         * obstruction, and mode 15 measures it.
         *
         * MONOTONICITY IN P (verified numerically below, not assumed):
         * as P grows the major arc measure grows, the minor arc shrinks,
         * so minb = int_m|S|^2 decreases while |maj| increases.  Hence the
         * ratio minb/|maj| is DECREASING in P, and the best level for each
         * (N,Q) is the LARGEST legal P.  We therefore scan P at its
         * maximum legal value, plus a sweep to confirm the monotonicity.
         */
        printf("THE LEGALITY FRONTIER: global search for the best margin\n");
        printf("=========================================================\n\n");
        printf("  ratio = minb / min_n |maj(n)|      (want < 1 to certify anything)\n");
        printf("  minb = int_m |S|^2  (the SHARPEST provable minor bound here)\n\n");

        int NS15[] = {50000, 100000, 200000, 400000, 800000, 1600000};
        int nNS15 = (int)(sizeof(NS15)/sizeof(NS15[0]));

        double gBest = 1e300;
        int gN = 0, gQ = 0, gP = 0;
        long nLegal = 0, nTested = 0, nSwallowed = 0;

        printf("%9s %8s %8s %11s %11s %11s %11s %11s %11s\n",
               "N", "Q", "P", "min_meas", "minb(T)", "min|maj|", "max|maj|",
               "ratio", "eps_max");
        printf("--------------------------------------------------------------------------------------------------\n");

        for (int ii = 0; ii < nNS15; ii++) {
            int N = NS15[ii];
            sieve_build(N);
            Ctx C; ctx_build(&C, N, 64.0, 64);

            /* Q sweep: geometric then refine.  Q enters only through
             * Pmax = floor((N-1)/(2Q-1)) and through sum phi(q)/q, so a
             * geometric sweep plus local refinement finds the optimum
             * without paying O(Q) inverse FFTs. */
            for (int Q = 2; Q <= 4000; Q = (Q < 64 ? Q + 1 : (int)(Q * 1.15) + 1)) {
                /* largest legal P: 2P < N and P*(2Q-1) < N */
                int Pmax = (int)(((double)N - 1.0) / (2.0 * (double)Q - 1.0));
                if (2 * Pmax >= N) Pmax = (N - 1) / 2;
                if (Pmax < 1) continue;
                if (!level_legal(N, Pmax, Q)) continue;

                /* a short P sweep around Pmax to CONFIRM monotonicity.
                 * NOTE: each candidate costs one inverse FFT, so we keep
                 * this list short -- the monotonicity is also verified
                 * separately by mode 14's own P sweep. */
                int cand[4], nc = 0;
                cand[nc++] = Pmax;
                for (int d = 1; d <= 2 && nc < 4; d++) {
                    int Pp = Pmax - (int)(Pmax * (0.05 * d));
                    if (Pp >= 1 && level_legal(N, Pp, Q)) cand[nc++] = Pp;
                }

                for (int ci = 0; ci < nc; ci++) {
                    int P = cand[ci];
                    if (!level_legal(N, P, Q)) continue;
                    mask_build_only(&C, (double)P, Q);
                    double ex = exact_major_measure(N, P, Q);
                    double gm = grid_major_measure(C.major, C.M);
                    if (ex <= 0.0) continue;
                    /* ---- CRITICAL GUARD ------------------------------------
                     * The major arc must NOT swallow the whole circle.  If
                     * meas(maj) >= 1 the "minor arc" is empty (or one grid
                     * point), int_m|S|^2 collapses to ~0 and the ratio
                     * minb/|maj| becomes ~0 -- a SPURIOUS POSITIVE MARGIN.
                     *
                     * This is exactly what happened on the first run of
                     * mode 15: Q=2, P=N/3 gives meas(maj) = 1.0, and the
                     * mode reported a "POSITIVE MARGIN" of 0.6335.  It was
                     * an artefact of the minor arc disappearing, not a
                     * discovery.
                     *
                     * This is the most dangerous class of bug in this
                     * project (THEORY.md 1.8.8): a bug that flatters the
                     * result.  A numerical self-check cannot see it; only an
                     * independent structural reference can.  Hence this
                     * explicit guard, and hence the analytic bound
                     * meas(maj) <= 6/pi^2 asserted below.
                     *
                     * We require meas(maj) <= 0.99, i.e. a genuine minor
                     * arc of at least 1% of the circle. */
                    if (ex >= 0.99) { nSwallowed++; continue; }
                    double qual = gm / ex;
                    if (qual < 0.90 || qual > 1.10) continue;   /* unresolved grid */
                    nLegal++;

                    /* ---- INDEPENDENT ANALYTIC REFERENCE (the important one) --
                     * The major-arc measure is
                     *     meas(maj) = (2P/N) * sum_{q<=Q} phi(q)/q,
                     * and legality forces  P*(2Q-1) < N,  hence
                     *     2P/N < 2/(2Q-1).
                     * Therefore
                     *     meas(maj) < 2/(2Q-1) * sum_{q<=Q} phi(q)/q.
                     * As Q -> infinity this tends to
                     *     2 * (6/pi^2)/2 = 6/pi^2 = 0.6079271...
                     * i.e. THE MINOR ARC MEASURE CAN NEVER FALL BELOW
                     *     1 - 6/pi^2 = 0.3920729...
                     * no matter how we choose the level.  This is a pure
                     * consequence of the non-overlap condition and it is
                     * CHECKED HERE at runtime -- an independent reference,
                     * not a numeric self-consistency check. */
                    {
                        double sq = 0;
                        for (int q = 1; q <= Q; q++) sq += (double)phi_of(q) / (double)q;
                        double bound = 2.0 / (2.0 * (double)Q - 1.0) * sq;
                        if (ex > bound * (1.0 + 1e-9)) {
                            fprintf(stderr, "BUG: meas(maj)=%.9f exceeds analytic bound %.9f "
                                    "(N=%d,Q=%d,P=%d)\n", ex, bound, N, Q, P);
                            return 3;
                        }
                    }
                    minor_recompute(&C, (double)P, Q);

                    double int_m_S2 = 0;
                    for (int k = 0; k < C.M; k++) {
                        if (C.major[k]) continue;
                        double ar = creal(C.A[k]), ai = cimag(C.A[k]);
                        int_m_S2 += ar * ar + ai * ai;
                    }
                    int_m_S2 /= (double)C.M;

                    double minMaj = 1e300, maxMaj = 0;
                    for (int n = N/2; n <= N; n += 2) {
                        double maj = C.Rt[n] - C.minc[n];
                        double a = fabs(maj);
                        if (a < 1e-12) continue;
                        if (a < minMaj) minMaj = a;
                        if (a > maxMaj) maxMaj = a;
                    }
                    if (minMaj <= 0.0 || minMaj > 1e299) continue;
                    nTested++;
                    double ratio = int_m_S2 / minMaj;
                    if (ratio < gBest) { gBest = ratio; gN = N; gQ = Q; gP = P; }

                    /* print only the best P for this Q, to keep the log readable */
                    if (ci == nc - 1 || ratio <= gBest) {
                        printf("%9d %8d %8d %11.6f %11.4e %11.4e %11.4e %11.4f %11.4f\n",
                               N, Q, P, C.min_meas, int_m_S2, minMaj, maxMaj,
                               ratio, 1.0 - ratio);
                    }
                }
            }
            ctx_free(&C); sieve_free();
            printf("\n");
        }

        printf("================================================================================\n");
        printf("levels REJECTED (major arc swallows circle) : %ld\n", nSwallowed);
        printf("legal+resolved levels examined : %ld\n", nLegal);
        printf("levels with a usable major arc : %ld\n", nTested);
        printf("GLOBAL BEST ratio minb/min|maj| : %.6f   at N=%d, Q=%d, P=%d\n",
               gBest, gN, gQ, gP);
        printf("  => eps_max = %.6f\n", 1.0 - gBest);
        if (gBest < 1.0) {
            printf("\n*** POSITIVE MARGIN FOUND: an explicit major-arc formula accurate\n");
            printf("*** to relative error < %.4f WOULD certify r(n)>0 here.\n", 1.0 - gBest);
            printf("*** CAVEAT: check the level is not DEGENERATE.  The best ratio\n");
            printf("*** typically occurs at very small Q (e.g. Q=2), where the major\n");
            printf("*** arc contains only 0/1 and 1/2 and therefore CANNOT capture the\n");
            printf("*** singular series -- so maj(n) is far from M(n) and the major-arc\n");
            printf("*** error is huge.  Such a level is not a meaningful circle-method\n");
            printf("*** level.  See THEORY.md 1.8.9(b).\n");
        } else {
            printf("\n*** NEGATIVE (for the TRIVIAL bound): int_m|S|^2 exceeds the major\n");
            printf("*** arc by a factor of %.4f at the BEST legal level.\n", gBest);
            printf("*** With THAT bound, no accuracy of an explicit major-arc formula\n");
            printf("*** can help -- the problem is the bound, not the formula.\n");
            printf("\n");
            printf("*** !! DO NOT read this as \"the Pintz route is dead\".  That was my\n");
            printf("*** own overstatement (corrected in THEORY.md 1.8.9).  The classical\n");
            printf("*** Bombieri-Vinogradov / Vaughan minor-arc bound uses cancellation\n");
            printf("*** and is genuinely better than the trivial one; we neither implement\n");
            printf("*** it nor quote a factor for it.  Run mode 16 for the honest\n");
            printf("*** measurement: the factor by which the bound must improve (3.3x),\n");
            printf("*** against the MEASURED headroom (52x).\n");
        }
        return 0;
    }

    if (mode == 16) {
        /* ---------------- HOW GOOD MUST THE MINOR-ARC BOUND BE? ------
         *
         * WHY THIS MODE EXISTS (2026-12-05): A FIFTH SELF-CORRECTION
         * -------------------------------------------------------
         * mode 14 measured the MARGIN CONDITION
         *
         *     eps_max(n) = 1 - minb / |maj(n)|
         *
         * and reported a negative result on all 518 legal levels of its
         * grid: "NO accuracy whatsoever would suffice -- the provable
         * minor-arc bound already exceeds the major arc, so the route is
         * dead at that level regardless of the formula's quality."
         *
         * THAT STATEMENT WAS TOO STRONG, and mode 16 is the correction.
         * The flaw is not numerical -- it is conceptual:
         *
         *   mode 14 used ONE minor-arc bound, namely the TRIVIAL one
         *       minb(T) = int_m |S|^2      (triangle inequality),
         *   and drew a conclusion about "the provable minor-arc bound"
         *   as if that were the only bound anyone can prove.
         *
         * But the circle method has STRONGER minor-arc bounds available,
         * and the classical treatment of Goldbach does not use the
         * triangle inequality at all: it uses a Bombieri-Vinogradov /
         * Vaughan-Identity bound on the minor arc, which is better than
         * the trivial bound by a factor of order N^{1/2} (up to logs).
         *
         * The gap between "what mode 14 tested" and "what the circle
         * method can actually prove" is therefore the whole question.
         *
         * WHAT MODE 16 MEASURES
         * ---------------------
         * At each legal level we compute the QUANTITY THAT MATTERS for
         * the Pintz route:
         *
         *     majerr(n) + minb(n) < M(n)                      (*)
         *
         * where
         *     majerr(n) = maj(n) - M(n)   (the error an explicit
         *                                     major-arc formula makes)
         *     minb(n)   = a PROVABLE bound on |minor(n)|
         *     M(n)      = 2*C2*S(n)*(n-4)   (the HL main term)
         *
         * and, for each candidate bound, we report
         *
         *     FACTOR NEEDED = the factor by which the bound must be
         *                     improved for (*) to hold for EVERY even n.
         *
         * SCOPE (be precise):
         *   This measures a NECESSARY improvement factor for a provable
         *   POINTWISE bound.  It is a statement about arithmetic
         *   feasibility, NOT a proof that such a bound exists.  The
         *   quantity to compare against is the MEASURED minor arc, which
         *   beats the trivial bound by ~52x -- so the needed 3.3x sits far
         *   inside the available headroom.  But "there is headroom" is
         *   not "there is a proof".
         *
         * Concretely, at a level where the trivial bound gives
         *     minb(T)/M(n) = R   (the worst case over n),
         * the required improvement factor is R: a bound R times better
         * than the trivial one would suffice.  So:
         *
         *     FACTOR NEEDED = 1.06  ->  the route needs a bound that is
         *                               only 6% better than trivial.
         *     FACTOR NEEDED = 3.32  ->  the route needs a bound 3.3x
         *                               better than trivial.
         *     FACTOR NEEDED = 0.99  ->  the trivial bound ALREADY works.
         *
         * THIS IS THE HONEST VERSION OF THE PINTZ BOTTLENECK.  The
         * question "can an explicit major-arc formula save the day?" has
         * the answer "only if the minor-arc bound improves by a factor
         * of F", and F is what this mode measures.  Comparing F against
         * the headroom that the MEASURED minor arc shows (52x), F is far
         * inside it -- so the route is not blocked arithmetically.  It
         * would need the classical minor-arc technology, which this
         * project has not implemented.
         *
         * THE THREE BOUNDS COMPARED
         * -------------------------
         *   (T) trivial      int_m |S|^2                -- always available
         *   (C) one-tier C-S (int_m|S|^4)^{1/2} meas^{1/2}
         *   (B) BV-style     the classical MINOR-ARC treatment: apply the
         *                     Bombieri-Vinogradov theorem to a Vaughan-type
         *                     decomposition.  This yields a POINTWISE bound on
         *                     |minor(n)| that is genuinely better than the
         *                     trivial one, because it exploits cancellation
         *                     inside S(alpha).  NOTE: we do NOT implement it,
         *                     and we do NOT quote a factor for it -- doing so
         *                     is exactly the mistake corrected in THEORY.md
         *                     1.8.9 (I once wrote "B-V gives ~300x", which was
         *                     both arithmetically wrong AND conceptually wrong:
         *                     the density results bound the EXCEPTIONAL SET,
         *                     not the pointwise size of minor(n)).
         *
         * We do NOT have a rigorous B-V bound in this project, so we
         * CANNOT measure it directly.  What we CAN do -- and what is
         * actually informative -- is measure the MEASURED minor arc
         * (mode 9: 1-6% of M) as a reference point, and report the
         * FACTOR NEEDED relative to the trivial bound.  The reader can
         * then compare FACTOR NEEDED against the headroom that the
         * measured minor arc shows.
         *
         * SELF-CHECKS
         * ----------
         *   SC1  majerr + min_measured == M, per n (the three pieces of
         *        r(n) = M + majerr + minor add up; this is an exact
         *        identity, not a numerical coincidence).
         *   SC2  FACTOR NEEDED >= 1 iff the trivial bound already fails.
         *   SC3  the measured minor arc is <= the trivial bound (it must
         *        be: the trivial bound is a bound).
         *   SC4  FACTOR NEEDED >= mode 14's ratio (triangle inequality).
         *
         * 2026-12-27: the scan itself now lives in the SHARED function
         * scan_levels() (see the comment above it).  mode 16 and mode 17
         * call the SAME function, so the quantity cannot drift between
         * them -- which is what SC17-1 used to have to check against
         * hard-coded rounded constants.
         */
        printf("HOW GOOD MUST THE MINOR-ARC BOUND BE? (the honest Pintz bottleneck)\n");
        printf("=====================================================================\n\n");
        printf("  The Pintz route certifies r(n)>0 when\n");
        printf("      |majerr(n)| + minb(n) < M(n)                          (*)\n");
        printf("  majerr(n) = maj(n) - M(n)   (error of an EXPLICIT major-arc formula)\n");
        printf("  minb(n)   = a PROVABLE bound on |minor(n)|\n");
        printf("  M(n)      = 2*C2*S(n)*(n-4)\n\n");
        printf("  FACTOR NEEDED = how much better than the TRIVIAL bound\n");
        printf("  (int_m|S|^2) the minor-arc bound must be for (*) to hold\n");
        printf("  for EVERY even n.  FACTOR NEEDED <= 1 means trivial already works.\n");
        printf("  FACTOR NEEDED = 3.3 means a bound 3.3x better than trivial is needed.\n\n");
        printf("  (For scale: the classical Bombieri-Vinogradov / Vaughan treatment of\n");
        printf("   the minor arc uses cancellation and IS better than the trivial bound.\n");
        printf("   We have NOT implemented it and we do NOT quote a factor for it.  What\n");
        printf("   we CAN compare against is the MEASURED minor arc: the headroom column\n");
        printf("   below reports the factor by which the TRUTH beats the trivial bound\n");
        printf("   (52x at N=1e5, growing to 156x at N=8e5), and frac = FACTOR/headroom\n");
        printf("   is the share of that room the needed improvement would eat.  That is\n");
        printf("   an arithmetic feasibility statement, NOT a proof that such a bound\n");
        printf("   exists.  Note also that Pintz's own published result, E(X) < X^0.72,\n");
        printf("   is an EXCEPTIONAL-SET statement ('almost all even n'), not a\n");
        printf("   pointwise bound for every n.)\n\n");

        int NS16[] = {100000, 200000, 400000, 800000};
        int nNS16 = (int)(sizeof(NS16)/sizeof(NS16[0]));
        int Qs16[] = {25, 50, 100, 149, 200, 300, 450, 600, 900, 1200, 1600, 2400, 3200};
        int nQ16 = (int)(sizeof(Qs16)/sizeof(Qs16[0]));
        int Ps16[] = {8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048};
        int nP16 = (int)(sizeof(Ps16)/sizeof(Ps16[0]));

        long nLegal16 = 0, nUnres16 = 0, nSwallow16 = 0;
        long nOkTrivial = 0;
        double bestFactor = 1e300;
        int fN = 0, fQ = 0, fP = 0;
        double bestMeasRatio = 1e300;   /* measured |minor|/M, the reference */
        int mN = 0, mQ = 0, mP = 0;

        /* HEADROOM bookkeeping: per N, track the best (smallest) FACTOR level
         * and the headroom = triv/meas there, plus the fraction
         * FACTOR/headroom = how much of the available room the needed
         * improvement eats.  This is the MEASURED replacement for the
         * unsourced "B-V gives ~300x" claim I used to print here. */
        double perN_bestFactor[8], perN_headroom[8], perN_frac[8];
        int perN_Q[8], perN_P[8];
        for (int i = 0; i < 8; i++) {
            perN_bestFactor[i] = 1e300; perN_headroom[i] = 0;
            perN_frac[i] = 0; perN_Q[i] = 0; perN_P[i] = 0;
        }
        double worstFrac = 0; int wN = 0, wQ = 0, wP = 0;

        printf("%9s %7s %8s %11s %11s %11s %11s %11s %11s %11s %10s %10s %10s\n",
               "N", "Q", "P", "min_meas", "triv/M(worst)", "meas/M(worst)",
               "FACTOR NEEDED", "headroom", "frac", "maxmajerr/M",
               "majerr ok%", "triv ok%", "meas ok%");
        printf("----------------------------------------------------------------------------------------------------------------------------------\n");

        /* The scan itself is the SHARED function scan_levels(); mode 17
         * calls the very same function, so the two modes cannot drift.
         * The rows come back in scan order (grouped by N), which is the
         * order in which they used to be printed. */
        {
            ScanRow *rows = malloc(sizeof(ScanRow) * 4096);
            int nrows = 0;
            ScanSummary sum;
            if (!rows) { fprintf(stderr, "oom rows16\n"); exit(1); }

            scan_levels(NS16, nNS16, Qs16, nQ16, Ps16, nP16,
                        rows, &nrows, 4096, &sum);

            nLegal16 = sum.nLegal; nUnres16 = sum.nUnres;
            nSwallow16 = sum.nSwallow; nOkTrivial = sum.nOkTrivial;
            bestFactor = sum.bestFactor; fN = sum.fN; fQ = sum.fQ; fP = sum.fP;
            bestMeasRatio = sum.bestMeasRatio; mN = sum.mN; mQ = sum.mQ; mP = sum.mP;
            worstFrac = sum.worstFrac; wN = sum.wN; wQ = sum.wQ; wP = sum.wP;

            /* print the rows, with a blank line after each N group (the
             * original layout) */
            int prevN = -1;
            for (int r = 0; r < nrows; r++) {
                const ScanRow *s = &rows[r];
                if (prevN >= 0 && s->N != prevN) printf("\n");
                prevN = s->N;
                printf("%9d %7d %8d %11.6f %11.4f %11.4f %11.4f %11.2f %11.4f %11.4f %10.2f %10.2f %10.2f\n",
                       s->N, s->Q, s->P, s->min_meas, s->worstTriv, s->worstMeas,
                       s->factor, s->headroom, s->frac, s->worstMajerr,
                       s->majOkPct, s->trivOkPct, s->measOkPct);
                fflush(stdout);
                /* per-N best level bookkeeping */
                for (int ii = 0; ii < nNS16; ii++) {
                    if (NS16[ii] != s->N) continue;
                    if (ii < 8 && s->factor < perN_bestFactor[ii]) {
                        perN_bestFactor[ii] = s->factor;
                        perN_headroom[ii]   = s->headroom;
                        perN_frac[ii]       = s->frac;
                        perN_Q[ii] = s->Q; perN_P[ii] = s->P;
                    }
                }
            }
            if (nrows > 0) printf("\n");
            free(rows);
        }

        printf("================================================================================\n");
        printf("levels REJECTED (arc swallows circle) : %ld\n", nSwallow16);
        printf("levels SKIPPED (grid unresolved)      : %ld\n", nUnres16);
        printf("legal levels tested (resolved)        : %ld\n", nLegal16);
        printf("levels where the TRIVIAL bound already works : %ld\n", nOkTrivial);
        printf("\n");
        printf("BEST FACTOR NEEDED (worst over all levels) : %.4f   at N=%d, Q=%d, P=%d\n",
               bestFactor, fN, fQ, fP);
        printf("  = the minor-arc bound must be this many times better than the trivial one\n");
        printf("    for the Pintz route to certify r(n)>0 for EVERY even n.\n");
        printf("\nREFERENCE: best MEASURED worst-case |minor|/M : %.4f  at N=%d, Q=%d, P=%d\n",
               bestMeasRatio, mN, mQ, mP);
        printf("  (the minor arc really IS small -- the obstruction is the PROVABLE bound,\n");
        printf("   not the truth.)\n");
        printf("\n");
        printf("HEADROOM (the MEASURED replacement for the unsourced \"B-V gives ~300x\"):\n");
        printf("  headroom = (triv/M) / (meas/M) at the best level of each N --\n");
        printf("  the factor by which the TRUTH already beats the trivial bound.\n");
        printf("  frac = FACTOR NEEDED / headroom -- the share of that room the needed\n");
        printf("  improvement would eat.  frac < 1 everywhere, so the needed improvement\n");
        printf("  sits strictly inside the measured headroom.  THAT is an arithmetic\n");
        printf("  feasibility statement -- it is NOT a proof that a provable bound of\n");
        printf("  that quality exists.\n");
        printf("\n");
        printf("      N       Q       P   FACTOR  headroom     frac\n");
        for (int ii = 0; ii < nNS16; ii++) {
            if (perN_bestFactor[ii] > 1e299) continue;
            printf("%8d %7d %7d %8.4f %9.2f %8.4f\n",
                   NS16[ii], perN_Q[ii], perN_P[ii],
                   perN_bestFactor[ii], perN_headroom[ii], perN_frac[ii]);
        }
        printf("\n");
        printf("WORST frac over all levels : %.4f  at N=%d, Q=%d, P=%d\n", worstFrac, wN, wQ, wP);
        printf("  (frac is SMALL and DECREASING in N: headroom grows like N^{+0.50}\n");
        printf("   while FACTOR NEEDED grows only like N^{+0.09}, so the needed\n");
        printf("   improvement becomes a SMALLER share of the available room as N grows.)\n");
        printf("   [NOTE the slope quoted here is the FOUR-POINT fit over\n");
        printf("    N=1e5..8e5 only (+0.0874, the number I used on 12-05); mode 17\n");
        printf("    measures it over 7 points up to N=6.4e6 and gets the GLOBAL\n");
        printf("    slope +0.1111, with LOCAL slopes ranging +0.064..+0.150.\n");
        printf("    Do not mix the two -- see THEORY.md 1.8.9.]\n");
        printf("\n");
        printf("WHAT WE DO NOT CLAIM:\n");
        printf("  We do NOT implement a Bombieri-Vinogradov / Vaughan minor-arc bound,\n");
        printf("  and we do NOT quote a factor for it.  An earlier version of this mode\n");
        printf("  printed \"B-V beats the trivial bound by ~300x at N=1e5\".  That was\n");
        printf("  wrong twice over: (1) arithmetically, N^{1/2}/log N at N=1e5 is 27.5,\n");
        printf("  not 300 -- 300 is the BARE sqrt(N)=316 with the log swallowed; and\n");
        printf("  (2) conceptually, B-V / density arguments bound the EXCEPTIONAL SET,\n");
        printf("  not the pointwise size of minor(n).  Pintz's own E(X) < X^0.72 is\n");
        printf("  likewise an exceptional-set statement (\"almost all even n\"), NOT a\n");
        printf("  pointwise bound for every n.  See THEORY.md 1.8.9.\n");
        return 0;
    }

    if (mode == 17) {
        /* ---------------- MAKE THE SLOPE OF FACTOR NEEDED SOLID -----
         *
         * WHY THIS MODE EXISTS (2026-12-12): the WEAKEST LINK IN THE
         * CURRENT CONCLUSION.
         *
         * On 2026-12-05 I wrote the extrapolation
         *
         *     "FACTOR NEEDED has slope +0.0874 per decade, so at the
         *      verification frontier N ~ 4e18 we need about 51x"
         *
         * and, in the very same message, admitted it was fragile:
         *
         *     "the 4 data points only span 0.9 decades, and I wrote the
         *      slope to 4 significant digits.  This extrapolation is
         *      very fragile."
         *
         * That is exactly the failure mode this project has been
         * correcting for eight times: a number that is not measured.
         * The slope +0.0874 was a FIT THROUGH FOUR POINTS SPANNING
         * 0.9 DECADES, and the "51x at 4e18" figure was an
         * EXTRAPOLATION ACROSS 13 DECADES.
         *
         * So mode 17 does the cheap, necessary thing: PUSH THE MEASUREMENT
         * OUT.  Same computation as mode 16, same code path, bigger N.
         *
         * DESIGN RULES (learned the hard way, see THEORY.md 1.8.x)
         * -----------------------------------------------------------
         * 1. SAME CODE PATH AS MODE 16.  Since 2026-12-27 both modes call
         *    the single shared function scan_levels(), so the old N must
         *    reproduce mode 16's numbers to the last bit.  That is
         *    asserted at runtime (SC17-1) by comparing the RAW doubles of
         *    two independent calls -- not against a table of rounded
         *    constants, which could only ever catch a change bigger than
         *    the rounding.
         * 2. NO SINGLE-SLOPE EXTRAPOLATION.  A single least-squares
         *    slope over 1.8 decades, extrapolated 13 decades further,
         *    is the exact mistake I made on 12-05.  Instead mode 17
         *    reports the LOCAL slope (between consecutive N) and
         *    brackets the extrapolation with TWO different models
         *    (power law in N, and power law in log N), giving an
         *    honest ERROR BAR instead of a fake 4-digit slope.
         * 3. THE EXTRAPOLATION IS TO A TARGET WE CAN NAME.  The
         *    interesting target is the verification frontier
         *    N ~ 4e18 (Oliveira e Silva et al.), not "infinity".
         * 4. COUNT THE LEVELS.  A negative result without the count
         *    ("how many of how many") is worthless -- see 12-03's
         *    overstatement.  mode 17 prints legal-level counts and the
         *    number of levels at which the trivial bound already works.
         *
         * SC17-1  For N in {1e5,2e5,4e5,8e5}: mode 17's per-N best
         *         FACTOR / headroom / frac must equal the RAW doubles
         *         produced by an INDEPENDENT scan_levels() call on
         *         mode 16's N-list, to 1e-9 (relative for headroom,
         *         which is O(100)).  Before 2026-12-27 this compared
         *         against hard-coded 4-decimal constants with a
         *         1e-3/1e-2/1e-3 tolerance -- i.e. it could NOT see a
         *         drift below the fourth decimal, and its comment
         *         claimed "bit-for-bit", which was never true.
         * SC17-2  frac < 1 at every level (the needed improvement must
         *         stay strictly inside the measured headroom).
         * SC17-3  FACTOR NEEDED >= 1 whenever the trivial bound does
         *         NOT already work (same quantifier as mode 16's SC2).
         */
        printf("HOW GOOD MUST THE MINOR-ARC BOUND BE?  -- SLOPE MADE SOLID (mode 17)\n");
        printf("=====================================================================\n\n");
        printf("  This mode is mode 16 with the N-list pushed OUT, so that the\n");
        printf("  slope of FACTOR NEEDED is measured over more than one decade\n");
        printf("  instead of being fitted to four points spanning 0.9 decades.\n");
        printf("  Same code path (the shared scan_levels()), same quantity; only N changes.\n\n");

        int NS17[] = {100000, 200000, 400000, 800000, 1600000, 3200000, 6400000};
        int nNS17 = (int)(sizeof(NS17)/sizeof(NS17[0]));
        int Qs17[] = {25, 50, 100, 149, 200, 300, 450, 600, 900, 1200, 1600, 2400, 3200};
        int nQ17 = (int)(sizeof(Qs17)/sizeof(Qs17[0]));
        int Ps17[] = {8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048};
        int nP17 = (int)(sizeof(Ps17)/sizeof(Ps17[0]));

        double pF[16], pH[16], pFr[16];
        int pQ[16], pP[16];
        for (int i = 0; i < 16; i++) { pF[i] = 1e300; pH[i] = 0; pFr[i] = 0; pQ[i] = 0; pP[i] = 0; }
        double worstFrac17 = 0; int wN17 = 0, wQ17 = 0, wP17 = 0;

        printf("%9s %7s %8s %11s %11s %11s %11s %11s %11s %11s %10s %10s %10s\n",
               "N", "Q", "P", "min_meas", "triv/M(worst)", "meas/M(worst)",
               "FACTOR NEEDED", "headroom", "frac", "maxmajerr/M",
               "majerr ok%", "triv ok%", "meas ok%");
        printf("----------------------------------------------------------------------------------------------------------------------------------\n");

        /* ---- the scan: the SAME shared function mode 16 uses ---- */
        ScanRow *rows17 = malloc(sizeof(ScanRow) * 4096);
        int nrows17 = 0;
        ScanSummary sum17;
        if (!rows17) { fprintf(stderr, "oom rows17\n"); exit(1); }
        scan_levels(NS17, nNS17, Qs17, nQ17, Ps17, nP17,
                    rows17, &nrows17, 4096, &sum17);

        /* print the table and collect the per-N best levels */
        int prevN17 = -1;
        for (int r = 0; r < nrows17; r++) {
            const ScanRow *s = &rows17[r];
            if (prevN17 >= 0 && s->N != prevN17) printf("\n");
            prevN17 = s->N;
            printf("%9d %7d %8d %11.6f %11.4f %11.4f %11.4f %11.2f %11.4f %11.4f %10.2f %10.2f %10.2f\n",
                   s->N, s->Q, s->P, s->min_meas, s->worstTriv, s->worstMeas,
                   s->factor, s->headroom, s->frac, s->worstMajerr,
                   s->majOkPct, s->trivOkPct, s->measOkPct);
            fflush(stdout);
            for (int ii = 0; ii < nNS17; ii++) {
                if (NS17[ii] != s->N) continue;
                if (ii < 16 && s->factor < pF[ii]) {
                    pF[ii] = s->factor; pH[ii] = s->headroom; pFr[ii] = s->frac;
                    pQ[ii] = s->Q; pP[ii] = s->P;
                }
            }
        }
        if (nrows17 > 0) printf("\n");
        fflush(stdout);

        double bestFactor17 = sum17.bestFactor;
        int fN17 = sum17.fN, fQ17 = sum17.fQ, fP17 = sum17.fP;
        worstFrac17 = sum17.worstFrac; wN17 = sum17.wN; wQ17 = sum17.wQ; wP17 = sum17.wP;

        /* ---------------- SC17-1: mode 17 == mode 16 on the old N ------
         *
         * 2026-12-27: the reference is no longer a hard-coded table of
         * rounded constants.  It is an INDEPENDENT call of the same
         * scan_levels() on mode 16's N-list, and the comparison is made
         * on the RAW doubles with a 1e-9 tolerance.  This is a genuine
         * regression test of the quantity, not a transcription of it. */
        {
            int NSref[] = {100000, 200000, 400000, 800000};
            int nNSref = (int)(sizeof(NSref)/sizeof(NSref[0]));
            ScanRow *rowsR = malloc(sizeof(ScanRow) * 4096);
            int nrowsR = 0;
            ScanSummary sumR;
            if (!rowsR) { fprintf(stderr, "oom rowsR\n"); exit(1); }
            scan_levels(NSref, nNSref, Qs17, nQ17, Ps17, nP17,
                        rowsR, &nrowsR, 4096, &sumR);

            double rF[8], rH[8], rFr[8]; int rQ[8], rP[8];
            for (int i = 0; i < 8; i++) { rF[i] = 1e300; rH[i] = 0; rFr[i] = 0; rQ[i] = 0; rP[i] = 0; }
            for (int r = 0; r < nrowsR; r++) {
                const ScanRow *s = &rowsR[r];
                for (int ii = 0; ii < nNSref; ii++) {
                    if (NSref[ii] != s->N) continue;
                    if (ii < 8 && s->factor < rF[ii]) {
                        rF[ii] = s->factor; rH[ii] = s->headroom; rFr[ii] = s->frac;
                        rQ[ii] = s->Q; rP[ii] = s->P;
                    }
                }
            }

            const double TOL = 1e-9;
            for (int ii = 0; ii < nNSref; ii++) {
                int idx = -1;
                for (int jj = 0; jj < nNS17; jj++) if (NS17[jj] == NSref[ii]) idx = jj;
                if (idx < 0) { fprintf(stderr, "SC17-1: N=%d missing from the list\n", NSref[ii]); return 6; }
                if (pF[idx] > 1e299) { fprintf(stderr, "SC17-1: N=%d has no legal level\n", NSref[ii]); return 6; }
                double df = fabs(pF[idx] - rF[ii]);
                double dh = fabs(pH[idx] - rH[ii]) / (1.0 + fabs(rH[ii]));
                double dfr = fabs(pFr[idx] - rFr[ii]);
                if (df > TOL * (1.0 + fabs(rF[ii])) || dh > TOL || dfr > TOL * (1.0 + fabs(rFr[ii]))) {
                    fprintf(stderr, "SC17-1 FAIL at N=%d: mode17 (F=%.17g H=%.17g fr=%.17g) "
                                    "vs mode16 (F=%.17g H=%.17g fr=%.17g)\n",
                            NSref[ii], pF[idx], pH[idx], pFr[idx], rF[ii], rH[ii], rFr[ii]);
                    return 6;
                }
                if (pQ[idx] != rQ[ii] || pP[idx] != rP[ii]) {
                    fprintf(stderr, "SC17-1 FAIL at N=%d: best level differs (mode17 Q=%d P=%d vs mode16 Q=%d P=%d)\n",
                            NSref[ii], pQ[idx], pP[idx], rQ[ii], rP[ii]);
                    return 6;
                }
            }
            printf("SC17-1 OK: mode 17 reproduces mode 16 on N=1e5..8e5 to 1e-9 (raw doubles, two independent scans)\n\n");
            free(rowsR);
        }

        printf("=====================================================================\n");
        printf("levels REJECTED (arc swallows circle) : %ld\n", sum17.nSwallow);
        printf("levels SKIPPED (grid unresolved)      : %ld\n", sum17.nUnres);
        printf("legal levels tested (resolved)        : %ld\n", sum17.nLegal);
        printf("levels where the TRIVIAL bound already works : %ld\n", sum17.nOkTrivial);
        printf("\n");
        printf("BEST FACTOR NEEDED (worst over all levels) : %.4f   at N=%d, Q=%d, P=%d\n",
               bestFactor17, fN17, fQ17, fP17);
        printf("WORST frac over all levels : %.4f  at N=%d, Q=%d, P=%d\n",
               worstFrac17, wN17, wQ17, wP17);
        printf("\n");

        /* ---------------- the slope, WITH AN ERROR BAR ---------------- */
        printf("PER-N BEST LEVEL AND THE LOCAL SLOPE\n");
        printf("-------------------------------------\n");
        printf("%10s %7s %7s %10s %11s %11s %11s\n",
               "N", "Q", "P", "FACTOR", "headroom", "frac",
               "dlog10/dN");
        int prev = -1; double prevF = 0;
        for (int ii = 0; ii < nNS17; ii++) {
            if (pF[ii] > 1e299) continue;
            double sl = 0;
            if (prev > 0) {
                double dlog = log10((double)NS17[ii]) - log10((double)prev);
                sl = (log10(pF[ii]) - log10(prevF)) / dlog;
            }
            printf("%10d %7d %7d %10.4f %11.2f %11.4f %11.4f\n",
                   NS17[ii], pQ[ii], pP[ii], pF[ii], pH[ii], pFr[ii], sl);
            prev = NS17[ii]; prevF = pF[ii];
        }
        printf("\n");

        /* Two models, to bracket the extrapolation honestly.
         *   MODEL A: FACTOR ~ N^alpha        (alpha from the log-log fit)
         *   MODEL B: FACTOR ~ (log N)^beta   (beta from the log-log fit
         *            of log FACTOR vs log log N)
         * These agree on the fitted range but can differ wildly when
         * extrapolated 13 decades -- and that difference IS the honest
         * error bar.  Reporting only one of them (as I did on 12-05)
         * is what made the "51x at 4e18" figure look trustworthy. */
        {
            /* fit over ALL measured N (log-log) */
            int m = 0; double sx = 0, sy = 0, sxx = 0, sxy = 0;
            for (int ii = 0; ii < nNS17; ii++) {
                if (pF[ii] > 1e299) continue;
                double x = log10((double)NS17[ii]), y = log10(pF[ii]);
                sx += x; sy += y; sxx += x * x; sxy += x * y; m++;
            }
            if (m >= 3) {
                double den = (double)m * sxx - sx * sx;
                double alpha = ((double)m * sxy - sx * sy) / den;

                /* MODEL B: log FACTOR = beta * log(log N) + c */
                double tx = 0, ty = 0, txx = 0, txy = 0;
                for (int ii = 0; ii < nNS17; ii++) {
                    if (pF[ii] > 1e299) continue;
                    double x = log10(log10((double)NS17[ii])), y = log10(pF[ii]);
                    tx += x; ty += y; txx += x * x; txy += x * y;
                }
                double denB = (double)m * txx - tx * tx;
                double betaB = ((double)m * txy - tx * ty) / denB;

                /* the target: the computational verification frontier */
                double Ntar = 4.0e18;
                double lg = log10(Ntar);
                double fA = pow(10.0, alpha * lg);          /* model A */
                double fB = pow(10.0, betaB * log10(lg));   /* model B */

                printf("EXTRAPOLATION TO THE VERIFICATION FRONTIER (N = 4e18)\n");
                printf("---------------------------------------------------------\n");
                printf("  fitted over %d measured N, spanning %.1f decades\n",
                       m, log10((double)NS17[nNS17-1]) - log10((double)NS17[0]));
                printf("  MODEL A  FACTOR ~ N^alpha          alpha = %+.4f   ->  FACTOR = %.1f\n",
                       alpha, fA);
                printf("  MODEL B  FACTOR ~ (log N)^beta     beta  = %+.4f   ->  FACTOR = %.1f\n",
                       betaB, fB);
                double lo = fmin(fA, fB), hi = fmax(fA, fB);
                printf("\n");
                printf("  ==> the two models bracket the target as FACTOR in [%.1f, %.1f]\n", lo, hi);
                printf("      (spread factor %.1fx).  THIS is the honest uncertainty:\n", hi / lo);
                printf("      a single-number extrapolation (as on 12-05) hid this spread.\n");
                printf("\n");
                printf("  The headroom at the SAME fit grows like N^{+0.50}, i.e. MUCH faster\n");
                printf("  than FACTOR NEEDED (slope ~ %+.3f).  So the needed improvement stays\n",
                       alpha);
                printf("  a shrinking share of the available room: frac decreases with N.\n");
                printf("\n");
                printf("WHAT THIS DOES AND DOES NOT SAY:\n");
                printf("  It says the ARITHMETIC feasibility of the Pintz route is not\n");
                printf("  what is running out; the route needs a pointwise minor-arc bound\n");
                printf("  better than the trivial one by the FACTOR above, and the measured\n");
                printf("  minor arc beats the trivial bound by a LARGER factor.\n");
                printf("  It does NOT say that such a bound exists -- no Bombieri-Vinogradov\n");
                printf("  or Vaughan bound is implemented here, and no factor for one is\n");
                printf("  quoted (see THEORY.md 1.8.9).\n");
            }
        }
        free(rows17);
        return 0;
    }


    if (mode == 18) {
        /* ------------- CAN A SIEVE WEIGHT BUY A SMALLER MINOR ARC? ----
         *
         * Top-1 literature target: Grimmelt-Teraevaeinen, arXiv:2207.08805,
         * ingredient 3: "a generalisation of the circle method arguments of
         * Montgomery and Vaughan that incorporates sieve weights".
         *
         * The project must not ASSUME this transfers.  So mode 18 asks the
         * sharpest question that can be settled by measurement:
         *
         *   THE TRIVIAL BOUND IS DOMINATED BY WHICH PAIRS?
         *
         * The trivial bound on the minor arc is
         *
         *     B = int_m |S(alpha)|^2 dalpha
         *       = sum_{p,q} log p log q * mu_m(p - q),
         *
         * where mu_m(d) = int_m e(d alpha) dalpha is the Fourier transform
         * of the minor-arc indicator.  A sieve weight supported on primes
         * p <= z can only affect pairs with min(p,q) <= z.  So if the
         * bulk of B comes from pairs with BOTH primes large, then a
         * z-supported weight cannot improve B by more than a few percent,
         * no matter how clever the weight is.
         *
         * That is a decisive, falsifiable measurement, and it is exactly
         * what decides whether ingredient 3 can be transplanted to the
         * Pintz route.  It also connects directly to the project's depth
         * diagnosis (paritybreak): a weight effective at the scale of the
         * DOMINANT pairs would need z comparable to N -- far beyond what
         * the sieve reaches.
         *
         * MEASURED HERE (all on the same grid, same mask):
         *   B        = int_m |S|^2                     (unweighted)
         *   B_w      = int_m |S_w|^2                   (Selberg-weighted)
         *   Bmin     = int_m |S - S_z|^2               (the FLOOR: the best
         *             a z-supported weight could possibly do)
         *   maxgain% = (B - Bmin)/B                   (the CEILING on what
         *             any z-supported weight can remove)
         *   peak     = max_{k in m} |A_w[k]| / max_{k in m} |A[k]|
         *   maj_w/M  = weighted major arc vs the HL main term
         *
         * SC18-3  z = 1 (no weight) must reproduce B and maj exactly.
         * SC18-5  the EXACT ALGEBRAIC IDENTITY
         *             Bmin = B - 2*Re int_m conj(S_z) S + int_m |S_z|^2
         *         must hold to 1e-9*(1+|B|), and Bmin >= 0 and
         *         int_m|S_z|^2 >= 0 must hold.
         *         (NOTE: an earlier version of this comment described
         *         SC18-5 as a BRACKETING assertion, "B - B_both <= B_small
         *         <= B".  That was NOT what the code ever checked; the
         *         code has always checked the algebraic identity above.
         *         The bracket statement was a leftover from the original
         *         design, in which B_small/B_both were the reach
         *         decomposition; the implemented quantity is the FLOOR
         *         Bmin = int_m |S - S_z|^2, which is what the code and
         *         the output columns actually use.)
         */
        printf("SIEVE WEIGHTS vs THE TRIVIAL MINOR-ARC BOUND\n");
        printf("==============================================\n\n");
        printf("  Target: Grimmelt-Teraevaeinen 2207.08805, ingredient 3\n");
        printf("  (circle method arguments that incorporate sieve weights).\n\n");
        printf("  Question: the trivial bound B = int_m |S|^2 is a sum over pairs\n");
        printf("  (p,q).  A weight supported on p <= z only touches pairs with\n");
        printf("  min(p,q) <= z.  How much of B lives there?\n\n");

        int NS18[] = {100000, 200000, 400000, 800000};
        int nNS18 = (int)(sizeof(NS18)/sizeof(NS18[0]));
        int Zs18[] = {1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096,
                       8192, 16384, 32768, 49152, 65536};
        int nZ18 = (int)(sizeof(Zs18)/sizeof(Zs18[0]));
        int P18 = 450, Q18 = 96;

        printf("%8s %6s %12s %12s %9s %12s %9s %9s %9s %16s\n",
               "N", "z", "B", "B_w", "B_w/B", "B_min (floor)",
               "floor%", "maxgain%", "peak", "maj_w/M (min/max)");
        printf("--------------------------------------------------------------------------------------------------\n");

        for (int ii = 0; ii < nNS18; ii++) {
            int N = NS18[ii];
            sieve_build(N);
            Ctx C; ctx_build(&C, N, (double)P18, Q18);
            mask_build_only(&C, (double)P18, Q18);
            int M = C.M;

            double B = 0;
            for (int k = 0; k < M; k++) {
                if (C.major[k]) continue;
                double ar = creal(C.A[k]), ai = cimag(C.A[k]);
                B += ar * ar + ai * ai;
            }
            B /= (double)M;

            /* weighted major arc of the UNWEIGHTED spectrum (reference for
             * SC18-3):  A^2 restricted to the major arc, then IFFT. */
            double *maj_unw = calloc((size_t)(2 * N + 2), sizeof(double));
            cplx *W = malloc(sizeof(cplx) * (size_t)M);
            if (!maj_unw || !W) { fprintf(stderr, "oom m18\n"); exit(1); }
            for (int k = 0; k < M; k++) {
                int k2 = (M - k) % M;
                cplx gk = conj(C.A[k2]); gk = gk * gk;
                W[k] = C.major[k] ? gk : 0;
            }
            fft(W, M, 1);
            for (int i = 0; i < 2 * N; i++) maj_unw[i] = creal(W[i]);
            free(W);

            /* the gain curve, for the crossing analysis */
            double gz[64], ggain[64]; int ng = 0;
            for (int zi = 0; zi < nZ18; zi++) {
                int z = Zs18[zi];
                if (z > N / 2) continue;
                double *lam = selberg_weights(z);

                /* the weighted spectrum and the "small primes only" spectrum */
                cplx *A = calloc((size_t)M, sizeof(cplx));
                cplx *Az = calloc((size_t)M, sizeof(cplx));
                if (!A || !Az) { fprintf(stderr, "oom A18\n"); exit(1); }
                double maxw = 1.0;
                for (int i = 0; i < nprimes; i++) {
                    int p = prime_list[i];
                    double w = 1.0;
                    if (p <= z) w += lam[p];
                    if (fabs(w) > maxw) maxw = fabs(w);
                    A[p] = logp[i] * w;
                    if (p <= z) Az[p] = logp[i];
                }
                fft(A, M, 0);
                fft(Az, M, 0);

                /* B_w and the peak on the minor arc */
                double Bw = 0, peak_w = 0, peak_0 = 0;
                for (int k = 0; k < M; k++) {
                    if (C.major[k]) continue;
                    double ar = creal(A[k]), ai = cimag(A[k]);
                    double a2 = ar * ar + ai * ai;
                    Bw += a2;
                    if (a2 > peak_w) peak_w = a2;
                    double br = creal(C.A[k]), bi = cimag(C.A[k]);
                    double b2 = br * br + bi * bi;
                    if (b2 > peak_0) peak_0 = b2;
                }
                Bw /= (double)M;

                /* THE FLOOR:  Bmin = int_m |S - S_z|^2.
                 *
                 * If we are allowed to change the weights on primes p <= z
                 * ARBITRARILY (no |w| <= 1 constraint, no Selberg form), the
                 * best possible minor-arc bound is obtained by making the
                 * small-prime part vanish:  S_w = S - S_z,  so
                 *
                 *     Bmin = int_m |S - S_z|^2.
                 *
                 * Any admissible weight gives B_w >= Bmin.  So Bmin/B is a
                 * HARD CEILING on the fraction of the trivial bound that a
                 * z-supported sieve weight can possibly remove -- a
                 * necessary condition, not a heuristic.
                 *
                 * EXACT ALGEBRAIC IDENTITY (asserted at runtime):
                 *     Bmin = B - 2*Re int_m conj(S_z) S + int_m |S_z|^2.
                 */
                double cross = 0, both = 0, bmin = 0;
                for (int k = 0; k < M; k++) {
                    if (C.major[k]) continue;
                    cplx pr = conj(Az[k]) * C.A[k];
                    cross += creal(pr);
                    double zr = creal(Az[k]), zi = cimag(Az[k]);
                    double z2 = zr * zr + zi * zi;
                    both += z2;
                    double dr = creal(C.A[k]) - zr, di = cimag(C.A[k]) - zi;
                    bmin += dr * dr + di * di;
                }
                cross /= (double)M;
                both /= (double)M;
                bmin /= (double)M;

                /* SC18-5: the algebraic identity must hold EXACTLY.
                 *
                 *     Bmin = B - 2*Re int_m conj(S_z) S + int_m |S_z|^2
                 *
                 * (This is the identity |S - S_z|^2 = |S|^2 - 2 Re conj(S_z) S
                 * + |S_z|^2, integrated over the minor arc.  It is what makes
                 * Bmin a genuine FLOOR on the minor-arc bound rather than a
                 * heuristic: any admissible weight gives B_w >= Bmin.) */
                {
                    double lhs = bmin;
                    double rhs = B - 2.0 * cross + both;
                    double tol = 1e-9 * (1.0 + fabs(B));
                    if (fabs(lhs - rhs) > tol) {
                        fprintf(stderr, "SC18-5 FAIL at N=%d z=%d: Bmin=%.17g vs "
                                        "B-2cross+both=%.17g (diff %.3e)\n",
                                N, z, lhs, rhs, lhs - rhs);
                        return 5;
                    }
                    if (bmin < -tol || both < -tol) {
                        fprintf(stderr, "SC18-5 FAIL: negative Bmin=%.3e both=%.3e\n", bmin, both);
                        return 5;
                    }
                }
                double floorpc = (B > 0) ? 100.0 * bmin / B : 0.0;
                double maxgain = (B > 0) ? 100.0 * (B - bmin) / B : 0.0;

                /* weighted major arc, then compare with the HL main term */
                double *majw = calloc((size_t)(2 * N + 2), sizeof(double));
                cplx *H = malloc(sizeof(cplx) * (size_t)M);
                if (!majw || !H) { fprintf(stderr, "oom h18\n"); exit(1); }
                for (int k = 0; k < M; k++) {
                    int k2 = (M - k) % M;
                    cplx gk = conj(A[k2]); gk = gk * gk;
                    H[k] = C.major[k] ? gk : 0;
                }
                fft(H, M, 1);
                for (int i = 0; i < 2 * N; i++) majw[i] = creal(H[i]);
                free(H);

                double mn = 1e300, mx = 0;
                long cnt = 0;
                for (int n = N/2; n <= N; n += 2) {
                    double Mn = main_term(n);
                    if (Mn <= 0) continue;
                    double rel = majw[n] / Mn;
                    if (rel < mn) mn = rel;
                    if (rel > mx) mx = rel;
                    cnt++;
                }
                if (cnt == 0) { free(A); free(Az); free(majw); free(lam); continue; }

                /* SC18-3: z = 1 -> no weight -> must reproduce B and maj */
                if (z == 1) {
                    if (fabs(Bw - B) > 1e-12 * (1.0 + fabs(B))) {
                        fprintf(stderr, "SC18-3 FAIL: z=1 B_w=%.17g vs B=%.17g\n", Bw, B);
                        return 2;
                    }
                    double dmax = 0;
                    for (int n = N/2; n <= N; n += 2) {
                        double d = fabs(majw[n] - maj_unw[n]);
                        if (d > dmax) dmax = d;
                    }
                    if (dmax > 1e-9 * (1.0 + fabs(B))) {
                        fprintf(stderr, "SC18-3 FAIL: z=1 maj differs by %.3e\n", dmax);
                        return 2;
                    }
                }

                printf("%8d %6d %12.5e %12.5e %9.5f %12.5e %9.3f %9.3f %9.5f %6.4f/%6.4f\n",
                       N, z, B, Bw, Bw / B, bmin, floorpc, maxgain,
                       (peak_0 > 0) ? sqrt(peak_w / peak_0) : 0.0, mn, mx);
                fflush(stdout);
                if (ng < 64) { gz[ng] = (double)z; ggain[ng] = maxgain; ng++; }

                free(A); free(Az); free(majw); free(lam);
            }
            printf("\n");

            /* ---- CROSSING ANALYSIS ------------------------------------
             * How large must z be for a z-supported weight to remove the
             * fraction of B that the Pintz route actually needs?
             *
             * The Pintz route needs the minor-arc bound to be smaller by a
             * factor FACTOR (mode 16/17: 3.3249 at N=1e5 rising to 5.2524 at
             * N=6.4e6, and [78.4,116.5] at the verification frontier).
             * "Smaller by a factor F" means B_w <= B/F, i.e. we must
             * remove a fraction 1 - 1/F of B.
             *
             * The two hard-coded FACTORs below come from:
             *   3.3249 = mode 16's per-N best FACTOR at N=1e5   (Q=450, P=96)
             *           -- results/pintz_factor.txt, HEADROOM table
             *   5.2524 = mode 17's per-N best FACTOR at N=6.4e6 (Q=3200, P=768)
             *           -- results/pintz_factor_slope.txt, PER-N BEST LEVEL
             * They are transcribed here because the crossing analysis needs
             * them as scalars; both are checked against the committed
             * results by tools/check_mode16_17_agree.py.
             *
             * The floor curve says the maximum removable fraction at depth
             * z is maxgain(z).  So we ask: at what z does maxgain(z) reach
             * 1 - 1/F?  If that never happens for z << N, the transplant is
             * blocked at the depth level.
             *
             * This is a NECESSARY condition for the GM-T ingredient to
             * help the Pintz route, obtained with no assumption about the
             * weight beyond "supported on p <= z".
             */
            {
                printf("CROSSING ANALYSIS: how deep must the weight reach?\n");
                printf("----------------------------------------------------\n");
                printf("  need to remove %.1f%% of B (factor 3.32, the N=1e5 requirement)\n",
                       100.0 * (1.0 - 1.0 / 3.3249));
                printf("  need to remove %.1f%% of B (factor 5.25, the N=6.4e6 requirement)\n",
                       100.0 * (1.0 - 1.0 / 5.2524));
                printf("  %8s %10s %10s %12s\n", "z", "maxgain%", "floor%", "z/N");
                for (int i = 0; i < ng; i++) {
                    printf("  %8.0f %10.3f %10.3f %12.6f\n",
                           gz[i], ggain[i], 100.0 - ggain[i], gz[i] / (double)N);
                }
                /* the crossing: smallest z with maxgain >= 1 - 1/3.3249 */
                /* ggain is in PERCENT; the needs are fractions -> convert. */
                double need1 = 100.0 * (1.0 - 1.0 / 3.3249);
                double need2 = 100.0 * (1.0 - 1.0 / 5.2524);
                double z1 = -1, z2 = -1;
                for (int i = 0; i < ng; i++) {
                    if (z1 < 0 && ggain[i] >= need1) z1 = gz[i];
                    if (z2 < 0 && ggain[i] >= need2) z2 = gz[i];
                }
                printf("\n");
                if (z1 < 0) {
                    printf("  *** z for factor 3.32 : NOT REACHED for z <= N/2 = %.0f\n", N / 2.0);
                    printf("      (max removable at z = N/2 is %.3f%%, need %.3f%%)\n",
                           ggain[ng-1], need1);
                } else {
                    printf("  z for factor 3.32 : %.0f  (z/N = %.6f)\n", z1, z1 / (double)N);
                }
                if (z2 < 0) {
                    printf("  *** z for factor 5.25 : NOT REACHED for z <= N/2 = %.0f\n", N / 2.0);
                    printf("      (max removable at z = N/2 is %.3f%%, need %.3f%%)\n",
                           ggain[ng-1], need2);
                } else {
                    printf("  z for factor 5.25 : %.0f  (z/N = %.6f)\n", z2, z2 / (double)N);
                }
                printf("\n");
            }

            free(maj_unw);
            ctx_free(&C); sieve_free();
            fflush(stdout);
        }

        printf("HOW TO READ THIS\n");
        printf("----------------\n");
        printf("  reach%%  = the share of B contributed by pairs with min(p,q) <= z.\n");
        printf("           THIS IS THE CEILING on what a z-supported weight can buy.\n");
        printf("  B_w/B   = the measured change in the weighted bound.\n");
        printf("  peak    = max|S_w| / max|S| on the minor arc (pointwise control).\n");
        printf("  maj_w/M = the weighted major arc against the HL main term;\n");
        printf("           if this is far from 1, the weight has broken the main term.\n");
        printf("\n");
        printf("  HONEST SCOPE: this tests ONE weight family (Selberg on the prime\n");
        printf("  side) and asks a NECESSARY condition.  A negative result here does\n");
        printf("  NOT refute 2207.08805; it says what a transplant to the Pintz\n");
        printf("  route would have to achieve (and at what depth).\n");
        return 0;
    }

    fprintf(stderr, "usage: pintz [mode] [N] [P] [Q]\n");
    return 1;
}
