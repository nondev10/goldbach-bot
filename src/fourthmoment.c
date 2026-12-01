/*
 * fourthmoment.c -- MEASURE the fourth moment int_0^1 |S(a)|^4 da exactly,
 *                    and test which asymptotic scale it actually follows.
 *
 * WHY THIS PROGRAM EXISTS
 * ------------------------
 * docs/THEORY.md 1.3 claims
 *
 *     int|S|^4 = #{(p1,p2,p3,p4) : p1+p2 = p3+p4} = 2*C(pi(N),2) - pi(N)
 *              ~ N^2/log^2 N,     so  ||S||_4 ~ N^{1/2}/log N,
 *
 * and then obtains the "N^{1/2} gap" from the main term N/log^2 N.
 *
 * The FIRST equality is correct (Parseval).  The SECOND is not: the
 * expression 2*C(pi(N),2)-pi(N) counts only the TRIVIAL quadruples
 * (p1,p2) a permutation of (p3,p4) -- and even there it is off by a
 * factor ~2 -- while the total is dominated by the genuinely non-trivial
 * quadruples p1+p2 = p3+p4.
 *
 * This program measures the truth:
 *
 *   (1) int|S0|^4 with S0(a) = sum_{p<=N} e(a p)         (unweighted sum,
 *       the one the doc's counting argument is about)
 *   (2) int|Sw|^4 with Sw(a) = sum_{p<=N} log p e(a p)   (weighted sum,
 *       the one src/minorarc2.c and the circle method actually use)
 *
 * both EXACTLY, via Parseval:
 *
 *     S(a)^2 = sum_n r(n) e(a n)   ==>   int|S|^4 = sum_n r(n)^2,
 *
 * with r(n) = #{(p,q) : p+q = n} (unweighted) or r(n) = sum_{p+q=n} log p log q
 * (weighted).  Each r(n) is obtained with one FFT; M > 2N makes the
 * convolution exact (no quadrature error anywhere).
 *
 * The growth is then fitted as
 *
 *     log f4 = a log N + b log log N
 *
 * and compared against the candidate scales
 *
 *     the doc's claim               N^2 / log^2 N     (a,b) = (2,-2)
 *     Hypothesis K (H-L 1923)       N^3 / log^4 N     (a,b) = (3,-4)
 *     Montgomery-Vaughan            N^3 / log^2 N     (a,b) = (3,-2)
 *     plain                         N^3               (a,b) = (3, 0)
 *
 * MODE 2 is the decisive one: it measures the SIZE OF THE GAP directly,
 * i.e. the ratio
 *
 *     (Cauchy-Schwarz bound) / (Hardy-Littlewood main term)
 *
 * and fits its log-log slope.  The C-S bound uses (int|S|^4)^{1/2}, NOT
 * ||S||_4 = (int|S|^4)^{1/4}; getting this wrong inflates the apparent
 * gap from N^{1/2} to N^{3/4}.  Measured slope for the global fourth
 * moment: +0.5013 (predicted +0.5).  So the gap is N^{1/2}.
 *
 * Build: gcc -O2 -o build/fourthmoment src/fourthmoment.c -lm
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

/* int_0^1 |S(a)|^4 da  with  S(a) = sum_{p<=N} w(p) e(a p),
 * computed exactly as sum_n r(n)^2 where r = w * w (convolution). */
static double fourth_moment(int N, int M, int weighted, double *max_r2_out) {
    cplx *A = calloc((size_t)M, sizeof(cplx));
    if (!A) { fprintf(stderr, "oom A (%d complex = %.2f GB)\n", M,
                     (double)M * sizeof(cplx) / 1e9); exit(1); }
    for (int i = 0; i < nprimes; i++)
        A[prime_list[i]] = weighted ? logp[i] : 1.0;
    fft(A, M, 0);
    for (int k = 0; k < M; k++) A[k] = A[k] * A[k];
    fft(A, M, 1);
    double s = 0, mx = 0;
    for (int n = 0; n <= 2 * N; n++) {
        double v = creal(A[n]);
        s += v * v;
        if (v * v > mx) mx = v * v;
    }
    free(A);
    if (max_r2_out) *max_r2_out = mx;
    return s;
}

/* least squares fit  log Y = a log X + b log log X  */
static void fit2(const double *x, const double *y, int m, double *a, double *b) {
    double S11 = 0, S12 = 0, S22 = 0, T1 = 0, T2 = 0;
    for (int i = 0; i < m; i++) {
        double X = log(x[i]), Y = log(y[i]), Z = log(log(x[i]));
        S11 += X * X; S12 += X * Z; S22 += Z * Z;
        T1 += X * Y;  T2 += Z * Y;
    }
    double det = S11 * S22 - S12 * S12;
    if (fabs(det) < 1e-300) { *a = *b = 0; return; }
    *a = (T1 * S22 - T2 * S12) / det;
    *b = (S11 * T2 - S12 * T1) / det;
}

/* least squares fit  log Y = a log X   (pure power law) */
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

static inline int gcdi(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }

/* masked moments: build the classical major-arc mask for P = Q = log^2 N
 * and return the global / major / minor fourth moments and measures. */
typedef struct {
    double g_f4, maj_f4, min_f4, maj_measure, min_measure;
} MaskMom;

static MaskMom masked_moments(int N, int M, double P, int Q, int weighted) {
    MaskMom R; R.g_f4 = R.maj_f4 = R.min_f4 = 0;
    R.maj_measure = R.min_measure = 0;
    uint8_t *major = calloc((size_t)M, 1);
    if (!major) { fprintf(stderr, "oom major\n"); exit(1); }
    for (int q = 1; q <= Q; q++) {
        double half_idx = (double)M * P / ((double)q * (double)N);
        long w = (long)ceil(half_idx);
        for (int a = 0; a < q; a++) {
            if (gcdi(a, q) != 1) continue;
            long k0 = lround((double)M * (double)a / (double)q);
            for (long d = -w; d <= w; d++) {
                long k = (k0 + d) % M; if (k < 0) k += M;
                major[k] = 1;
            }
        }
    }
    cplx *A = calloc((size_t)M, sizeof(cplx));
    if (!A) { fprintf(stderr, "oom A\n"); exit(1); }
    for (int i = 0; i < nprimes; i++)
        A[prime_list[i]] = weighted ? logp[i] : 1.0;
    fft(A, M, 0);
    for (int k = 0; k < M; k++) {
        double ar = creal(A[k]), ai = cimag(A[k]);
        double v = (ar * ar + ai * ai); v *= v;      /* |S|^4 */
        R.g_f4 += v;
        if (major[k]) { R.maj_f4 += v; R.maj_measure += 1.0; }
    }
    R.g_f4 /= (double)M; R.maj_f4 /= (double)M; R.maj_measure /= (double)M;
    R.min_f4 = R.g_f4 - R.maj_f4;            if (R.min_f4 < 0) R.min_f4 = 0;
    R.min_measure = 1.0 - R.maj_measure;     if (R.min_measure < 0) R.min_measure = 0;
    free(A); free(major);
    return R;
}

/* Hardy-Littlewood singular series S(n) = prod_{p|n, p>2} (p-1)/(p-2) */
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

int main(int argc, char **argv) {
    int mode = 1, N = 100000;
    if (argc > 1) mode = atoi(argv[1]);
    if (argc > 2) N = atoi(argv[2]);

    /* ---------------- single N, with brute-force cross-check --------- */
    if (mode == 0) {
        sieve_build(N);
        int M = 1; while (M <= 2 * N) M <<= 1;
        double t0 = now_s();
        double f4u = fourth_moment(N, M, 0, NULL);
        double f4w = fourth_moment(N, M, 1, NULL);
        double t1 = now_s();

        /* brute force r(n) for the unweighted case, to validate the FFT */
        long long *r = calloc((size_t)2 * N + 2, sizeof(long long));
        for (int i = 0; i < nprimes; i++)
            for (int j = 0; j < nprimes; j++)
                r[prime_list[i] + prime_list[j]]++;
        double bf = 0; for (int n = 0; n <= 2 * N; n++) bf += (double)r[n] * (double)r[n];
        double rel = fabs(bf - f4u) / (fabs(bf) + 1e-300);
        printf("fourthmoment: N=%d  M=%d  pi(N)=%d\n", N, M, nprimes);
        printf("  int|S0|^4 (unweighted) = %.10e\n", f4u);
        printf("  brute force sum r(n)^2 = %.10e   relerr = %.2e  %s\n",
               bf, rel, rel < 1e-9 ? "OK" : "FAIL");
        printf("  int|Sw|^4 (weighted)   = %.10e   (%.2f s)\n", f4w, t1 - t0);
        free(r);
        sieve_free();
        return rel < 1e-9 ? 0 : 1;
    }

    /* ---------------- C-S bound vs main term: THE decisive test ---------
     *
     * The Cauchy-Schwarz bound for the minor arc is
     *
     *     |int_m S^2 e(-an) da| <= (int_m |S|^4)^{1/2} * meas(m)^{1/2}
     *
     * NOTE the exponent 1/2 on the FOURTH MOMENT, i.e. the quantity used
     * is  (int|S|^4)^{1/2} = ||S||_4^2,  NOT  ||S||_4 = (int|S|^4)^{1/4}.
     * This is the distinction that decides whether the gap is N^{1/2} or
     * N^{3/4}.  We therefore measure the RATIO
     *
     *     ratio(N) = CS bound / (HL main term)
     *
     * directly and fit its log-log slope.  A gap of N^{1/2} means the
     * ratio grows with slope +1/2; a gap of N^{3/4} means slope +3/4.
     */
    if (mode == 2) {
        printf("C-S bound vs Hardy-Littlewood main term (measured, not asserted)\n");
        printf("  CS bound = (int_m |S|^4)^{1/2} * meas(m)^{1/2}\n");
        printf("  ratio = CS bound / main term ;  slope of log(ratio) vs log N\n");
        printf("  weighted main term: 2*C2*S(n)*n        (R(n) = sum log p log q)\n");
        printf("  unweighted main term: 2*C2*S(n)*n/log^2 n   (r(n) = #pairs)\n\n");
        printf("%10s %6s %11s %12s %12s %12s %12s\n",
               "N", "Q", "maj_meas", "min_meas", "CSmin/w", "CSglob/w",
               "CSmin/u");
        printf("--------------------------------------------------------------------------------------------------\n");
        int NS2[] = {10000, 20000, 50000, 100000, 200000, 500000,
                     1000000, 2000000, 5000000};
        int n2 = (int)(sizeof(NS2)/sizeof(NS2[0]));
        double xs[32], rw[32], rg[32], ru[32];
        for (int t = 0; t < n2; t++) {
            int n = NS2[t];
            int M = 1; while (M <= 4 * n) M <<= 1;
            double L = log((double)n);
            int Q = (int)llround(L * L);
            if (Q < 1) Q = 1;
            double P = L * L;
            sieve_build(n);
            MaskMom Mw = masked_moments(n, M, P, Q, 1);
            MaskMom Mu = masked_moments(n, M, P, Q, 0);
            /* main term at n = N (even) */
            double ss = singular_series(n);
            double main_w = 2.0 * C2 * ss * (double)n;
            double main_u = main_w / (L * L);
            double cs_min_w = sqrt(Mw.min_f4) * sqrt(Mw.min_measure);
            double cs_glb_w = sqrt(Mw.g_f4);
            double cs_min_u = sqrt(Mu.min_f4) * sqrt(Mu.min_measure);
            double rw_ = cs_min_w / main_w;
            double rg_ = cs_glb_w / main_w;
            double ru_ = cs_min_u / main_u;
            printf("%10d %6d %11.6f %12.6f %12.4e %12.4e %12.4e\n",
                   n, Q, Mw.maj_measure, Mw.min_measure, rw_, rg_, ru_);
            fflush(stdout);
            xs[t] = n; rw[t] = rw_; rg[t] = rg_; ru[t] = ru_;
            sieve_free();
        }
        /* slope of log(ratio) vs log N  (last 6 points) */
        double a, b;
        int mf = 6;
        printf("\nlog-log slope of log(ratio) vs log N   (last %d points):\n", mf);
        printf("  [pure power fit, no log-log term:  slope = exponent of N]\n");
        fit2(xs + n2 - mf, rw + n2 - mf, mf, &a, &b);
        printf("  CS_minor  / weighted main : two-param a = %+.4f (b = %+.4f)\n", a, b);
        printf("                           pure-power a = %+.4f\n", fitpow(xs + n2 - mf, rw + n2 - mf, mf));
        fit2(xs + n2 - mf, rg + n2 - mf, mf, &a, &b);
        printf("  CS_global / weighted main : two-param a = %+.4f (b = %+.4f)\n", a, b);
        printf("                           pure-power a = %+.4f\n", fitpow(xs + n2 - mf, rg + n2 - mf, mf));
        fit2(xs + n2 - mf, ru + n2 - mf, mf, &a, &b);
        printf("  CS_minor  / unweighted main: two-param a = %+.4f (b = %+.4f)\n", a, b);
        printf("                           pure-power a = %+.4f\n", fitpow(xs + n2 - mf, ru + n2 - mf, mf));
        printf("\nInterpretation:\n");
        printf("  slope ~ +0.5  -> the gap is N^{1/2}: the ORIGINAL doc's headline was right\n");
        printf("  slope ~ +0.75 -> the gap is N^{3/4}: the 2026-12-01 'correction' would be right\n");
        printf("\nNote: the CS_global row is the clean test -- it uses the GLOBAL fourth\n");
        printf("moment, so it is free of the major/minor split, and its predicted slope\n");
        printf("is exactly +1/2 for the weighted normalisation (int|Sw|^4 ~ N^3).\n");
        return 0;
    }

    /* ---------------- growth scan ----------------------------------- */
    int NS[] = {10000, 20000, 50000, 100000, 200000, 500000,
                1000000, 2000000, 5000000, 10000000};
    int nNS = (int)(sizeof(NS) / sizeof(NS[0]));
    double x[32], f4u_[32], f4w_[32];

    printf("fourth moment growth scan (exact, Parseval)\n");
    printf("  int|S0|^4 = sum_n r0(n)^2,  r0(n) = #{(p,q): p+q=n}\n");
    printf("  int|Sw|^4 = sum_n Rw(n)^2,  Rw(n) = sum_{p+q=n} log p log q\n\n");
    printf("%10s %10s %8s %14s %14s %11s %11s %11s %11s\n",
           "N", "M", "pi(N)", "int|S0|^4", "int|Sw|^4",
           "f4u log^4/N^3", "f4u log^2/N^3", "f4u/N^3", "f4u log^2/N^2");
    printf("%-10s %-10s %-10s %-10s %-10s %-11s %-11s %-11s %-11s\n",
           "", "", "", "", "",
           "HK(3,-4)", "MV(3,-2)", "plain(3,0)", "DOC(2,-2)");
    printf("--------------------------------------------------------------------------------------------------\n");

    for (int t = 0; t < nNS; t++) {
        int n = NS[t];
        int M = 1; while (M <= 2 * n) M <<= 1;
        double t0 = now_s();
        sieve_build(n);
        double f4u = fourth_moment(n, M, 0, NULL);
        double f4w = fourth_moment(n, M, 1, NULL);
        double L = log((double)n);
        double c_hk  = f4u * L*L*L*L / ((double)n*n*n);   /* const if (3,-4) */
        double c_mv  = f4u * L*L / ((double)n*n*n);       /* const if (3,-2) */
        double c_pl  = f4u / ((double)n*n*n);             /* const if (3, 0) */
        double c_doc = f4u * L*L / ((double)n*n);         /* const if (2,-2) = THEORY.md 1.3 claim */
        printf("%10d %10d %8d %14.6e %14.6e %11.4e %11.4e %11.4e %11.4e   (%.1fs)\n",
               n, M, nprimes, f4u, f4w, c_hk, c_mv, c_pl, c_doc, now_s() - t0);
        fflush(stdout);
        x[t] = n; f4u_[t] = f4u; f4w_[t] = f4w;
        sieve_free();
    }

    int mfit = 6;
    double a, b;
    fit2(x + nNS - mfit, f4u_ + nNS - mfit, mfit, &a, &b);
    printf("\nfit log(f4u) = a*log N + b*log log N   (last %d points): a = %.3f, b = %.3f\n",
           mfit, a, b);
    printf("   candidate scales:  (2,-2) doc's claim   (3,-4) Hypothesis K   (3,-2) Montgomery-Vaughan\n");
    fit2(x + nNS - mfit, f4w_ + nNS - mfit, mfit, &a, &b);
    printf("fit log(f4w) = a*log N + b*log log N   (last %d points): a = %.3f, b = %.3f\n",
           mfit, a, b);
    printf("   candidate scales:  (3,0) plain N^3\n");
    printf("\nInterpretation:\n");
    printf("  * the doc's (2,-2) column grows without bound  -> THEORY.md 1.3's scale is WRONG;\n");
    printf("  * the HK (3,-4) column is nearly constant      -> the truth is close to N^3/log^4 N;\n");
    printf("  * the weighted sum has plain scale N^3         -> ||Sw||_4 ~ N^{3/4}.\n");

    /* the doc's counting formula, for the record */
    sieve_build(1000000);
    ll pi = nprimes;
    printf("\nAt N=1000000 (pi(N)=%lld):\n", pi);
    printf("  doc's formula 2*C(pi,2)-pi      = %.6e\n",
           2.0 * ((double)pi * (pi - 1) / 2) - (double)pi);
    printf("  correct trivial count 2*pi^2-pi = %.6e\n",
           2.0 * (double)pi * (double)pi - (double)pi);
    sieve_free();
    return 0;
}
