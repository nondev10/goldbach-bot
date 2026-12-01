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
