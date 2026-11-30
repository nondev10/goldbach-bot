/*
 * minorarc.c — MEASURE the minor arc contribution to the binary Goldbach
 *              circle-method sum.
 *
 * Why this exists
 * ---------------
 * docs/THEORY.md §1.3 argues the circle method "fails" for binary Goldbach
 * because the minor arc contribution to
 *
 *     R(n) = sum_{p+q=n} log p log q
 *          = int_0^1 S(a)^2 e(-a n) da ,   S(a) = sum_{p<=N} log p e(a p)
 *
 * cannot be shown to be o(N).  But that is a BOUND argument: it cites
 * Cauchy-Schwarz plus a fourth-moment estimate.  Nobody has actually
 * computed what the minor arc contributes -- and the truth may be subtler
 * than the pessimistic bound suggests.
 *
 * The method here is EXACT, not a quadrature approximation.
 * ------------------------------------------------------------------
 * Take M a power of two with M > 2N, and a_k = k/M.  By orthogonality
 *
 *     (1/M) sum_{k=0}^{M-1} S(a_k)^2 e(-a_k n)
 *          = sum_{p+q = n} log p log q        (EXACTLY)
 *
 * because p+q <= 2N < M, so "p+q = n mod M" forces "p+q = n".
 *
 * Therefore the discrete sum can be split by frequency into a MAJOR part
 * (k landing in the classical major arcs) and a MINOR part (everything
 * else), and the split is exact -- no numerical integration error, and no
 * "how fine is the grid" caveat.  Both parts are obtained with two extra
 * inverse FFTs.
 *
 * Major arcs (level Q, the standard convention):
 *
 *     { a : |a - a/q| <= Q/(qN),  q <= Q, (a,q)=1 }
 *
 * We report |minor(n)| against the Hardy-Littlewood main term
 *
 *     main(n) = 2 C_2 prod_{p|n, p>2} (p-1)/(p-2) * n
 *
 * and we run the experiment for a sequence of N to estimate the GROWTH
 * EXPONENT of max|minor|.  The classical bound says |minor| = O(N^{1/2}),
 * i.e. exponent 1/2.  If the measured exponent is smaller, the circle
 * method is closer to working than the pessimistic bound implies.
 *
 * Build: gcc -O2 -o build/minorarc src/minorarc.c -lm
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
/* sieve: is_prime[n] = 1 iff n is prime; spf[n] = smallest prime factor */
static uint8_t *is_prime;
static int     *spf_arr;

static void sieve_build(int N) {
    is_prime = calloc((size_t)N + 2, 1);
    spf_arr  = calloc((size_t)N + 2, sizeof(int));
    if (!is_prime || !spf_arr) { fprintf(stderr, "oom sieve\n"); exit(1); }
    /* spf[i] == 0  <=>  i is prime (not yet marked) */
    for (int i = 2; i <= N; i++) {
        if (spf_arr[i] == 0) {
            spf_arr[i] = i;
            if ((ll)i * i <= N)
                for (ll j = (ll)i * i; j <= N; j += i)
                    if (spf_arr[j] == 0) spf_arr[j] = i;
        }
    }
    for (int i = 2; i <= N; i++)
        if (spf_arr[i] == i) is_prime[i] = 1;
}

/* ------------------------------------------------------------------ */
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

/* ------------------------------------------------------------------ */
/* is the grid point a_k = k/M inside a major arc of level Q? */
static int gcdi(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }

static uint8_t *major_mask;      /* size M */
static int      mask_M;

static void build_major_mask(int M, int N, int Q) {
    major_mask = calloc((size_t)M, 1);
    mask_M = M;
    double tol = (double)Q / (double)N;   /* |a*q - a_num| <= Q/N */
    for (int k = 0; k < M; k++) {
        double a = (double)k / (double)M;
        for (int q = 1; q <= Q; q++) {
            double r = a * (double)q;
            long num = lround(r);
            if (fabs(r - (double)num) > tol + 1e-12) continue;
            int amod = (int)(((long)num % q + q) % q);
            if (gcdi(amod, q) == 1) { major_mask[k] = 1; break; }
        }
    }
}


/* ------------------------------------------------------------------ */
/* The Cauchy-Schwarz / fourth-moment yardstick.
 *
 * The classical bound on the minor arc is
 *     |int_m S(a)^2 e(-an) da|  <=  (int |S|^4)^{1/2} * |m|^{1/2}
 * and  int |S|^4 = #{p1+p2=p3+p4} (with log weights) is EXACTLY computable
 * by Parseval:   int_0^1 |S(a)|^4 da = (1/M) sum_k |F[k]|^4 .
 *
 * We report both the global fourth moment and the part restricted to the
 * minor-arc grid points, so the measured minor arc can be compared with
 * the strongest bound the method can offer.                            */
static void fourth_moments(cplx *F, int M, uint8_t *mask,
                           double *glob, double *min_part) {
    double g = 0, mi = 0;
    for (int k = 0; k < M; k++) {
        double v = creal(F[k]) * creal(F[k]) + cimag(F[k]) * cimag(F[k]);
        v = v * v;                 /* |F[k]|^4 */
        g += v;
        if (!mask[k]) mi += v;
    }
    *glob = g / (double)M;
    *min_part = mi / (double)M;
}

/* ------------------------------------------------------------------ */
int main(int argc, char **argv) {
    int  mode   = 0;      /* 0 = single run, 1 = growth scan */
    int  N      = 100000;
    int  nlo    = 0, nhi = 0;
    int  Q      = 0;      /* 0 => Q = round(log N)^2 */
    int  scan_max = 400000;

    if (argc > 1) mode = atoi(argv[1]);
    if (argc > 2) N    = atoi(argv[2]);
    if (argc > 3) nlo  = atoi(argv[3]);
    if (argc > 4) nhi  = atoi(argv[4]);
    if (argc > 5) Q    = atoi(argv[5]);
    if (argc > 6) scan_max = atoi(argv[6]);

    if (mode == 1) {
        /* ---- growth scan: measure max|minor|/main as a function of N ---- */
        printf("minor arc growth scan  (Q = round(log N)^2, the classical level)\n\n");
        printf("%10s %8s %8s %14s %14s %10s\n",
               "N", "M", "Q", "max|min|/main", "med|min|/main", "exponent");
        printf("--------------------------------------------------------------------------\n");
        double prevN = 0, prevE = 0;
        int NS[] = {12500, 25000, 50000, 100000, 200000, 400000, 800000};
        int nNS = (int)(sizeof(NS) / sizeof(NS[0]));
        if (scan_max > 0 && NS[nNS-1] > scan_max) {
            while (nNS > 1 && NS[nNS-1] > scan_max) nNS--;
        }
        for (int t = 0; t < nNS; t++) {
            int n = NS[t];
            int m = 1; while (m <= 2 * n) m <<= 1;
            int q = (int)llround(log((double)n) * log((double)n));
            if (q < 2) q = 2;

            sieve_build(n);
            build_major_mask(m, n, q);

            cplx *F = calloc((size_t)m, sizeof(cplx));
            for (int i = 2; i <= n; i++) if (is_prime[i]) F[i] = log((double)i);
            fft(F, m, 0);
            /* G[k] = F[k]^2 ; the exact representation count is IFFT(G) */
            cplx *G = calloc((size_t)m, sizeof(cplx));
            cplx *Gm = calloc((size_t)m, sizeof(cplx));   /* minor only */
            for (int k = 0; k < m; k++) {
                G[k] = F[k] * F[k];
                if (!major_mask[k]) Gm[k] = G[k];
            }
            free(F);
            fft(G, m, 1);
            fft(Gm, m, 1);

            double maxr = 0, sum = 0, cnt = 0;
            int lo = n / 2, hi = n;
            for (int nn = lo; nn <= hi; nn += 2) {
                double minor = creal(Gm[nn]);
                double ss = 1.0;
                int mm = nn;
                while (mm > 1) {
                    int p = spf_arr[mm];
                    if (p <= 1) break;
                    if (p > 2) ss *= (double)(p - 1) / (double)(p - 2);
                    while (mm % p == 0) mm /= p;
                }
                double main = 2.0 * C2 * ss * (double)nn;
                double r = fabs(minor) / (main > 0 ? main : 1.0);
                if (r > maxr) maxr = r;
                sum += r; cnt++;
            }
            free(G); free(Gm); free(major_mask);
            free(is_prime); free(spf_arr); is_prime = NULL; spf_arr = NULL;

            double med = cnt ? sum / cnt : 0;
            /* exponent from the max: |minor| ~ main * r ~ n * r  =>  r ~ n^(th-1) */
            double expo = 0;
            if (prevN > 0) {
                double rr = log(maxr / prevE) / log((double)n / prevN);
                expo = 1.0 + rr;
            }
            printf("%10d %8d %8d %14.6e %14.6e %10.4f\n",
                   n, m, q, maxr, med, expo);
            prevN = n; prevE = maxr;
            fflush(stdout);
        }
        printf("\nNote: the classical bound gives exponent 1/2, i.e. |minor| = O(N^{1/2}).\n");
        printf("      exponent < 1/2 would mean the circle method is closer to\n");
        printf("      working than the pessimistic Cauchy-Schwarz bound implies.\n");
        return 0;
    }

    /* ------------------------- single run ------------------------- */
    if (nhi <= 0) nhi = N;
    if (nlo <= 0) nlo = N / 2;
    if (Q <= 0)  Q = (int)llround(log((double)N) * log((double)N));
    if (Q < 2)   Q = 2;

    printf("minorarc: N=%d  M=next_pow2(>2N)  n in [%d,%d]  Q=%d\n", N, nlo, nhi, Q);
    fflush(stdout);

    double t0 = now_s();
    int m = 1; while (m <= 2 * N) m <<= 1;

    sieve_build(N);
    build_major_mask(m, N, Q);
    printf("  M=%d  sieve+mask done in %.1f s\n", m, now_s() - t0);
    fflush(stdout);

    cplx *F = calloc((size_t)m, sizeof(cplx));
    for (int i = 2; i <= N; i++) if (is_prime[i]) F[i] = log((double)i);
    fft(F, m, 0);
    double f4_glob, f4_min;
    fourth_moments(F, m, major_mask, &f4_glob, &f4_min);
    double cs_bound = sqrt(f4_glob);      /* |minor| <= sqrt(int|S|^4) * |m|^{1/2} */
    double cs_bound_min = sqrt(f4_min);
    cplx *G = calloc((size_t)m, sizeof(cplx));
    cplx *Gm = calloc((size_t)m, sizeof(cplx));
    for (int k = 0; k < m; k++) {
        G[k] = F[k] * F[k];
        if (!major_mask[k]) Gm[k] = G[k];
    }
    free(F);
    fft(G, m, 1);      /* G[n]  = exact R(n)      */
    fft(Gm, m, 1);     /* Gm[n] = minor arc part  */
    printf("  FFTs done in %.1f s\n", now_s() - t0);
    fflush(stdout);

    /* ---- self-check: exact R(n) against direct summation ---- */
    {
        int checks = 0, bad = 0;
        for (int nn = nlo; nn <= nhi && checks < 5; nn += 2 * (nhi - nlo > 40 ? 7 : 1)) {
            double brute = 0;
            for (int p = 2; p <= nn - 2; p++)
                if (is_prime[p] && is_prime[nn - p]) brute += log((double)p) * log((double)(nn - p));
            double exact = creal(G[nn]);
            double err = fabs(exact - brute) / (fabs(brute) + 1e-9);
            if (err > 1e-8) bad++;
            if (checks < 5) printf("  [self-check] n=%d fft=%.6f brute=%.6f relerr=%.2e %s\n",
                                   nn, exact, brute, err, err <= 1e-8 ? "OK" : "FAIL");
            checks++;
        }
        printf("  [self-check] %d checks, %d failures\n", checks, bad);
        if (bad) { fprintf(stderr, "self-check failed -- aborting\n"); return 1; }
    }

    printf("\n  Cauchy-Schwarz yardstick (Parseval, exact):\n");
    printf("    int_0^1 |S(a)|^4 da          = %.6e\n", f4_glob);
    printf("    sqrt(.)  = ||S||_4            = %.6e\n", cs_bound);
    printf("    minor-restricted 4th moment   = %.6e  -> ||S||_4 = %.6e\n",
           f4_min, cs_bound_min);
    printf("    (main term is of order N = %d)\n", N);
    printf("\n%-8s %14s %14s %14s %14s %12s %12s\n",
           "n", "exact R(n)", "main term", "major arc", "minor arc",
           "|min|/main", "|min|/||S||4");
    printf("-----------------------------------------------------------------------------------------------\n");

    double maxr = 0, sum = 0, cnt = 0;
    for (int n = nlo; n <= nhi; n += 2) {
        double exact = creal(G[n]);
        double minor = creal(Gm[n]);
        double major = exact - minor;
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
        printf("%-8d %14.4f %14.4f %14.4f %14.4f %12.6f %12.6f\n",
               n, exact, main, major, minor, r,
               fabs(minor) / (cs_bound > 0 ? cs_bound : 1.0));
        if (r > maxr) maxr = r;
        sum += r; cnt++;
    }
    printf("-----------------------------------------------------------------------------------------------\n");
    printf("mean |minor|/main = %.6f     max = %.6f\n", cnt ? sum / cnt : 0, maxr);
    printf("total time %.1f s\n", now_s() - t0);
    return 0;
}
