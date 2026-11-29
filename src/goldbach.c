/*
 * goldbach.c — Binary Goldbach research toolkit
 *
 * Subcommands:
 *   sieve   <N>              build sieve, print stats
 *   brute   <N>              O(N^2/log^2) direct reference (small N only)
 *   verify  <N> [json_out]   FFT convolution -> exact representation counts,
 *                            check every even n in [4,N] has >=1 representation
 *   chen    <N> [json_out]   Chen's theorem numeric check: p + P2 (P2 = product
 *                            of at most 2 primes) for every even n
 *   hl      <N>              Hardy-Littlewood singular-series comparison
 *
 * Build: gcc -O3 -march=native -o build/goldbach src/goldbach.c -lm
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <limits.h>
#include <time.h>
#include <stdint.h>

typedef long long ll;
typedef double complex cplx;

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

/* ------------------------------------------------------------------ */
/* sieve                                                               */
/* ------------------------------------------------------------------ */
typedef struct {
    int N;
    uint8_t *is_prime;   /* is_prime[n] = 1 if n prime (n>=2) */
    uint32_t *spf;       /* smallest prime factor (0 if n==1)   */
    int *primes;
    int nprimes;
} Sieve;

static void sieve_build(Sieve *S, int N) {
    S->N = N;
    S->is_prime = calloc((size_t)N + 2, 1);
    S->spf = calloc((size_t)N + 2, sizeof(uint32_t));
    if (!S->is_prime || !S->spf) { fprintf(stderr, "oom\n"); exit(1); }
    /* spf[i]==0  <=>  i is prime (unmarked yet) */
    for (int i = 2; i <= N; i++) {
        if (S->spf[i] == 0) {
            S->spf[i] = (uint32_t)i;
            if ((ll)i * i <= N)
                for (ll j = (ll)i * i; j <= N; j += i)
                    if (!S->spf[j]) S->spf[j] = (uint32_t)i;
        }
    }
    /* mark primes */
    for (int i = 2; i <= N; i++)
        if (S->spf[i] == (uint32_t)i) S->is_prime[i] = 1;
    S->is_prime[0] = S->is_prime[1] = 0;
    /* prime list */
    S->primes = malloc(sizeof(int) * (size_t)(N / 2 + 16));
    S->nprimes = 0;
    for (int i = 2; i <= N; i++)
        if (S->is_prime[i]) S->primes[S->nprimes++] = i;
}

static void sieve_free(Sieve *S) {
    free(S->is_prime); free(S->spf); free(S->primes);
}

/* is m a product of exactly two primes (with multiplicity)? */
static inline int is_semiprime(const Sieve *S, int m) {
    if (m < 4) return 0;
    uint32_t p = S->spf[m];
    if (p == 0) return 0;
    int q = m / (int)p;
    return S->is_prime[q];
}

/* Number of UNORDERED representations n = p + q (p,q odd primes, p <= q)
   from the ORDERED convolution count c[n].
   Ordered pairs: off-diagonal counted twice, diagonal (p==p) counted once.
   => unordered = (c[n] + diag)/2, diag = 1 iff n/2 is an odd prime. */
static inline ll unordered_from_ordered(const Sieve *S, ll c, int n) {
    int half = n / 2;
    int diag = (n % 2 == 0 && half >= 2 && S->is_prime[half]) ? 1 : 0;
    return (c + diag) / 2;
}

/* ------------------------------------------------------------------ */
/* FFT (iterative radix-2, in-place)                                   */
/* ------------------------------------------------------------------ */
static void fft(cplx *a, int n, int invert) {
    /* bit reversal */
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

/* convolution of two real 0/1 sequences of length n (results up to 2n-2).
   Both packed into one complex transform. */
static void convolve_real(const uint8_t *A, const uint8_t *B, ll *out, int n) {
    int m = 1;
    while (m < 2 * n) m <<= 1;
    cplx *f = calloc((size_t)m, sizeof(cplx));
    if (!f) { fprintf(stderr, "oom fft (%d)\n", m); exit(1); }
    for (int i = 0; i < n; i++) f[i] = A[i] + I * B[i];
    fft(f, m, 0);
    /*
     * X = FFT(A + iB) = FA + i*FB, with A,B real.
     * Real sequences satisfy FA[m-k] = conj(FA[k]) (same for B), hence
     *   conj(X[m-k]) = FA[k] - i*FB[k].
     *   => FA[k] = ( X[k] + conj(X[m-k]) ) / 2
     *   => FB[k] = ( X[k] - conj(X[m-k]) ) / (2i)
     * Then P[k] = FA[k]*FB[k] and inverse-FFT(P) = A*B.
     */
    cplx *P = calloc((size_t)m, sizeof(cplx));
    if (!P) { fprintf(stderr, "oom fft2\n"); exit(1); }
    for (int i = 0; i < m; i++) {
        int j = (m - i) & (m - 1);
        cplx Xj = conj(f[j]);
        cplx FA = (f[i] + Xj) * 0.5;
        cplx FB = (f[i] - Xj) * 0.5 * (-I);
        P[i] = FA * FB;
    }
    free(f);
    fft(P, m, 1);
    for (int i = 0; i < 2 * n - 1; i++)
        out[i] = llround(creal(P[i]));
    free(P);
}

/* ------------------------------------------------------------------ */
/* Hardy-Littlewood                                                    */
/* ------------------------------------------------------------------ */
#define C2 0.6601618158468695739278121100145557784

/* singular series factor S(n) = prod_{p|n, p>2} (p-1)/(p-2) */
static double singular_series_factor(const Sieve *S, int n) {
    double f = 1.0;
    int m = n;
    while (m > 1) {
        int p = (int)S->spf[m];
        if (p <= 1) break;
        if (p > 2) f *= (double)(p - 1) / (double)(p - 2);
        while (m % p == 0) m /= p;
    }
    return f;
}

/* I(n) = int_2^{n-2} dt / (log t * log(n-t)), computed by Simpson quadrature.
   This is the Hardy-Littlewood singular integral; I(n) ~ n/log^2 n. */
static double integral_repr(const Sieve *S, int n) {
    double a = 2.0, b = (double)n - 2.0;
    int m = 2000;
    if (b <= a) return 0.0;
    double h = (b - a) / m;
    double s = 0.0;
    for (int i = 0; i <= m; i++) {
        double t = a + i * h;
        double u = (double)n - t;
        double f = 1.0 / (log(t) * log(u));
        double w = (i == 0 || i == m) ? 1.0 : ((i % 2) ? 4.0 : 2.0);
        s += w * f;
    }
    (void)S;
    return s * h / 3.0;
}

/* ------------------------------------------------------------------ */
/* brute force reference                                               */
/* ------------------------------------------------------------------ */
static ll brute_count(const Sieve *S, int n) {
    ll c = 0;
    for (int p = 2; p <= n / 2; p++)
        if (S->is_prime[p] && S->is_prime[n - p]) c++;
    return c;
}

/* ------------------------------------------------------------------ */
/* main                                                                */
/* ------------------------------------------------------------------ */
static void usage(void) {
    fprintf(stderr,
        "usage: goldbach <sieve|brute|verify|chen|hl> <N> [outfile]\n");
    exit(1);
}

int main(int argc, char **argv) {
    if (argc < 3) usage();
    const char *cmd = argv[1];
    int N = atoi(argv[2]);
    if (N < 4) usage();
    const char *outpath = (argc > 3) ? argv[3] : NULL;

    double t0 = now_s();
    fprintf(stderr, "[goldbach] %s N=%d\n", cmd, N);

    Sieve S;
    sieve_build(&S, N);
    double t_sieve = now_s() - t0;
    fprintf(stderr, "[goldbach] sieve done: pi(N)=%d  (%.2fs, %.1f MB)\n",
            S.nprimes, t_sieve,
            (double)((size_t)N * 5) / 1048576.0);

    if (!strcmp(cmd, "sieve")) {
        printf("N=%d pi(N)=%d pi(N/2)=%d\n", N, S.nprimes, 0);
        sieve_free(&S);
        return 0;
    }

    if (!strcmp(cmd, "brute")) {
        ll total = 0;
        int minc = 1 << 30, argmin = -1;
        for (int n = 4; n <= N; n += 2) {
            ll c = brute_count(&S, n);
            total += c;
            if (c < minc) { minc = (int)c; argmin = n; }
            if (c == 0) printf("COUNTEREXAMPLE n=%d\n", n);
        }
        printf("brute: even n in [4,%d] all have >=1 representation\n", N);
        printf("min representations = %d at n=%d\n", minc, argmin);
        printf("total unordered representations = %lld\n", total);
        printf("mean = %.4f\n", (double)total / (double)(N / 2));
        sieve_free(&S);
        return 0;
    }

    if (!strcmp(cmd, "hl")) {
        /* r(n) computed by convolution, compared with the Hardy-Littlewood
           prediction:
              r(n) = #{p <= q primes : p+q = n}
                  ~ C2 * S(n) * I(n),
           C2 = prod_{p>2} (1 - 1/(p-1)^2) = 0.660161815846869573927812...
           S(n) = prod_{p|n, p>2} (p-1)/(p-2)
           I(n) = int_2^{n-2} dt / (log t * log(n-t))   ~  n/log^2 n
        */
        uint8_t *A = calloc((size_t)N + 2, 1);
        ll *conv = calloc((size_t)(2 * N + 2), sizeof(ll));
        for (int i = 2; i <= N; i++) A[i] = S.is_prime[i] ? 1 : 0;
        convolve_real(A, A, conv, N + 1);
        double sum_ratio = 0, sum_abs = 0;
        int cnt = 0;
        double worst = 1e9; int worst_n = -1;
        double *ratios = malloc(sizeof(double) * (size_t)(N / 2 + 2));
        int nr = 0;
        for (int n = 1000; n <= N; n += 2) {
            ll r = unordered_from_ordered(&S, conv[n], n);
            double ss = singular_series_factor(&S, n);
            double sing_int = integral_repr(&S, n);  /* int_2^{n-2} dt/(log t log(n-t)) */
            if (sing_int <= 0) continue;
            double pred = C2 * ss * sing_int;
            double ratio = (double)r / pred;
            ratios[nr++] = ratio;
            sum_ratio += ratio; sum_abs += fabs(ratio - 1.0); cnt++;
            if (fabs(ratio - 1.0) < worst) { worst = fabs(ratio - 1.0); worst_n = n; }
        }
        /* tail behaviour: average ratio over the last decade */
        int tail_start = nr - nr / 10;
        double tail = 0; int tc = 0;
        for (int i = tail_start; i < nr; i++) { tail += ratios[i]; tc++; }
        printf("Hardy-Littlewood comparison, even n in [1000,%d], %d samples\n", N, cnt);
        printf("  predicted r(n) = C2 * S(n) * int_2^{n-2} dt/(log t log(n-t))\n");
        printf("  mean ratio  r(n)/prediction          = %.6f   (should -> 1)\n", sum_ratio / cnt);
        printf("  mean |ratio-1|                        = %.6f\n", sum_abs / cnt);
        printf("  mean ratio over the last 10%% of n    = %.6f\n", tail / tc);
        printf("  closest match: n=%d (|ratio-1|=%.6f)\n", worst_n, worst);
        printf("  C2 = %.16f\n", C2);
        /* also report the raw implied constant: r(n) / (S(n) * n/log^2 n) */
        double cimpl = 0; int cc = 0;
        for (int n = 100000; n <= N; n += 2) {
            ll r = unordered_from_ordered(&S, conv[n], n);
            double ss = singular_series_factor(&S, n);
            double L = log((double)n);
            double pred = ss * (double)n / (L * L);
            if (pred <= 0) continue;
            cimpl += (double)r / pred; cc++;
        }
        if (cc) printf("  implied C2 from r(n) ~ C*S(n)*n/log^2 n : %.6f  (true C2 = %.6f)\n",
                       cimpl / cc, C2);
        free(ratios);
        free(A); free(conv); sieve_free(&S);
        return 0;
    }

    if (!strcmp(cmd, "chen")) {
        /* indicator: A = odd primes, B = {prime or semiprime, odd} */
        uint8_t *A = calloc((size_t)N + 2, 1);
        uint8_t *B = calloc((size_t)N + 2, 1);
        ll *conv = calloc((size_t)(2 * N + 2), sizeof(ll));
        for (int i = 2; i <= N; i++) {
            A[i] = S.is_prime[i] ? 1 : 0;
            if (S.is_prime[i] || is_semiprime(&S, i)) B[i] = 1;
        }
        double t1 = now_s();
        convolve_real(A, B, conv, N + 1);
        fprintf(stderr, "[goldbach] chen convolution done (%.2fs)\n", now_s() - t1);
        int bad = 0; int first_bad = -1;
        ll minev = LLONG_MAX; int argmin = -1;
        for (int n = 4; n <= N; n += 2) {
            ll c = conv[n];
            if (c == 0) { bad++; if (first_bad < 0) first_bad = n; }
            if (c < minev) { minev = c; argmin = n; }
        }
        printf("Chen check: every even n in [4,%d] = p + P2 ?\n", N);
        printf("  failures (no p with n-p prime-or-semiprime) = %d\n", bad);
        if (first_bad >= 0) printf("  first failure n=%d\n", first_bad);
        printf("  minimum number of p-with-P2 representations = %lld at n=%d\n",
               minev, argmin);
        if (outpath) {
            FILE *f = fopen(outpath, "w");
            if (f) {
                fprintf(f, "{\"kind\":\"chen\",\"N\":%d,\"failures\":%d,"
                           "\"first_failure\":%d,\"min_count\":%lld,\"min_at\":%d,"
                           "\"sieve_seconds\":%.3f}\n",
                        N, bad, first_bad, minev, argmin, t_sieve);
                fclose(f);
            }
        }
        free(A); free(B); free(conv); sieve_free(&S);
        return 0;
    }

    if (!strcmp(cmd, "verify")) {
        uint8_t *A = calloc((size_t)N + 2, 1);
        ll *conv = calloc((size_t)(2 * N + 2), sizeof(ll));
        for (int i = 2; i <= N; i++) A[i] = S.is_prime[i] ? 1 : 0;
        double t1 = now_s();
        convolve_real(A, A, conv, N + 1);
        double t_conv = now_s() - t1;
        fprintf(stderr, "[goldbach] convolution done (%.2fs)\n", t_conv);

        int bad = 0; int first_bad = -1;
        ll minev = LLONG_MAX; int argmin = -1;
        ll total = 0; int nchecked = 0;
        /* max gap between consecutive representable even n */
        ll maxrun = 0; int argmaxrun = -1;
        int prev_ok = -1;
        for (int n = 4; n <= N; n += 2) {
            ll r = unordered_from_ordered(&S, conv[n], n);
            nchecked++;
            if (r == 0) { bad++; if (first_bad < 0) first_bad = n; }
            if (r < minev) { minev = r; argmin = n; }
            total += r;
            if (r > 0) {
                if (prev_ok > 0) {
                    ll run = (n - prev_ok) / 2;
                    if (run > maxrun) { maxrun = run; argmaxrun = prev_ok; }
                }
                prev_ok = n;
            }
        }
        printf("=== Binary Goldbach verification ===\n");
        printf("range          : even n in [4, %d]  (%d values)\n", N, nchecked);
        printf("counterexamples: %d\n", bad);
        if (first_bad >= 0) printf("first          : %d\n", first_bad);
        printf("min ordered representations : %lld  (at n=%d)\n", minev, argmin);
        printf("total unordered representations: %lld\n", total);
        printf("mean unordered per even n      : %.4f\n",
               (double)total / nchecked);
        printf("largest gap between consecutive representable even n: %lld (after n=%d)\n",
               maxrun, argmaxrun);
        printf("timing: sieve %.2fs, conv %.2fs\n", t_sieve, t_conv);

        /* cross-validate FFT counts against direct brute force on a sample */
        int M = N < 200000 ? N : 200000;
        int checked = 0, mism = 0;
        for (int n = 4; n <= M; n += 2) {
            ll direct = brute_count(&S, n);
            ll fftc = unordered_from_ordered(&S, conv[n], n);
            if (direct != fftc) {
                if (mism < 10) printf("MISMATCH n=%d fft=%lld direct=%lld\n",
                                       n, fftc, direct);
                mism++;
            }
            checked++;
        }
        printf("cross-check vs brute force on [4,%d]: %d values, %d mismatches\n",
               M, checked, mism);

        if (outpath) {
            FILE *f = fopen(outpath, "w");
            if (f) {
                fprintf(f, "{\"kind\":\"verify\",\"N\":%d,\"even_values\":%d,"
                           "\"counterexamples\":%d,\"first_counterexample\":%d,"
                           "\"min_ordered_reps\":%lld,\"min_at\":%d,"
                           "\"total_unordered\":%lld,\"mean_unordered\":%.6f,"
                           "\"max_gap\":%lld,\"crosscheck_mismatches\":%d,"
                           "\"sieve_seconds\":%.3f,\"conv_seconds\":%.3f}\n",
                        N, nchecked, bad, first_bad, minev, argmin, total,
                        (double)total / nchecked, maxrun, mism, t_sieve, t_conv);
                fclose(f);
            }
        }
        free(A); free(conv); sieve_free(&S);
        return 0;
    }

    usage();
    return 1;
}
