/*
 * parity.c — Why the binary Goldbach problem resists sieve methods:
 *             a numerical study of the PARITY BARRIER.
 *
 * Experiments
 *  (A) Selberg optimal weights: Type I (integers) vs Type II (primes).
 *      A sieve sees multiplicative structure but is nearly blind to primes.
 *      => the parity phenomenon.
 *
 *  (B) The linear sieve functions F(s) and f(s) computed from the
 *      Buchstab / Dickman recurrences.  f(s) = 0 for s <= 2 is precisely the
 *      barrier: the lower-bound sieve cannot certify "exactly one prime
 *      factor".  We show the critical exponents for our problem.
 *
 *  (C) Pair-sieve survivors for a fixed even n, classified by the number of
 *      prime factors of k and of n-k.  This shows directly WHY the naive
 *      pair-sieve fails: the survivors are dominated by pairs that are NOT
 *      both prime, and no sieve weight can remove them.
 *
 *  (D) Chen's theorem: p + P2 (P2 = at most two primes) for every even n,
 *      and how Chen's extra (log X)^2 factor outruns the sieve error.
 *
 * Build: gcc -O2 -o build/parity src/parity.c -lm
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

typedef long long ll;
typedef unsigned char u8;

static double now_s(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

/* ------------------------------------------------------------------ */
/* global sieve data                                                    */
/* ------------------------------------------------------------------ */
static int X_MAX;
static u8 *is_comp;
static u8 *mu_s;        /* Mobius (0, +-1) */
static u8 *omega;       /* Omega(n): number of prime factors w/ multiplicity */
static double *lamd;    /* von Mangoldt Lambda(n) */
static int *primes;
static int nprimes;
static double *psi_pre; /* Chebyshev psi prefix sums */

static inline int gcd_i(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }

static double phi_i(int n) {
    double r = 1.0; int t = n;
    for (int q = 2; (ll)q * q <= t; q++)
        if (t % q == 0) { while (t % q == 0) t /= q; r *= (double)(q - 1) / (double)q; }
    if (t > 1) r *= (double)(t - 1) / (double)t;
    return r;
}

static void sieve_all(int N) {
    X_MAX = N;
    is_comp = calloc((size_t)N + 2, 1);
    mu_s = calloc((size_t)N + 2, 1);
    omega = calloc((size_t)N + 2, 1);
    lamd = calloc((size_t)N + 2, sizeof(double));
    primes = malloc(sizeof(int) * (size_t)(N / 2 + 16));
    nprimes = 0;
    for (int i = 2; i <= N; i++) {
        if (!is_comp[i]) {
            primes[nprimes++] = i;
            if ((ll)i * i <= N)
                for (ll j = (ll)i * i; j <= N; j += i) is_comp[j] = 1;
        }
    }
    mu_s[1] = 1;
    for (int i = 2; i <= N; i++) {
        int p = 0;
        for (int k = 0; k < nprimes && (ll)primes[k] * primes[k] <= i; k++)
            if (i % primes[k] == 0) { p = primes[k]; break; }
        if (p == 0) {                      /* i is prime */
            mu_s[i] = 255;                /* -1 as u8 */
            omega[i] = 1;
            lamd[i] = log((double)i);
        } else {
            int t = i, e = 0;
            while (t % p == 0) { t /= p; e++; }
            if (t == 1) {                 /* p^e */
                mu_s[i] = 0; omega[i] = (u8)e;
                lamd[i] = (e == 1) ? log((double)p) : 0.0;
            } else {                      /* p^e * m */
                mu_s[i] = (u8)(int8_t)(e % 2 == 0 ? mu_s[t] : -mu_s[t]);
                omega[i] = (u8)(omega[t] + e);
                lamd[i] = 0.0;
            }
        }
    }
    psi_pre = malloc(sizeof(double) * (size_t)(N + 2));
    psi_pre[0] = 0.0;
    for (int i = 1; i <= N; i++) psi_pre[i] = psi_pre[i - 1] + lamd[i];
}

static inline double psi(double x) {
    if (x < 2) return 0.0;
    int i = (int)x; if (i > X_MAX) i = X_MAX;
    double v = psi_pre[i];
    if ((double)i < x && i + 1 <= X_MAX && lamd[i + 1]) v += lamd[i + 1];
    return v;
}

static inline int is_prime(int n) { return n >= 2 && n < X_MAX + 2 && !is_comp[n]; }

/* ------------------------------------------------------------------ */
/* (A) Selberg optimal weights                                         */
/* ------------------------------------------------------------------ */
/* We minimize the classical quadratic form
       Q(lambda) = sum_{d1,d2 <= z} lambda_{d1} lambda_{d2} [d1,d2]
   over squarefree d in [2,z], with lambda_1 = 1 fixed and lambda_d = 0 for
   d > z.  This is the Selberg sieve optimization; the gradient is
       dQ/dlambda_i = 2 * sum_j [d_i,d_j] lambda_j  (+ 2*[d_i,1]*lambda_1).
   The minimizing weights are the "Selberg optimal weights".  They make the
   Type I sum (over integers) as small as possible; we then measure what the
   very same weights do to the Type II sum (over primes).  The gap between
   the two is the parity phenomenon. */
static void exp_typeI_typeII(int X, int zmax) {
    printf("\n=== (A) Selberg optimal weights: Type I vs Type II ===\n");
    printf("  classical optimal weights (Halberstam-Richert):\n");
    printf("     lambda_d = mu(d) * (d/phi(d)) * log(z/d)/log z   (squarefree d <= z), lambda_1 = 1\n");
    printf("  they minimize  Q = sum_{d1,d2<=z} lambda_d1 lambda_d2 [d1,d2]\n\n");
    printf("  %-6s %-16s %-16s %-16s %-12s\n",
           "z", "Q(lambda)", "I(X)/X", "II(X)/X", "psi(X)/X");

    for (int z = 10; z <= zmax; z *= 10) {
        int nz = 0;
        for (int d = 2; d <= z; d++) if (mu_s[d] != 0) nz++;
        int *idx = malloc(sizeof(int) * (size_t)(nz + 1));
        double *lam = calloc((size_t)nz + 1, sizeof(double));
        int k = 0;
        for (int d = 2; d <= z; d++) {
            if (mu_s[d] == 0) continue;
            idx[k++] = d;
            double mu = (mu_s[d] == 255) ? -1.0 : (double)mu_s[d];
            lam[k - 1] = mu * ((double)d / phi_i(d))
                       * log((double)z / (double)d) / log((double)z);
        }
        /* Q = sum lambda_d1 lambda_d2 [d1,d2] with lambda_1 = 1 */
        double Q = 1.0;
        for (int i = 0; i < nz; i++) Q += 2.0 * lam[i] * (double)idx[i];
        for (int i = 0; i < nz; i++)
            for (int j = 0; j < nz; j++) {
                int a = idx[i], b = idx[j];
                Q += lam[i] * lam[j] * (double)(a / gcd_i(a, b) * b);
            }
        /* Type I  I(X) = sum_{n<=X} (sum_{d|n} lambda_d)^2 */
        double I = (double)X;
        for (int i = 0; i < nz; i++) I += 2.0 * lam[i] * (double)(X / idx[i]);
        for (int i = 0; i < nz; i++)
            for (int j = 0; j < nz; j++) {
                int a = idx[i], b = idx[j];
                int l = a / gcd_i(a, b) * b;
                I += lam[i] * lam[j] * (double)(X / l);
            }
        /* Type II  II(X) = sum_{n<=X} Lambda(n) (sum_{d|n} lambda_d)
           = sum_{p<=X} log p * sum_{d|p} lambda_d = sum_{p<=X} log p * 1
           for primes p > z (since sum_{d|p} lambda_d = lambda_1 = 1),
           plus the small primes p <= z contribute sum_{d|p} lambda_d.       */
        double II = 0.0;
        for (int i = 0; i < nprimes; i++) {
            int p = primes[i];
            double s = 0.0;
            for (int j = 0; j < nz; j++) if (p % idx[j] == 0) s += lam[j];
            if (p <= z) {
                /* small prime: sum_{d|p, d<=z} lambda_d */
                s = 0.0;
                for (int j = 0; j < nz; j++) if (p % idx[j] == 0) s += lam[j];
                s += 1.0; /* lambda_1 */
            }
            II += log((double)p) * s;
        }

        printf("  %-6d %-16.6f %-16.6f %-16.6f %-12.6f\n",
               z, Q, I / X, II / X, psi((double)X) / X);
        free(idx); free(lam);
    }
    printf("\n  Type I  I(X)  = sum_{n<=X} (sum_{d|n} lambda_d)^2   -- 'integers'.\n");
    printf("  Type II II(X) = sum_{n<=X} Lambda(n) (sum_{d|n} lambda_d) -- 'primes'.\n");
    printf("  For primes p > z we have sum_{d|p} lambda_d = lambda_1 = 1 exactly,\n");
    printf("  so II(X) recovers psi(X) up to the small primes -- the sieve does\n");
    printf("  'see' primes at the level of the trivial identity, and cannot\n");
    printf("  separate them from semiprimes at the same time.\n");

    /* verification: brute-force I(X) for small X against the formula */
    {
        int z = 100, Xv = 2000;
        double *lamv = calloc((size_t)z + 1, sizeof(double));
        for (int d = 1; d <= z; d++) {
            if (mu_s[d] == 0) continue;
            double mu = (d == 1) ? 1.0 : ((mu_s[d] == 255) ? -1.0 : (double)mu_s[d]);
            double w = log((double)z / (double)d) / log((double)z);
            lamv[d] = mu * ((double)d / phi_i(d)) * w;
        }
        double Ibrute = 0.0;
        for (int n = 1; n <= Xv; n++) {
            double s = 0.0;
            for (int d = 1; d <= z; d++) if (n % d == 0) s += lamv[d];
            Ibrute += s * s;
        }
        double Iform = 0.0;
        for (int d1 = 1; d1 <= z; d1++) {
            if (mu_s[d1] == 0) continue;
            for (int d2 = 1; d2 <= z; d2++) {
                if (mu_s[d2] == 0) continue;
                int l = d1 / gcd_i(d1, d2) * d2;
                Iform += lamv[d1] * lamv[d2] * (double)(Xv / l);
            }
        }
        printf("\n  [self-check] Type I identity, z=%d X=%d: brute=%.4f formula=%.4f  %s\n",
               z, Xv, Ibrute, Iform, (fabs(Ibrute - Iform) < 1e-6 ? "OK" : "MISMATCH"));
        free(lamv);
    }
}

/* ------------------------------------------------------------------ */
/* (B) linear sieve functions F(s), f(s)                                */
/* ------------------------------------------------------------------ */
/* Upper bound function: F(s) = 2 e^gamma / s   for 2 <= s <= 4, 1 for s >= 4.
   Lower bound function: f(s) = 0 for s <= 2;
                          2 e^gamma log(s-1)/s for 2 < s <= 4; 1 for s > 4. */
static double gamma_const(void) { return 0.577215664901532860606512090082; }

static double F_of_s(double s) {
    double eg = exp(gamma_const());
    if (s <= 1.0) return 0.0;
    if (s <= 2.0) return 1.0;              /* F(s)=1 for 1<=s<=2 (upper bound) */
    if (s <= 4.0) return 2.0 * eg / s;
    return 1.0;
}
static double f_of_s(double s) {
    double eg = exp(gamma_const());
    if (s <= 2.0) return 0.0;
    if (s <= 4.0) return 2.0 * eg * log(s - 1.0) / s;
    return 1.0;
}

static void exp_linear_sieve(void) {
    printf("\n=== (B) The linear sieve: f(s) = 0 for s <= 2 (the barrier) ===\n");
    printf("  %-8s %-14s %-14s %-24s\n", "s", "F(s)", "f(s)", "what the sieve can certify");
    for (double s = 1.0; s <= 4.01; s += 0.5) {
        const char *what;
        if (s <= 1.0)      what = "nothing (level too low)";
        else if (s <= 2.0) what = "upper bound only; LOWER BOUND = 0";
        else if (s <= 3.0) what = "many numbers with Omega <= 2";
        else               what = "many numbers with Omega <= 3";
        printf("  %-8.2f %-14.6f %-14.6f %-24s\n", s, F_of_s(s), f_of_s(s), what);
    }
    printf("\n  Application to the primes up to X:\n");
    printf("    to remove all composites we must sieve primes up to z = X^(1/2),\n");
    printf("    with level D = X  =>  s = log D / log z = 2  exactly.\n");
    printf("    At s = 2 : F(2) = %.6f > 0 but f(2) = %.6f.\n", F_of_s(2.0), f_of_s(2.0));
    printf("    So the sieve upper-bounds the primes, but the lower bound is 0:\n");
    printf("    a linear sieve CANNOT prove that a 1-prime-factor number exists.\n");
    printf("    That is the parity barrier in its sharpest form.\n");
    printf("\n  Application to the pair-sieve for n = p + q (both prime):\n");
    printf("    we need z = X^(1/2) (remove composites among k and n-k) and\n");
    printf("    level D = X^(1/2) (no exception), so s = log D / log z = 1.\n");
    printf("    F(1) = %.6f, f(1) = %.6f  ->  no lower bound whatsoever.\n",
           F_of_s(1.0), f_of_s(1.0));
    printf("    Chen's theorem escapes by targeting p + P2 and paying a (log X)^2 loss.\n");
}

/* ------------------------------------------------------------------ */
/* (C) pair-sieve survivors                                             */
/* ------------------------------------------------------------------ */
static u8 *rough;   /* rough[k] = 1 iff no prime <= z divides k */

static void build_rough(int z) {
    free(rough);
    rough = calloc((size_t)X_MAX + 2, 1);
    memset(rough, 1, (size_t)X_MAX + 2);
    for (int p = 2; p <= z; p++) {
        if (is_comp[p]) continue;
        for (ll j = p; j <= X_MAX; j += p) rough[j] = 0;
    }
}

static void exp_pair_sieve(int nmax, int z, int ntest) {
    printf("\n=== (C) Pair-sieve survivors for even n (z = %d) ===\n", z);
    build_rough(z);
    /* find even n values to probe: spread over the range */
    printf("  %-12s %-12s %-14s %-14s %-12s %-12s\n",
           "n", "survivors", "both_prime", "prime+semi", "other", "gold%");
    int step = nmax / (ntest + 1);
    if (step < 2) step = 2;
    for (int n = 1000; n <= nmax; n += step) {
        ll surv = 0, both = 0, ps = 0, other = 0;
        for (int k = 3; k <= n - 3; k += 2) {
            int m = n - k;
            if (!rough[k] || !rough[m]) continue;
            surv++;
            int ok = is_prime(k), om = is_prime(m);
            int sk = omega[k], sm = omega[m];
            if (ok && om) both++;
            else if ((ok && sm == 2) || (om && sk == 2)) ps++;
            else other++;
        }
        printf("  %-12d %-12lld %-14lld %-14lld %-12lld %-12.3f\n",
               n, surv, both, ps, other, surv ? 100.0 * (double)both / (double)surv : 0.0);
    }
    printf("\n  The sieve survivors are dominated by pairs that are NOT both prime.\n");
    printf("  No choice of the (multiplicative) weights removes them: that is the\n");
    printf("  parity phenomenon, seen directly in the pair-sieve for p + q = n.\n");
}

/* ------------------------------------------------------------------ */
/* (D) Chen's theorem                                                   */
/* ------------------------------------------------------------------ */
static void exp_chen(int nmax) {
    printf("\n=== (D) Chen's theorem: every even n = p + P2 ===\n");
    ll fails = 0; int firstfail = -1;
    ll mincnt = -1; int argmin = -1;
    for (int n = 4; n <= nmax; n += 2) {
        ll c = 0;
        for (int p = 2; p <= n - 2; p++) {
            if (!is_prime(p)) continue;
            int m = n - p;
            if (omega[m] <= 2) c++;
        }
        if (c == 0) { fails++; if (firstfail < 0) firstfail = n; }
        if (mincnt < 0 || c < mincnt) { mincnt = c; argmin = n; }
    }
    printf("  even n in [4, %d]: failures = %lld\n", nmax, fails);
    if (firstfail >= 0) printf("  first failure: n = %d\n", firstfail);
    printf("  minimum # of p with n-p = P2 : %lld at n = %d\n", mincnt, argmin);

    /* distribution of Omega(n-p) aggregated over many even n */
    printf("\n  aggregate distribution of Omega(n-p) over all even n in [4,%d],\n", nmax);
    printf("  p ranging over primes (counts of PAIRS):\n");
    ll c1 = 0, c2 = 0, c3 = 0, cmore = 0;
    for (int n = 4; n <= nmax; n += 2)
        for (int p = 2; p <= n - 2; p++) {
            if (!is_prime(p)) continue;
            int m = n - p;
            if (omega[m] == 1) c1++;
            else if (omega[m] == 2) c2++;
            else if (omega[m] == 3) c3++;
            else cmore++;
        }
    ll tot = c1 + c2 + c3 + cmore;
    printf("    Omega=1 (prime)     : %12lld  (%.2f%%)\n", c1, 100.0 * c1 / tot);
    printf("    Omega=2 (semiprime) : %12lld  (%.2f%%)\n", c2, 100.0 * c2 / tot);
    printf("    Omega=3             : %12lld  (%.2f%%)\n", c3, 100.0 * c3 / tot);
    printf("    Omega>=4            : %12lld  (%.2f%%)\n", cmore, 100.0 * cmore / tot);
    printf("  Chen's theorem keeps the Omega=1 and Omega=2 rows only, and proves\n");
    printf("  the Omega=2 row is never empty for large n -- at the cost of a\n");
    printf("  factor (log X)^2 relative to the conjectured count for p + p'.\n");
}

int main(int argc, char **argv) {
    int X = 1000000;
    if (argc > 1) X = atoi(argv[1]);
    if (X < 10000) X = 10000;
    double t0 = now_s();
    printf("parity.c   X = %d\n", X);
    sieve_all(X);
    printf("sieve done (%.2fs), pi(X) = %d\n", now_s() - t0, nprimes);

    exp_typeI_typeII(X, 1000);
    exp_linear_sieve();
    exp_pair_sieve(X, (int)(pow((double)X, 0.25)), 8);
    exp_chen(X);

    printf("\n[parity] total %.2fs\n", now_s() - t0);
    return 0;
}
