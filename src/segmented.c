/*
 * segmented.c — Memory-light, fully rigorous verification of the binary
 *               Goldbach conjecture up to an arbitrary bound.
 *
 * Why a separate algorithm?  The FFT verifier in goldbach.c needs an
 * O(N)-sized complex array (4 bytes*2*2^ceil(log2 2N)), which does not fit
 * in this machine's 3 GB at N = 10^8.  The segmented sieve needs only
 * O(block) memory and scales to N = 10^9 and beyond.
 *
 * Method (this is the standard production technique, e.g. Oliveira e Silva,
 * Herzog & Pardi, "Empirical verification of the even Goldbach conjecture
 * and computation of prime gaps up to 4*10^18", Math. Comp. 83 (2014)):
 *
 *   1. Sieve a window [L - Pmax, R] of the integers by a segmented sieve,
 *      giving exact primality for every integer in that window.
 *   2. For every even n in [L, R], look for a prime p <= Pmax with n - p
 *      prime.  As soon as such a p is found, n is VERIFIED: we have
 *      exhibited an explicit decomposition n = p + (n - p) with both terms
 *      prime.  This is a proof for that n, not a probabilistic test.
 *   3. The (empirically extremely rare) even n for which no p <= Pmax works
 *      are collected and reported as the "hard set"; they can then be
 *      attacked with a deeper method (e.g. the FFT count).
 *
 * The verification is therefore complete whenever the hard set is empty.
 *
 * Build: gcc -O3 -o build/segmented src/segmented.c -lm
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

typedef long long ll;
typedef unsigned long long ull;

static double now_s(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

/* ---------------- base primes up to sqrt(N) ---------------- */
static int *base_primes;
static int nbase;

static void build_base_primes(int limit) {
    uint8_t *comp = calloc((size_t)limit + 1, 1);
    base_primes = malloc(sizeof(int) * (size_t)(limit / 2 + 64));
    nbase = 0;
    for (int i = 2; i <= limit; i++) {
        if (!comp[i]) {
            base_primes[nbase++] = i;
            if ((ll)i * i <= limit)
                for (ll j = (ll)i * i; j <= limit; j += i) comp[j] = 1;
        }
    }
    free(comp);
}

/* ---------------- segmented sieve ----------------
   Marks primality for all integers in [lo, hi].  `is_p` must have room for
   hi-lo+1 bytes; 1 = prime candidate, 0 = composite.                  */
static void segmented_sieve(ll lo, ll hi, uint8_t *is_p) {
    ll len = hi - lo + 1;
    memset(is_p, 1, (size_t)len);
    if (lo <= 1) {
        for (ll v = lo; v <= 1 && v <= hi; v++) is_p[v - lo] = 0;
        if (lo <= 0) for (ll v = lo; v <= 0 && v <= hi; v++) is_p[v - lo] = 0;
    }
    int limit = (int)(sqrt((double)hi) + 1.0);
    if (limit > nbase) limit = nbase;
    for (int i = 0; i < limit; i++) {
        int p = base_primes[i];
        ll start = ((lo + p - 1) / p) * p;
        if (start < (ll)p * p) start = (ll)p * p;
        for (ll v = start; v <= hi; v += p) is_p[v - lo] = 0;
    }
}

/* ---------------- main verification ---------------- */
int main(int argc, char **argv) {
    ll N = 1000000000LL;
    ll Pmax = 100000;                 /* largest p we try as the smaller summand */
    ll block = 1LL << 24;             /* 16.7M integers per block */
    if (argc > 1) N = atoll(argv[1]);
    if (argc > 2) Pmax = atoll(argv[2]);
    if (argc > 3) block = atoll(argv[3]);
    if (Pmax < 3) Pmax = 3;

    double t0 = now_s();
    printf("=== segmented Goldbach verification ===\n");
    printf("N      = %lld\n", N);
    printf("Pmax   = %lld   (small primes tried as the smaller summand)\n", Pmax);
    printf("block  = %lld\n\n", block);

    /* small primes up to Pmax */
    int *sp = malloc(sizeof(int) * (size_t)(Pmax / 2 + 64));
    int nsp = 0;
    {
        uint8_t *comp = calloc((size_t)Pmax + 1, 1);
        for (int i = 2; i <= Pmax; i++) {
            if (!comp[i]) {
                sp[nsp++] = i;
                if ((ll)i * i <= Pmax)
                    for (ll j = (ll)i * i; j <= Pmax; j += i) comp[j] = 1;
            }
        }
        free(comp);
    }
    printf("small primes: %d (up to %d)\n", nsp, sp[nsp - 1]);

    build_base_primes((int)(sqrt((double)N) + 2.0));
    printf("base primes up to sqrt(N): %d\n\n", nbase);

    ll checked = 0, verified = 0;
    ll hard_count = 0;
    ll max_tries = 0;
    double sum_tries = 0;
    ll *hard = NULL; int nhard = 0; int hardcap = 0;

    uint8_t *win = NULL;
    ll win_cap = 0;

    for (ll L = 4; L <= N; L += block) {
        ll R = L + block - 1;
        if (R > N) R = N;
        ll wlo = L - Pmax; if (wlo < 0) wlo = 0;
        ll wlen = R - wlo + 1;
        if (wlen > win_cap) {
            free(win);
            win_cap = wlen + 1024;
            win = malloc((size_t)win_cap);
            if (!win) { fprintf(stderr, "oom win %lld\n", wlen); exit(1); }
        }
        segmented_sieve(wlo, R, win);

        for (ll n = L; n <= R; n += 2) {
            checked++;
            int found = -1;
            int tries = 0;
            for (int i = 0; i < nsp; i++) {
                int p = sp[i];
                if ((ll)p > n / 2) break;
                ll q = n - p;
                if (q >= wlo && q <= R && win[q - wlo]) { found = p; tries = i + 1; break; }
                tries = i + 1;
            }
            if (found > 0) {
                verified++;
                sum_tries += tries;
                if (tries > max_tries) max_tries = tries;
            } else {
                hard_count++;
                if (nhard >= hardcap) {
                    hardcap = hardcap ? hardcap * 2 : 256;
                    hard = realloc(hard, sizeof(ll) * (size_t)hardcap);
                }
                hard[nhard++] = n;
            }
        }
        if ((L / block) % 20 == 0)
            fprintf(stderr, "  ... up to %lld  (%.1fs, checked %lld, hard %lld)\n",
                    R, now_s() - t0, checked, hard_count);
    }

    printf("\n=== RESULT ===\n");
    printf("even n checked            : %lld\n", checked);
    printf("verified by explicit p    : %lld\n", verified);
    printf("hard set (no p <= Pmax)   : %lld\n", hard_count);
    printf("avg primes tried per n    : %.4f\n", verified ? sum_tries / (double)verified : 0.0);
    printf("max primes tried for one n: %lld\n", max_tries);
    printf("elapsed                   : %.1f s\n", now_s() - t0);

    if (nhard) {
        printf("\nhard set (first 40):\n");
        for (int i = 0; i < nhard && i < 40; i++) printf("  %lld\n", hard[i]);
        if (nhard <= 40) {
            /* try harder on the hard set: allow p up to 10*Pmax */
            printf("\nre-testing hard set with p <= %lld ...\n", 10 * Pmax);
            int sp2n = 0; int *sp2 = malloc(sizeof(int) * (size_t)(10 * Pmax / 2 + 64));
            uint8_t *comp = calloc((size_t)(10 * Pmax) + 1, 1);
            for (int i = 2; i <= 10 * Pmax; i++) {
                if (!comp[i]) {
                    sp2[sp2n++] = i;
                    if ((ll)i * i <= 10 * Pmax)
                        for (ll j = (ll)i * i; j <= 10 * Pmax; j += i) comp[j] = 1;
                }
            }
            free(comp);
            ll solved = 0, still = 0;
            for (int i = 0; i < nhard; i++) {
                ll n = hard[i];
                ll wlo2 = n - 10 * Pmax; if (wlo2 < 0) wlo2 = 0;
                uint8_t *w2 = malloc((size_t)(n - wlo2 + 1));
                segmented_sieve(wlo2, n, w2);
                int ok = 0;
                for (int k = 0; k < sp2n && !ok; k++) {
                    int p = sp2[k];
                    if ((ll)p > n / 2) break;
                    ll q = n - p;
                    if (w2[q - wlo2]) { ok = 1; }
                }
                free(w2);
                if (ok) solved++; else { still++; printf("  STILL HARD: %lld\n", n); }
            }
            printf("hard set resolved by deeper search: %lld, still hard: %lld\n", solved, still);
            free(sp2);
        }
    }

    free(win); free(hard); free(sp); free(base_primes);
    return hard_count ? 1 : 0;
}
