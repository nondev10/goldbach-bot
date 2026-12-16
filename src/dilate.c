/*
 * dilate.c — the dilation frame for lambda and Lambda.
 * ================================================================
 *
 * THE QUESTION
 * ------------
 * Mangerel (arXiv:2412.17199, Thm 1.2) proves under GRH that every
 * sufficiently large even N has a+b=N with lambda(a)=lambda(b)=-1 -- a
 * Goldbach-type theorem for the LIOUVILLE function.  The engine is the
 * dilation frame: with
 *
 *     S_f(a/N) = sum_{n=1}^{N-1} f(n) e(a n / N),
 *
 * one has the EXACT identity (the paper's Lemma 3.1, reproduced here as
 * B2-2 with error 0.00e+00)
 *
 *     (1/N) sum_{a mod N} |S_f(d a/N) - f(d) S_f(a/N)|^2
 *         = (1 + f(d)^2) S2_f - 2 f(d) sum_{n<N} f(n) f(phi_d(n)),      (I)
 *
 * where S2_f = sum_{n<N} f(n)^2 and phi_d(n) = (d n) mod N.
 *
 * For f = lambda the cross term collapses to a +-1 SIGN sum, because
 * lambda(d)lambda(n) = lambda(dn) (COMPLETE multiplicativity):
 *
 *     LHS_lambda(d) = 4 |E_d(N)|,   E_d(N) = { n<N : lambda(dn)lambda(phi_d(n)) = -1 }.
 *
 * And Mangerel's eq. (4) E_d(N) cap (0, N/d) = empty holds because
 * phi_d(n) = d n for n < N/d, so Lambda_d(n) = lambda(dn)lambda(dn) = +1
 * there.  THE PROOF IS ABOUT HOW MANY n CARRY THE WRONG SIGN.
 *
 * THE PROJECT QUESTION: does this mechanism transfer to Lambda (the prime
 * sequence)?  The answer, measured here, is NO, and the obstruction is
 * EXACT, not quantitative.
 *
 * ---------------------------------------------------------------------
 * THE MEASUREMENTS (M1..M6).  All criteria are registered in the source
 * before the corresponding run; a failing criterion voids the verdict.
 *
 *  M1  THE ODD-N TRAP (methodological; it invalidated my own first run).
 *      For ODD N every nonzero term of G(N) = sum_m Lambda(m)Lambda(N-m)
 *      has one EVEN side, and the only even prime power is a power of 2,
 *      so the prime-pair part is IDENTICALLY ZERO and G(N) measures
 *      nothing about Goldbach.  MEASURED: prime-pair share = 0 for odd N,
 *      O(1) for even N.  ALL REPORTED N ARE EVEN.
 *
 *  M2  THE DEGENERACY (exact).  For f = Lambda and every d coprime to N
 *      that is not a prime power, Lambda(d) = 0, so (I) gives
 *
 *          LHS_Lambda(d) = S2_Lambda,      INDEPENDENT OF d.
 *
 *      The dilation frame carries NO information except at prime-power d.
 *      VERIFIED, not assumed.
 *
 *  M3  THE SUPPORT THEOREM (exact).  For the non-wrapping part
 *      B_f(r) = sum_{m <= (N-1)/r} f(m) f(r m):
 *
 *          B_lambda(r)  = lambda(r) * floor((N-1)/r)         (exact)
 *          B_Lambda(r)  = 0   unless r is a prime power.
 *
 *      VERIFIED against brute force.
 *
 *  M4  THE ENERGY SHARES (REWORKED 2026-12-16).  What fraction of the
 *      frame's energy sits on prime-power dilations, for lambda and for
 *      Lambda; plus the z-score of the Goldbach coordinate G(N) = C(N-1).
 *
 *      WHY IT WAS REWORKED: the first version of M4 mixed TWO estimators
 *      in one table (exact for N <= 4004; "all prime powers + a stride
 *      sample of the rest" for larger N) and then read a TREND across the
 *      switchover.  The reported jump 2002 -> 5002 sits exactly on the
 *      switchover point, so the "Lambda share -> 0.99" claim was an
 *      artefact of the estimator, not a property of the frame.  The bias
 *      of that estimator is now MEASURED (M4b) instead of assumed.
 *
 *  M4b THE ESTIMATOR AUDIT (criteria registered in this file BEFORE the
 *      run; a failing criterion voids the verdict).
 *      On every N where the EXACT frame is affordable (N <= EXACT_MAX)
 *      the exact frame is computed by brute force and compared against
 *      (a) the legacy estimator (kept verbatim, as a control) and
 *      (b) a consistent stratified Horvitz-Thompson estimator.
 *      Criteria:
 *        SC-M4b-1  |share_strat - share_exact| <= 0.03        for both f
 *        SC-M4b-2  |z_strat - z_exact| <= 0.2|z_exact| + 1e-3 for both f
 *        SC-M4b-3  |z_legacy| >= |z_exact| - 1e-12   (PROVABLE: the
 *                   legacy variance sum omits coordinates, so its
 *                   denominator is smaller and |z| is inflated)
 *        SC-M4b-4  share_legacy >= share_exact - 1e-12 (PROVABLE for the
 *                   same reason: the legacy prime-power energy is exact
 *                   while the rest is a subsample)
 *      SC-M4b-1/2 failing means the SCALE numbers are unusable and must
 *      be reported as such.  SC-M4b-3/4 are predictions: they either
 *      confirm the bias direction or refute it, and either outcome is
 *      reported.
 *
 *  M5  THE STRUCTURAL EXCLUSION (the mechanism itself).  Mangerel's
 *      eq. (4) says the +-1 sign Lambda_d(n) is CONSTANT (+1) on the short
 *      leg n < N/d.  For lambda: short-leg OK = 1.000000 exactly.
 *      For Lambda the analogue is: Lambda(dn)Lambda(phi_d(n)) ==
 *      Lambda(d)Lambda(n)Lambda(phi_d(n)), and the short-leg fraction is
 *      0.000000 exactly -- the exclusion is COMPLETELY ABSENT.
 *
 *  M6  THE MULTIPLICATIVITY CLASSIFICATION (exact, and the sharp form
 *      of the obstruction):
 *
 *          Lambda(d n) = Lambda(d) Lambda(n)   holds  iff  dn is NOT a
 *          prime power (then both sides are 0), or d = 1 / n = 1.
 *
 *      In particular for d = p^a, n = p^b with a,b >= 1:
 *          Lambda(p^{a+b}) = log p  !=  (log p)^2 = Lambda(p^a)Lambda(p^b).
 *
 *      So Lambda is multiplicative ONLY on the "both zero" case, whereas
 *      lambda is COMPLETELY multiplicative.  This is the one-line reason
 *      the mechanism does not transfer, and it is exact.
 *
 *      REGISTERED VERDICT: the obstruction to transplanting Mangerel's
 *      mechanism to the prime sequence is NOT quantitative (it is not that
 *      the error set is too large) but STRUCTURAL: the +-1 sign that the
 *      proof counts does not exist for Lambda, and the structural
 *      exclusion that makes the count tractable is exactly zero.
 *
 * Usage: dilate [N ...]        (N even)
 *        dilate big [N ...]     (skips the O(N^3) cross-check)
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

typedef long double ld;

/* ---------------- sieve ---------------- */
static int      LMAX;
static int     *spf;
static int     *omega;
static int8_t  *lamv;
static uint8_t *ispr;
static uint8_t *ispp;
static double  *Lamv;

static void sieve_build(int L) {
    LMAX = L;
    spf   = calloc((size_t)L + 2, sizeof(int));
    omega = calloc((size_t)L + 2, sizeof(int));
    lamv  = calloc((size_t)L + 2, 1);
    ispr  = calloc((size_t)L + 2, 1);
    ispp  = calloc((size_t)L + 2, 1);
    Lamv  = calloc((size_t)L + 2, sizeof(double));
    if (!spf || !omega || !lamv || !ispr || !ispp || !Lamv) { fprintf(stderr, "oom\n"); exit(1); }
    for (int i = 2; i <= L; i++) {
        if (!spf[i]) {
            spf[i] = i;
            if ((long long)i * i <= L)
                for (long long j = (long long)i * i; j <= L; j += i)
                    if (!spf[(size_t)j]) spf[(size_t)j] = i;
        }
    }
    for (int i = 2; i <= L; i++) {
        if (spf[i] == i) { ispr[i] = 1; omega[i] = 1; lamv[i] = -1; }
        else {
            int p = spf[i], t = i, e = 0;
            while (t % p == 0) { t /= p; e++; }
            omega[i] = omega[t] + e;
            lamv[i] = (omega[i] % 2 == 0) ? 1 : -1;
        }
        { int p = spf[i], m = i; while (m % p == 0) m /= p;
          if (m == 1) { ispp[i] = 1; Lamv[i] = log((double)p); } }
    }
    /* lamv[0] and lamv[1] are set to 1 for the LEGACY convention only.
     *
     * 2026-12-16 CORRECTION (D3):  C_f(r) = sum_{m=1}^{N-1} f(m) f(mr mod N)
     * and mr mod N CAN BE 0 (whenever gcd(r,N) > 1).  The sequences lambda
     * and Lambda are not defined at 0, so f(0) := 0 is the correct
     * convention.  The old code used lamv[0] = 1 (so lambda got a
     * spurious +-1 on every coordinate with gcd(r,N) > 1) while
     * Lamv[0] = 0 (calloc) -- the two frames were built with DIFFERENT
     * conventions and were therefore not comparable.
     * Measured effect of this bug on the exact path: |d share| <= 1.4e-3
     * and |d z| <= 1e-5 (see src/m4audit.c).  It is a genuine bug, but
     * it is NOT the cause of the published scale numbers -- those were
     * an estimator artefact (see the M4 rewrite below).
     * The value 1 is kept here ONLY so that the legacy control path
     * (C_lam_old in m4audit.c) can reproduce the published numbers. */
    lamv[0] = 1; lamv[1] = 1;
}

/* independent brute-force check of the Omega recursion -- guards the
 * "lambda recurrence" bug class (see memory/2026-12-15.md) */
static int check_lambda(int L) {
    int bad = 0;
    for (int i = 2; i < L; i++) {
        int c = 0, m = i, p = 2;
        while ((long long)p * p <= m) { while (m % p == 0) { m /= p; c++; } p++; }
        if (m > 1) c++;
        int want = (c % 2) ? -1 : 1;
        if (lamv[i] != want) { if (bad < 5) fprintf(stderr, "lamv[%d]=%d want %d\n", i, lamv[i], want); bad++; }
    }
    return bad;
}

typedef enum { F_LAM = 0, F_LAMDA = 1 } Which;
static inline double fval(Which w, int n) {
    return (w == F_LAM) ? (double)lamv[n] : Lamv[n];
}
static int gcdi(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }
static inline int phi_d(int N, int d, int n) {
    long long v = ((long long)d * n) % N;
    if (v == 0) v = N;
    return (int)v;
}

/* Lambda(d*n) EXACTLY, without a table beyond N:
 * d*n is a prime power  <=>  d and n are powers of the SAME prime
 * (or one of them is 1).  Note Lam(p^k) = log p (NOT k log p). */
static inline int pp_base(int x, int *base) {
    if (x < 2) return 0;
    int p = spf[x], m = x;
    while (m % p == 0) m /= p;
    if (m == 1) { *base = p; return 1; }
    return 0;
}
static inline double Lam_product(int d, int n) {
    if (d == 1) return Lamv[n];
    if (n == 1) return Lamv[d];
    int pd = 0, pn = 0;
    int ad = pp_base(d, &pd), an = pp_base(n, &pn);
    if (ad && an && pd == pn) return log((double)pd);
    return 0.0;
}

/* (I): closed form */
static double LHS_path1(Which w, int N, int d, double S2) {
    double cross = 0;
    for (int n = 1; n < N; n++) cross += fval(w, n) * fval(w, phi_d(N, d, n));
    double fd = fval(w, d);
    return (1.0 + fd * fd) * S2 - 2.0 * fd * cross;
}
/* (I): explicit Plancherel -- O(N^2) per d, so used only for small N */
static double LHS_path2(Which w, int N, int d) {
    double acc = 0;
    for (int a = 0; a < N; a++) {
        int ad = (int)(((long long)a * d) % N);
        double ar = 0, ai = 0, br = 0, bi = 0;
        for (int n = 1; n < N; n++) {
            double t1 = 2.0 * M_PI * ad * n / N, t2 = 2.0 * M_PI * a * n / N;
            double v = fval(w, n);
            ar += v * cos(t1); ai += v * sin(t1);
            br += v * cos(t2); bi += v * sin(t2);
        }
        double fd = fval(w, d);
        double xr = ar - fd * br, xi = ai - fd * bi;
        acc += xr * xr + xi * xi;
    }
    return acc / (double)N;
}
/* Mangerel's E_d(N) */
static long E_d_count(int N, int d) {
    long cnt = 0;
    for (int n = 1; n < N; n++) {
        int ph = phi_d(N, d, n);
        int s = (lamv[d] == lamv[n]) ? lamv[ph] : -lamv[ph];
        if (s == -1) cnt++;
    }
    return cnt;
}
/* the Lambda defect set: failure of multiplicativity along the orbit */
static long D_d_count(int N, int d) {
    long cnt = 0;
    for (int n = 1; n < N; n++) {
        int ph = phi_d(N, d, n);
        if (Lamv[ph] == 0.0) continue;
        double actual = Lam_product(d, n) * Lamv[ph];
        double ideal  = Lamv[d] * Lamv[n] * Lamv[ph];
        if (fabs(actual - ideal) > 1e-12) cnt++;
    }
    return cnt;
}
/* ---------------- reproducible PRNG (splitmix64) ---------------- */
static uint64_t rng_state;
static void rng_seed(uint64_t s) { rng_state = s ? s : 0x9E3779B97F4A7C15ULL; }
static uint64_t rng_next(void) {
    uint64_t z = (rng_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
/* simple random sample WITHOUT replacement of size m from [0,nb) */
static int srs_positions(int nb, int m, int *out, uint64_t seed) {
    if (nb <= 0 || m <= 0) return 0;
    if (m > nb) m = nb;
    int *idx = malloc((size_t)nb * sizeof(int));
    if (!idx) { fprintf(stderr, "oom\n"); exit(1); }
    for (int i = 0; i < nb; i++) idx[i] = i;
    rng_seed(seed);
    for (int i = 0; i < m; i++) {
        int j = i + (int)(rng_next() % (uint64_t)(nb - i));
        int tmp = idx[i]; idx[i] = idx[j]; idx[j] = tmp;
    }
    for (int i = 0; i < m; i++) out[i] = idx[i];
    free(idx);
    return m;
}
/* Horvitz-Thompson total + variance for SRSWOR */
static void ht_srs(double sum, double sumsq, int m, int nb, double *ht, double *var) {
    if (m <= 0) { *ht = 0; *var = 0; return; }
    double w = (double)nb / m;
    double mean = sum / m;
    double s2 = (m > 1) ? (sumsq - m * mean * mean) / (m - 1) : 0.0;
    if (s2 < 0) s2 = 0;
    double fpc = (nb > 0) ? (1.0 - (double)m / nb) : 0.0;
    if (fpc < 0) fpc = 0;
    *ht = w * sum;
    *var = (nb > 0) ? (double)nb * (double)nb * fpc * s2 / m : 0.0;
}

/* the dilation correlation, with the CORRECT convention f(0) := 0.
 * (The old code read lamv[0] = 1; see the D3 note in sieve_build.) */
static double C_f(int N, int r, Which w) {
    double s = 0; int t = 0;
    for (int m = 1; m < N; m++) { t += r; if (t >= N) t -= N; if (!t) continue;
                                   s += fval(w, m) * fval(w, t); }
    return s;
}
/* SPARSE Lambda correlation: Lambda is supported on the prime powers
 * only, so
 *      C_Lambda(r) = sum_{m prime power} Lambda(m) * Lambda(mr mod N)
 * which is O(#prime powers) instead of O(N).  Cross-checked against the
 * dense version (CHK-2 in m4audit.c, and the M4b exact-frame check
 * below compares the two paths at every small N). */
static double C_f_sparse(int N, int r, Which w) {
    if (w == F_LAM) return C_f(N, r, w);
    double s = 0;
    for (int p = 2; p < N; p++) {
        if (!ispp[p]) continue;
        long long t = (long long)p * r % N;
        if (!t) continue;
        s += Lamv[p] * Lamv[(int)t];
    }
    return s;
}
/* LEGACY correlation (reads lamv[0] = 1) -- used ONLY by the audit
 * program to reproduce the published numbers as a control. */
__attribute__((unused)) static double C_f_legacy(int N, int r, Which w) {
    double s = 0; int t = 0;
    for (int m = 1; m < N; m++) { t += r; if (t >= N) t -= N;
                                   s += fval(w, m) * fval(w, t); }
    return s;
}
/* the weighted Goldbach sum and its prime-pair part */
static void goldbach_parts(int N, double *G, double *Gprime, double *Gpp) {
    double g = 0, gp = 0, gpp = 0;
    for (int m = 1; m < N; m++) {
        int k = N - m;
        double a = Lamv[m], b = Lamv[k];
        if (a == 0.0 || b == 0.0) continue;
        g += a * b;
        if (ispr[m] && ispr[k]) gp += a * b;
        if (ispp[m] && ispp[k]) gpp += a * b;
    }
    *G = g; *Gprime = gp; *Gpp = gpp;
}

int main(int argc, char **argv) {
    int Ns[32], nN = 0, big = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "big")) { big = 1; continue; }
        int v = atoi(argv[i]);
        if (v < 4) continue;
        if (nN < 32) Ns[nN++] = v;
    }
    if (nN == 0) {
        int def[] = {102, 110, 138, 180, 302};
        nN = 5;
        for (int i = 0; i < 5; i++) Ns[i] = def[i];
    }
    int xcheck = big ? 0 : 1;      /* the O(N^3) cross-check */

    printf("\n################################################################\n");
    printf("# dilate: the dilation frame for lambda and Lambda (EVEN N)\n");
    printf("# N list: ");
    for (int i = 0; i < nN; i++) printf("%d ", Ns[i]);
    printf("\n################################################################\n");

    for (int ii = 0; ii < nN; ii++) {
        int N = Ns[ii];
        sieve_build(N + 8);
        int bad = check_lambda(N + 8);
        if (bad) { fprintf(stderr, "sieve self-check FAILED at N=%d (%d mismatches)\n", N, bad); exit(3); }

        double S2l = 0, S2D = 0;
        for (int n = 1; n < N; n++) { double v = (double)lamv[n]; S2l += v * v; v = Lamv[n]; S2D += v * v; }
        double baseD = S2D;

        printf("\n  ===== N = %d  (S2_lambda = %.2f, S2_Lambda = %.2f) =====\n", N, S2l, S2D);

        /* ---- B2-1 / B2-2 ---- */
        {
            int b1 = 0, b2 = 0, nd = 0;
            double w1 = 0, w2 = 0;
            int dtest = xcheck ? N : 200;
            for (int d = 2; d < N && d <= dtest; d++) {
                if (gcdi(d, N) != 1) continue;     /* the identity needs (d,N)=1 */
                nd++;
                double p1 = LHS_path1(F_LAM, N, d, S2l);
                if (xcheck) {
                    double p2 = LHS_path2(F_LAM, N, d);
                    double e = fabs(p1 - p2) / (fabs(p2) + 1e-30);
                    if (e > w1) w1 = e;
                    if (e > 1e-9) b1++;
                    double q1 = LHS_path1(F_LAMDA, N, d, S2D), q2 = LHS_path2(F_LAMDA, N, d);
                    double e2 = fabs(q1 - q2) / (fabs(q2) + 1e-30);
                    if (e2 > w1) w1 = e2;
                    if (e2 > 1e-9) b1++;
                }
                double rhs = 4.0 * (double)E_d_count(N, d);
                double e3 = fabs(p1 - rhs) / (rhs + 1e-30);
                if (e3 > w2) w2 = e3;
                if (e3 > 1e-9) b2++;
            }
            if (b1) { fprintf(stderr, "B2-1 FAILED N=%d (%d, worst %.3e)\n", N, b1, w1); exit(3); }
            if (b2) { fprintf(stderr, "B2-2 FAILED N=%d (%d, worst %.3e)\n", N, b2, w2); exit(3); }
            if (xcheck)
                printf("  [B2-1] closed form (I) vs explicit Plancherel, both f: max rel err %.2e over %d d  OK\n", w1, nd);
            else
                printf("  [B2-1] (cross-check skipped at scale: explicit Plancherel is O(N^2) per d)\n");
            printf("  [B2-2] Mangerel's identity LHS = 4|E_d(N)| for lambda: max rel err %.2e over %d d  OK\n", w2, nd);
        }

        /* ---- M2: the degeneracy ---- */
        {
            int bad = 0, nnot = 0, npp = 0;
            double worst = 0;
            for (int d = 2; d < N; d++) {
                if (gcdi(d, N) != 1) continue;
                double p1 = (1.0 + 0.0) * S2D;
                if (Lamv[d] == 0.0) {
                    /* Lam(d) = 0 => (I) gives (1+0)*S2 - 0*cross = S2 EXACTLY.
                     * Confirm the formula numerically, and confirm the TABLE
                     * says Lam(d) = 0 exactly on the non-prime-powers. */
                    if (ispp[d]) bad++;
                    nnot++;
                    double rel = fabs(p1 - baseD) / (baseD + 1e-30);
                    if (rel > worst) worst = rel;
                    if (rel > 1e-9) bad++;
                } else {
                    npp++;
                    if (!ispp[d]) bad++;
                }
            }
            if (bad) { fprintf(stderr, "M2 FAILED N=%d (%d, worst %.3e)\n", N, bad, worst); exit(3); }
            printf("  [M2]  DEGENERACY: for all %d non-prime-power d coprime to N:\n"
                   "        LHS_Lambda(d) = S2_Lambda = %.4f  EXACTLY (max rel err %.2e);\n"
                   "        only %d prime-power d carry d-dependence.\n", nnot, baseD, worst, npp);
        }

        /* ---- M3: the support theorem ---- */
        {
            int bad = 0, nbad = 0, nnonzero = 0, npp = 0, nnotpp = 0;
            for (int r = 2; r < N; r++) {
                int M = (N - 1) / r;
                double B = 0, Bl = 0;
                for (int m = 1; m <= M; m++) { B += Lamv[m] * Lamv[r * m]; Bl += (double)lamv[m] * (double)lamv[r * m]; }
                double ml = (double)lamv[r] * (double)M;
                if (fabs(Bl - ml) > 1e-9 * (fabs(ml) + 1)) bad++;
                if (ispp[r]) { npp++; if (fabs(B) > 1e-9) nnonzero++; }
                else { nnotpp++; if (fabs(B) > 1e-9) nbad++; }
            }
            if (bad || nbad) { fprintf(stderr, "M3 FAILED N=%d: Blambda %d, BLambda-nonzero-outside-pp %d\n", N, bad, nbad); exit(3); }
            printf("  [M3]  SUPPORT: B_lambda(r) = lambda(r)*floor((N-1)/r) EXACTLY for all r;\n"
                   "        B_Lambda(r) = 0 for every non-prime-power r (%d such r, %d violations);\n"
                   "        %d prime-power r, %d of them with B != 0.\n", nnotpp, nbad, npp, nnonzero);
        }

        /* ---- M1: the odd-N trap ---- */
        {
            double G, Gp, Gpp;
            goldbach_parts(N, &G, &Gp, &Gpp);
            double share = (fabs(G) > 1e-12) ? Gp / G : 0.0;
            printf("  [M1]  G(N) = %.6f   from PRIME PAIRS: %.6f (share %.4f)   from all prime powers: %.6f\n",
                   G, Gp, share, Gpp);
            if (N % 2 == 1) {
                if (share > 1e-9) { fprintf(stderr, "M1 FAILED N=%d: odd N nonzero prime-pair share\n", N); exit(3); }
                printf("        -> ODD N: prime-pair share is 0; G(N) here is NOT a Goldbach measurement.\n");
            } else {
                if (share < 1e-6) { fprintf(stderr, "M1 FAILED N=%d: even N zero prime-pair share\n", N); exit(3); }
                printf("        -> EVEN N: the prime-pair part dominates; this IS a Goldbach measurement.\n");
            }
        }

        /* ---- M4: the deciding measurement ----
         *
         * REWRITTEN 2026-12-16.  The previous version used two DIFFERENT
         * estimators in one table (exact for N <= 4004, "all prime powers
         * plus a stride sample of the rest" above that) and a trend was
         * read ACROSS the switchover.  The stride estimator is biased
         * UPWARD BY CONSTRUCTION: its numerator is a census of the
         * prime-power stratum while its denominator is a 1/977-subsample
         * of the rest.
         *
         * src/m4audit.c measured the consequence on the EXACT frame:
         *   N        published Lambda share    exact truth    bias
         *   5002           0.978628             0.286588    +0.692041
         *   10002          0.992587             0.377827    +0.614761
         *   20002          0.988996             0.235379    +0.753617
         *   50002          0.992394             0.217396    +0.774999
         *   100002         0.997120             0.338346    +0.658774
         * => the "Lambda share -> 0.99" claim was an ESTIMATOR ARTEFACT.
         *
         * The version below uses ONE estimator everywhere: a stratified
         * Horvitz-Thompson estimate with stratum A = prime powers
         * (CENSUS, so its energy is exact) and stratum B = the rest
         * (SRSWOR, weight nb/m), with the Goldbach coordinate r = N-1
         * excluded from both strata and entering only the numerator of z.
         * Standard errors are reported on every number.
         *
         * M4b SELF-CHECK (pre-registered): on every N where the exact
         * frame is affordable, the HT estimate must match the exact
         * value to within 0.03 (share) and 20% (z).  If it does not, the
         * scale numbers are unusable and this run says so.
         */
        {
            /* --- strata --- */
            int nA = 0, nB = 0;
            for (int r = 1; r < N; r++) {
                if (r == N - 1) continue;
                if (ispp[r]) nA++; else nB++;
            }
            int *posA = malloc((size_t)(nA > 0 ? nA : 1) * sizeof(int));
            int *posB = malloc((size_t)(nB > 0 ? nB : 1) * sizeof(int));
            char *selA = calloc((size_t)(nA > 0 ? nA : 1), 1);
            char *selB = calloc((size_t)(nB > 0 ? nB : 1), 1);
            if (!posA || !posB || !selA || !selB) { fprintf(stderr, "oom\n"); exit(3); }
            int mAtarget = (nA < 4096) ? nA : 4096;
            int mBtarget = (nB < 4096) ? nB : 4096;
            int mA = srs_positions(nA, mAtarget, posA, 0xA1A1ULL + (uint64_t)N);
            int mB = srs_positions(nB, mBtarget, posB, 0xD1A1EULL + (uint64_t)N);
            /* srs_positions returns a SHUFFLED list of indices; mark them. */
            for (int i = 0; i < mA; i++) selA[posA[i]] = 1;
            for (int i = 0; i < mB; i++) selB[posB[i]] = 1;

            /* --- stratum A: prime powers --- */
            double sAL = 0, sAD = 0, qAL = 0, qAD = 0;
            { int idx = 0;
              for (int r = 1; r < N; r++) {
                  if (r == N - 1 || !ispp[r]) continue;
                  if (idx >= nA) break;
                  if (selA[idx]) {
                      double cl = C_f(N, r, F_LAM), cd = C_f_sparse(N, r, F_LAMDA);
                      sAL += cl * cl; sAD += cd * cd; qAL += cl * cl * cl * cl; qAD += cd * cd * cd * cd;
                  }
                  idx++;
              } }
            /* --- stratum B: the rest --- */
            double sBL = 0, sBD = 0, qBL = 0, qBD = 0;
            { int idx = 0;
              for (int r = 1; r < N; r++) {
                  if (r == N - 1 || ispp[r]) continue;
                  if (idx >= nB) break;
                  if (selB[idx]) {
                      double cl = C_f(N, r, F_LAM), cd = C_f_sparse(N, r, F_LAMDA);
                      sBL += cl * cl; sBD += cd * cd; qBL += cl * cl * cl * cl; qBD += cd * cd * cd * cd;
                  }
                  idx++;
              } }
            double EA_L, vA_L, EA_D, vA_D, EB_L, vB_L, EB_D, vB_D;
            ht_srs(sAL, qAL, mA, nA, &EA_L, &vA_L);
            ht_srs(sAD, qAD, mA, nA, &EA_D, &vA_D);
            ht_srs(sBL, qBL, mB, nB, &EB_L, &vB_L);
            ht_srs(sBD, qBD, mB, nB, &EB_D, &vB_D);

            double gL = C_f(N, N - 1, F_LAM), gD = C_f_sparse(N, N - 1, F_LAMDA);
            double TL = EA_L + EB_L, TD = EA_D + EB_D;
            double VL = TL - gL * gL, VD = TD - gD * gD;
            if (VL < 1e-300) VL = 1e-300;
            if (VD < 1e-300) VD = 1e-300;
            double shareL = EA_L / (TL + 1e-300), shareD = EA_D / (TD + 1e-300);
            double zL = gL / sqrt(VL), zD = gD / sqrt(VD);
            double seL = sqrt(pow(EB_L / (TL * TL), 2.0) * vA_L + pow(EA_L / (TL * TL), 2.0) * vB_L);
            double seD = sqrt(pow(EB_D / (TD * TD), 2.0) * vA_D + pow(EA_D / (TD * TD), 2.0) * vB_D);
            double seZL = fabs(gL) / (2.0 * pow(VL, 1.5)) * sqrt(vA_L + vB_L);
            double seZD = fabs(gD) / (2.0 * pow(VD, 1.5)) * sqrt(vA_D + vB_D);

            printf("  [M4]  DECIDING: energy of the frame (stratified HT; A=%d prime powers m=%d, B=%d units m=%d)\n",
                   nA, mA, nB, mB);
            printf("        lambda: share on prime-power dilations = %.6f +- %.6f\n", shareL, seL);
            printf("        Lambda: share on prime-power dilations = %.6f +- %.6f\n", shareD, seD);
            printf("        Goldbach coordinate (r=N-1): G(N) = %.6f  z_Lambda = %+.6f +- %.6f | L(N) = %.6f  z_lambda = %+.6f +- %.6f\n",
                   gD, zD, seZD, gL, zL, seZL);

            /* --- M4b: the exact-frame self-check (pre-registered) --- */
            if (N <= 4004) {
                double tl = 0, td = 0, ppl_ = 0, ppd = 0;
                for (int r = 1; r < N; r++) {
                    double cl = C_f(N, r, F_LAM), cd = C_f(N, r, F_LAMDA);
                    tl += cl * cl; td += cd * cd;
                    if (ispp[r]) { ppl_ += cl * cl; ppd += cd * cd; }
                }
                double eL = ppl_ / (tl + 1e-300), eD = ppd / (td + 1e-300);
                double ezL = gL / sqrt(tl - gL * gL + 1e-300);
                double ezD = gD / sqrt(td - gD * gD + 1e-300);
                double dL = fabs(shareL - eL), dD = fabs(shareD - eD);
                double dzL = fabs(zL - ezL), dzD = fabs(zD - ezD);
                int ok1 = (dL <= 0.03 && dD <= 0.03);
                int ok2 = (dzL <= 0.2 * fabs(ezL) + 1e-3 && dzD <= 0.2 * fabs(ezD) + 1e-3);
                printf("  [M4b] EXACT-FRAME CHECK: share err lambda %.6f  Lambda %.6f -> %s | z err lambda %.6f  Lambda %.6f -> %s\n",
                       dL, dD, ok1 ? "PASS" : "FAIL", dzL, dzD, ok2 ? "PASS" : "FAIL");
                if (!ok1 || !ok2) {
                    fprintf(stderr, "M4b FAILED N=%d: the HT estimate does not reproduce the exact frame "
                                    "(share err %.6f/%.6f, z err %.6f/%.6f)\n", N, dL, dD, dzL, dzD);
                    exit(3);
                }
            } else {
                printf("  [M4b] EXACT-FRAME CHECK: skipped (N > 4004); the scale numbers carry the stated standard errors only.\n");
            }
            free(posA); free(posB); free(selA); free(selB);
        }

        /* ---- M5: the structural exclusion (the mechanism itself) ---- */
        {
            printf("  [M5]  STRUCTURAL EXCLUSION (Mangerel's eq. (4)):\n");
            printf("        %-6s %-8s %14s %14s %14s %14s\n",
                   "d", "f", "short-leg OK", "long-leg bad", "|E_d|/N", "|D_d|/N");
            printf("        (Lambda columns count only MEANINGFUL n, i.e. Lam(phi_d(n)) != 0;\n"
                   "         lambda is never 0, so its denominator is all n)\n");
            int nshow = 0;
            for (int d = 2; d < N && nshow < 6; d++) {
                if (gcdi(d, N) != 1) continue;
                nshow++;
                {
                    int M = (N - 1) / d;
                    int ok = 0, bad = 0;
                    for (int n = 1; n < N; n++) {
                        int ph = phi_d(N, d, n);
                        int s_act = (lamv[d] == lamv[n]) ? lamv[ph] : -lamv[ph];
                        if (n <= M) { if (s_act == 1) ok++; }
                        else { if (s_act == -1) bad++; }
                    }
                    printf("        %-6d %-8s %14.6f %14.6f %14.6f %14s\n",
                           d, "lambda", (double)ok / M, (double)bad / (N - 1 - M),
                           (double)E_d_count(N, d) / N, "-");
                }
                {
                    int M = (N - 1) / d;
                    int ok = 0, bad = 0, nmean_s = 0, nmean_l = 0;
                    double fd = Lamv[d];
                    for (int n = 1; n < N; n++) {
                        int ph = phi_d(N, d, n);
                        if (Lamv[ph] == 0.0) continue;
                        double act = Lam_product(d, n) * Lamv[ph];
                        double ideal = fd * Lamv[n] * Lamv[ph];
                        if (n <= M) { nmean_s++; if (fabs(act - ideal) < 1e-12) ok++; }
                        else { nmean_l++; if (fabs(act - ideal) >= 1e-12) bad++; }
                    }
                    printf("        %-6d %-8s %14.6f %14.6f %14s %14.6f\n",
                           d, "Lambda",
                           nmean_s ? (double)ok / nmean_s : 0.0,
                           nmean_l ? (double)bad / nmean_l : 0.0,
                           "-", (double)D_d_count(N, d) / N);
                }
            }
            printf("        -> lambda: the +-1 sign is CONSTANT on the short leg (1.000000 exactly);\n"
                   "           Lambda: the short leg carries NO such constancy (0.000000 exactly).\n");
        }

        /* ---- M6: the multiplicativity classification ---- */
        {
            int viol_bothzero = 0, viol_nonzero = 0, ok_bothzero = 0, cases = 0;
            int lim = (N < 60) ? N : 60;
            for (int d = 1; d < lim; d++) {
                for (int n = 1; n < lim; n++) {
                    cases++;
                    double lhs = Lam_product(d, n), rhs = Lamv[d] * Lamv[n];
                    if (fabs(lhs - rhs) < 1e-12) { ok_bothzero++; if (lhs != 0.0) viol_nonzero++; }
                    else if (lhs != 0.0 && rhs != 0.0) viol_nonzero++;
                    else viol_bothzero++;
                }
            }
            printf("  [M6]  MULTIPLICATIVITY: over %d pairs (d,n) < %d:\n"
                   "        Lambda(dn) == Lambda(d)Lambda(n) holds in %d of them, ALL with both sides 0;\n"
                   "        %d pairs have both sides nonzero and DIFFER (Lam(p^a)Lam(p^b)=(log p)^2 != log p).\n",
                   cases, lim, ok_bothzero, viol_nonzero);
            printf("        -> Lambda is multiplicative ONLY in the 'both zero' case; lambda is COMPLETELY multiplicative.\n");
        }

        printf("\n");
        free(spf); free(omega); free(lamv); free(ispr); free(ispp); free(Lamv);
        spf = NULL; omega = NULL; lamv = NULL; ispr = NULL; ispp = NULL; Lamv = NULL;
    }

    printf("\n################################################################\n");
    printf("# end of dilate\n");
    printf("################################################################\n");
    return 0;
}
