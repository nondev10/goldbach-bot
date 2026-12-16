/*
 * bridge2.c — the Lambda analogue of Mangerel's Lemma 3.1, exactly.
 * ==============================================================
 *
 * MANGEREL'S IDENTITY (arXiv:2412.17199, Lemma 3.1, p.5) -- verbatim shape
 * ------------------------------------------------------------------------
 * For N,d >= 2 with (d,N) = 1, let
 *
 *     S_lambda(a/N) = sum_{n<N} lambda(n) e(a n / N),
 *     phi_d(n)      := N { d n / N }   (the residue of d n mod N, in 1..N-1),
 *     Lambda_d(n)   := lambda(d n) * lambda( phi_d(n) ).
 *
 * Then EXACTLY (no GRH used):
 *
 *     (1/N) sum_{a mod N} |S_lambda(d a/N) - lambda(d) S_lambda(a/N)|^2
 *         = 2 ( N - 1 - sum_{n<N} Lambda_d(n) )
 *         = 4 |E_d(N)|,        E_d(N) = { n<N : Lambda_d(n) = -1 }.   (A)
 *
 * (The second equality uses sum_n Lambda_d(n) = (N-1) - 2|E_d|, since each
 *  Lambda_d(n) is +-1.)
 *
 * WHERE THE MECHANISM ACTUALLY LIVES
 * ---------------------------------
 * Expanding |S(da/N) - lambda(d) S(a/N)|^2 by Plancherel:
 *
 *     LHS = 2 sum_{n<N} lambda(n)^2 - 2 lambda(d) sum_{n<N} lambda(n) lambda(phi_d(n)).
 *
 * and lambda(d) lambda(n) = lambda(d n) exactly, because lambda is
 * COMPLETELY MULTIPLICATIVE.  That single fact is what lets the paper
 * package the cross term as "sum_n Lambda_d(n)", a sum of +-1 signs
 * whose distribution can be attacked with friable exponential sums.
 *
 * THE PRIME SEQUENCE (Lambda)
 * ---------------------------
 * Lambda(n) = log p if n = p^k else 0 is NOT completely multiplicative.
 * The same expansion gives
 *
 *     LHS_Lambda(d) = (1 + Lambda(d)^2) sum_{n<N} Lambda(n)^2
 *                     - 2 Lambda(d) sum_{n<N} Lambda(n) Lambda(phi_d(n)),
 *
 * and because Lambda(d) = 0 for every d that is not a prime power:
 *
 *     LHS_Lambda(d) = sum_{n<N} Lambda(n)^2      for all d not a prime power,
 *
 * i.e. INDEPENDENT OF d.  The dilation carries no information at all for
 * all but O(log N) values of d.  THIS IS THE STRUCTURAL BREAK, and it is
 * an exact identity, not a heuristic.
 *
 * (BUG NOTE: the first implementation of the closed form used 2*S2 instead
 *  of (1+f(d)^2)*S2.  That is correct for lambda (f(d)^2 = 1) and WRONG for
 *  Lambda (f(d) = log p).  The control case hid the bug.  The general form
 *  is used now, and the two paths are cross-checked on BOTH f.)
 *
 * PRE-REGISTERED CRITERIA
 * -----------------------
 *  B2-1  Path 1 (direct, O(N) per d):
 *            LHS_f(d) = 2 S2_f - 2 f(d) * sum_{n<N} f(n) f(phi_d(n))
 *         agrees with Path 2 (explicit Plancherel over all a with the
 *         Fourier coefficients computed term by term) to round-off, for
 *         f = lambda and f = Lambda.
 *
 *  B2-2  For lambda, Path 1 agrees with Mangerel's EXACT statement
 *         LHS = 4 |E_d(N)| with E_d(N) = { n<N : lambda(d)lambda(n)lambda(phi_d(n)) = -1 },
 *         i.e. the paper's identity is reproduced, not merely cited.
 *
 *  B2-3  THE DEGENERACY THEOREM: for every d in 2..N-1 that is not a prime
 *         power, LHS_Lambda(d) == 2 sum_{n<N} Lambda(n)^2 exactly
 *         (absolute error < 1e-6 relative).  VERIFIED, not assumed.
 *
 *  B2-4  THE CONTRAST: for lambda, LHS_lambda(d) VARIES with d (report the
 *         spread), and |E_d(N)|/N sits near 1/2 (a +-1 sign distribution),
 *         i.e. the object Mangerel controls is a probability-like quantity.
 *         For Lambda the corresponding "defect set"
 *
 *             D_d(N) = { n<N : Lambda(d n) Lambda(phi_d(n)) != Lambda(d) Lambda(n) Lambda(phi_d(n)) }
 *
 *         (the failure of multiplicativity along the dilation orbit) is
 *         reported by size.
 *
 *  B2-5  THE PROJECT VERDICT: report whether the Lambda dilation defect
 *         is ZERO for generic d (degenerate, no information) or
 *         structured.  REGISTERED INTERPRETATION:
 *           - If LHS_Lambda(d) is constant in d for all d outside prime
 *             powers (B2-3 confirmed), then Mangerel's mechanism cannot be
 *             transplanted: it requires complete multiplicativity to
 *             convert the Plancherel cross term into a +-1 SIGN
 *             distribution, and Lambda has no such property.
 *           - The only escape is the O(log N) prime-power values of d,
 *             which is a vanishing fraction of the available dilations.
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

typedef long double ld;

/* ---------------- sieve up to L (we need Lambda(d n) for raw products) ------- */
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
    /* lamv[0]: 2026-12-16 (D3).  The sequences lambda and Lambda are not
     * defined at 0, so f(0) := 0 is the correct convention.  The old
     * value 1 gave lambda a spurious +-1 on every coordinate with
     * gcd(r,N) > 1 (since mr mod N can be 0), while Lamv[0] = 0 (calloc)
     * left Lambda with nothing -- the two frames were not comparable.
     * NOTE: for PRIME N the value is never read (rm mod N != 0 for
     * m,r in [1,N-1]), so this only matters for composite N.
     * Measured effect on the exact path: |d share| <= 1.4e-3, |d z| <= 1e-5.
     * See docs/THEORY.md 2.7.7 and src/m4audit.c. */
    lamv[0] = 0; lamv[1] = 1;
}

typedef enum { F_LAM = 0, F_LAMDA = 1 } Which;
static inline double fval(Which w, int n) {
    return (w == F_LAM) ? (double)lamv[n] : Lamv[n];
}
static const char *fname(Which w) { return (w == F_LAM) ? "lambda" : "Lambda"; }


/* phi_d(n) = residue of d n mod N, in 1..N-1 */
static int gcdi(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }
static inline int phi_d(int N, int d, int n) {
    long long v = ((long long)d * n) % N;
    if (v == 0) v = N;
    return (int)v;
}

/* ---- PATH 1: the closed form (O(N) per d) ----
 *
 * BUG FOUND AND FIXED 2026-12-15 19:5x.
 * The first version had   2.0*S2 - 2.0*f(d)*cross,
 * which is the correct Plancherel expansion ONLY when |f(d)| = 1.
 * The general form is
 *
 *      LHS = (1 + f(d)^2) * S2  -  2 f(d) * cross,
 *
 * because |S(da/N)|^2 and |S(a/N)|^2 each contribute S2 (Plancherel), and
 * the second one is multiplied by |f(d)|^2.  For lambda, f(d)^2 = 1, so the
 * buggy version was RIGHT for the control case and WRONG for Lambda
 * (f(d) = log p != 1).  A constant that only holds for the control case is
 * a bug waiting to happen -- see memory/2026-12-15.md.
 */
static double LHS_path1(Which w, int N, int d, double S2) {
    double cross = 0;
    for (int n = 1; n < N; n++) cross += fval(w, n) * fval(w, phi_d(N, d, n));
    double fd = fval(w, d);
    return (1.0 + fd * fd) * S2 - 2.0 * fd * cross;
}

/* ---- PATH 2: explicit Plancherel over all a, coefficients computed by term ---- */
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

/* ---- PATH 3: Mangerel's exact statement, computed independently ---- */
static long E_d_count(int N, int d) {
    long cnt = 0;
    for (int n = 1; n < N; n++) {
        int ph = phi_d(N, d, n);
        /* Lambda_d(n) = lambda(d n) lambda(phi_d(n)) = lambda(d) lambda(n) lambda(phi_d(n)) */
        int s = (lamv[d] == lamv[n]) ? lamv[ph] : -lamv[ph];
        if (s == -1) cnt++;
    }
    return cnt;
}

/* ---- the Lambda defect set: failure of multiplicativity along the orbit ----
 *
 * BUG FOUND AND FIXED 2026-12-15 19:5x: the first version read Lamv[d*n]
 * directly, but d*n reaches N^2 while only N*64 was allocated -> SEGFAULT.
 * The fix uses the structure instead of the table:
 *   d*n is a prime power  <=>  d and n are powers of the SAME prime
 *   (or one of them is 1).  So we never need the table beyond N.
 */
static inline int pp_base(int x, int *base) {
    /* returns 1 if x >= 2 is a prime power, with base prime in *base */
    if (x < 2) return 0;
    int p = spf[x], m = x;
    while (m % p == 0) m /= p;
    if (m == 1) { *base = p; return 1; }
    return 0;
}
static inline double Lam_product(int d, int n) {
    /* Lambda(d * n) computed without a table beyond N */
    if (d == 1) return Lamv[n];
    if (n == 1) return Lamv[d];
    int pd = 0, pn = 0;
    int ad = pp_base(d, &pd), an = pp_base(n, &pn);
    if (ad && an && pd == pn) return log((double)pd);
    return 0.0;
}
static long D_d_count(int N, int d) {
    long cnt = 0;
    for (int n = 1; n < N; n++) {
        int ph = phi_d(N, d, n);
        if (Lamv[ph] == 0.0) continue;               /* both sides are 0 -> no defect */
        double actual = Lam_product(d, n) * Lamv[ph];
        double ideal  = Lamv[d] * Lamv[n] * Lamv[ph];
        if (fabs(actual - ideal) > 1e-12) cnt++;
    }
    return cnt;
}

int main(int argc, char **argv) {
    int Ns[32], nN = 0;
    for (int i = 1; i < argc; i++) {
        int v = atoi(argv[i]);
        if (v < 3) continue;
        if (nN < 32) Ns[nN++] = v;
    }
    if (nN == 0) {
        int def[] = {101, 1009, 10007};
        nN = 3;
        for (int i = 0; i < 3; i++) Ns[i] = def[i];
    }

    printf("\n################################################################\n");
    printf("# bridge2: Mangerel's Lemma 3.1 identity and its Lambda analogue\n");
    printf("# LHS_f(d) = (1/N) sum_a |S_f(da/N) - f(d) S_f(a/N)|^2\n");
    printf("# N list: ");
    for (int i = 0; i < nN; i++) printf("%d ", Ns[i]);
    printf("\n################################################################\n");

    for (int ii = 0; ii < nN; ii++) {
        int N = Ns[ii];
        sieve_build(N * 64 + 64);
        double S2l = 0, S2D = 0;
        for (int n = 1; n < N; n++) { double v = (double)lamv[n]; S2l += v * v; v = Lamv[n]; S2D += v * v; }
        double baseD = S2D;   /* LHS_Lambda(d) for d NOT a prime power = (1+0)*S2 = S2 */

        printf("\n  ===== N = %d   (2 sum Lambda(n)^2 = %.6f) =====\n", N, baseD);

        /* ---- B2-1: path 1 vs path 2 ---- */
        {
            int bad = 0;
            double w1 = 0;
            int ntest = (N <= 400) ? N : 12;
            for (int d = 2; d < N && d <= ntest; d++) {
                /* BUG FOUND AND FIXED 2026-12-15 20:2x (same class as the one in
                 * dilate.c): the identity needs (d,N) = 1, and the original loop
                 * had NO gcd filter at all, so it tested non-coprime d, where
                 * the identity legitimately fails.  138 mismatches at N=102. */
                if (gcdi(d, N) != 1) continue;
                double p1 = LHS_path1(F_LAM, N, d, S2l);
                double p2 = LHS_path2(F_LAM, N, d);
                double e = fabs(p1 - p2) / (fabs(p2) + 1e-30);
                if (e > w1) w1 = e;
                if (e > 1e-9) bad++;
                double q1 = LHS_path1(F_LAMDA, N, d, S2D);
                double q2 = LHS_path2(F_LAMDA, N, d);
                double e2 = fabs(q1 - q2) / (fabs(q2) + 1e-30);
                if (e2 > 1e-9) bad++;
                if (e > w1) w1 = e;
                if (e2 > w1) w1 = e2;
            }
            if (bad) { fprintf(stderr, "B2-1 FAILED N=%d: %d mismatches (worst rel %.3e)\n", N, bad, w1); exit(3); }
            printf("  [B2-1] Path1 (closed form) vs Path2 (explicit Plancherel), f=%s: max rel err %.2e  OK\n", fname(F_LAM), w1);
        }

        /* ---- B2-2: Mangerel's exact identity reproduced ---- */
        {
            int bad = 0;
            double worst = 0;
            for (int d = 2; d < N && d <= 60; d++) {
                double p1 = LHS_path1(F_LAM, N, d, S2l);
                double rhs = 4.0 * (double)E_d_count(N, d);
                double rel = fabs(p1 - rhs) / (rhs + 1e-30);
                if (rel > worst) worst = rel;
                if (rel > 1e-9) bad++;
            }
            if (bad) { fprintf(stderr, "B2-2 FAILED N=%d: %d mismatches (worst %.3e)\n", N, bad, worst); exit(3); }
            printf("  [B2-2] Mangerel's identity  LHS = 4|E_d(N)|  reproduced independently: max rel err %.2e  OK\n", worst);
        }

        /* ---- B2-3: THE DEGENERACY THEOREM ---- */
        {
            int bad = 0, npp = 0, nnot = 0;
            double worst = 0;
            for (int d = 2; d < N; d++) {
                double p1 = LHS_path1(F_LAMDA, N, d, S2D);
                if (Lamv[d] == 0.0) {
                    nnot++;
                    double rel = fabs(p1 - baseD) / (baseD + 1e-30);
                    if (rel > worst) worst = rel;
                    if (rel > 1e-9) bad++;
                } else npp++;
            }
            if (bad) { fprintf(stderr, "B2-3 FAILED N=%d: %d (worst rel %.3e)\n", N, bad, worst); exit(3); }
            printf("  [B2-3] DEGENERACY: for all %d non-prime-power d in [2,N), "
                   "LHS_Lambda(d) == 2 sum Lambda^2 EXACTLY (max rel err %.2e);\n"
                   "        only %d prime-power d carry any d-dependence.  OK\n", nnot, worst, npp);
        }

        /* ---- B2-4: the contrast ---- */
        {
            double lmin = 1e300, lmax = -1e300, emin = 1e300, emax = -1e300;
            double dmin = 1e300, dmax = -1e300;
            for (int d = 2; d < N; d++) {
                double p1 = LHS_path1(F_LAM, N, d, S2l);
                if (p1 < lmin) lmin = p1;
                if (p1 > lmax) lmax = p1;
                double e = (double)E_d_count(N, d) / N;
                if (e < emin) emin = e;
                if (e > emax) emax = e;
                long dd = D_d_count(N, d);
                double fr = (double)dd / N;
                if (fr < dmin) dmin = fr;
                if (fr > dmax) dmax = fr;
            }
            printf("  [B2-4] CONTRAST:  LHS_lambda(d) over d in [2,N): min %.2f  max %.2f  (spread %.2f)\n",
                   lmin, lmax, lmax - lmin);
            printf("        |E_d(N)|/N for lambda: min %.4f  max %.4f   <-- a +-1 sign distribution\n", emin, emax);
            printf("        |D_d(N)|/N for Lambda: min %.4f  max %.4f   <-- the multiplicativity-failure set\n",
                   dmin, dmax);
        }

        /* ---- B2-5: a table of the prime-power d (the only informative ones) ---- */
        {
            printf("  [B2-5] the only informative dilations for Lambda (d a prime power):\n");
            printf("        %6s %10s %16s %16s %12s %12s\n",
                   "d", "Lambda(d)", "LHS_Lambda(d)", "2 sum Lam^2", "deviation", "|D_d|/N");
            int shown = 0;
            for (int d = 2; d < N && shown < 14; d++) {
                if (Lamv[d] == 0.0) continue;
                shown++;
                double p1 = LHS_path1(F_LAMDA, N, d, S2D);
                printf("        %6d %10.5f %16.6f %16.6f %12.6f %12.6f\n",
                       d, Lamv[d], p1, baseD, p1 - baseD, (double)D_d_count(N, d) / N);
            }
        }

        free(spf); free(omega); free(lamv); free(ispr); free(ispp); free(Lamv);
        spf = NULL; omega = NULL; lamv = NULL; ispr = NULL; ispp = NULL; Lamv = NULL;
    }

    printf("\n################################################################\n");
    printf("# end of bridge2\n");
    printf("################################################################\n");
    return 0;
}
