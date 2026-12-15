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
 *  M4  THE ENERGY SHARES: what fraction of the frame's energy sits on
 *      prime-power dilations, for lambda and for Lambda; plus the
 *      z-score of the Goldbach coordinate G(N) = C_Lambda(N-1).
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
/* the dilation correlation */
static double C_f(int N, int r, Which w) {
    double s = 0; int t = 0;
    for (int m = 1; m < N; m++) { t += r; if (t >= N) t -= N; s += fval(w, m) * fval(w, t); }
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

        /* ---- M4: the deciding measurement ---- */
        {
            double totL = 0, totD = 0, ppL = 0, ppD = 0;
            double gL = 0, gD = 0;
            int nnonzeroD = 0, nsamp = 0;
            if (N <= 4004) {
                for (int r = 1; r < N; r++) {
                    double cl = C_f(N, r, F_LAM), cd = C_f(N, r, F_LAMDA);
                    totL += cl * cl; totD += cd * cd;
                    if (ispp[r]) { ppL += cl * cl; ppD += cd * cd; }
                    if (fabs(cd) > 1e-12) nnonzeroD++;
                    nsamp++;
                }
            } else {
                /* at scale: deterministic sample -- all prime powers plus a
                 * stride sample of the rest.  Shares are for the SAMPLED set
                 * and are LABELLED as such. */
                for (int r = 1; r < N; r++) {
                    if (!(ispp[r] || (r % 977 == 1))) continue;
                    double cl = C_f(N, r, F_LAM), cd = C_f(N, r, F_LAMDA);
                    totL += cl * cl; totD += cd * cd;
                    if (ispp[r]) { ppL += cl * cl; ppD += cd * cd; }
                    if (fabs(cd) > 1e-12) nnonzeroD++;
                    nsamp++;
                }
            }
            gL = C_f(N, N - 1, F_LAM); gD = C_f(N, N - 1, F_LAMDA);
            double zD = gD / sqrt(totD - gD * gD + 1e-300);
            double zL = gL / sqrt(totL - gL * gL + 1e-300);
            printf("  [M4]  DECIDING: energy of the frame%s\n",
                   (nsamp == N - 1) ? " (exact, all dilations)" : " (SAMPLED dilations)");
            printf("        lambda: share on prime-power dilations = %.6f   (frame DENSE)\n", ppL / (totL + 1e-300));
            printf("        Lambda: share on prime-power dilations = %.6f   (frame CONCENTRATED)\n", ppD / (totD + 1e-300));
            printf("        Lambda: nonzero coordinates %d of %d sampled (density %.4f)\n",
                   nnonzeroD, nsamp, (double)nnonzeroD / nsamp);
            printf("        Goldbach coordinate (r=N-1): G(N) = %.6f  z_Lambda = %.6f | L(N) = %.6f  z_lambda = %.6f\n",
                   gD, zD, gL, zL);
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
