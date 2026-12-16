/*
 * bridge.c — the dilation bridge: lambda vs Lambda
 * ==================================================
 *
 * THE BRIDGE
 * ----------
 * Mangerel (arXiv:2412.17199) proves under GRH that every sufficiently
 * large even N has a+b=N with lambda(a)=lambda(b)=-1.  The whole proof
 * rests on the DILATION CORRELATION
 *
 *     C_f(r) := sum_{m=1}^{N-1} f(m) * f(r m mod N).                (1)
 *
 * (read off the paper, p.7 Lemma 3.3: |E_p(N)| = 1/2 (N - 1 - sum ...)).
 *
 * The crucial observation, which is the content of this program:
 *
 *     r = N-1  =>  r m mod N = N - m  =>  C_f(N-1) = sum_m f(m) f(N-m).
 *
 * For f = Lambda this is EXACTLY THE WEIGHTED GOLDBACH SUM
 *
 *     G(N) = sum_{m<N} Lambda(m) Lambda(N-m),                         (2)
 *
 * the quantity whose positivity is the binary Goldbach conjecture.
 * For f = lambda it is Mangerel's L(N).
 *
 * So the dilation correlations form a FRAME in which the Goldbach sum is
 * one coordinate.  Mangerel's method controls C_lambda(r) for ALL r and
 * reads off L(N) = C_lambda(N-1).  The project question is whether the
 * SAME frame does anything for Lambda.
 *
 * The exact algebraic difference (this is the mechanism, not a heuristic):
 *   lambda is COMPLETELY MULTIPLICATIVE, hence
 *       C_lambda(r) = lambda(r) * C_lambda(1)  up to the mod-N wrap;
 *   Lambda is multiplicative ONLY on prime powers, so
 *       C_Lambda(r) = 0 for most r, and all the action is on r = p^a.
 *
 * PRE-REGISTERED CRITERIA (registered before the run; VOID if any fails)
 * ---------------------------------------------------------------------
 *  CR-1  Parseval: sum_{a=0}^{N-1} |S_f(a/N)|^2 = N * sum_{n<N} |f(n)|^2,
 *        for f = lambda, Lambda.  Exact, full sum at small N.
 *
 *  CR-2  The multiplicative-FFT path for C_f(r) agrees with the direct
 *        O(N^2) summation.  Two independent code paths, full range of r.
 *        AMENDED 2026-12-15 19:2x (bug in the CRITERION, not the code).
 *        The first run failed at N=1e6 with "LamS rel err 2.2e7".  Diagnosis:
 *        the criterion was a RELATIVE error, but for Lambda and Lambda* the
 *        coordinates C_f(r) are EXACTLY ZERO for many r (Lambda is supported
 *        on prime powers only), so a relative error against a zero is
 *        meaningless.  The formula was verified correct independently in
 *        Python (cyclic correlation R[j] = sum_k F[k]F[(k-j) mod M]).
 *        FIX: the criterion is now an ABSOLUTE error bounded by the
 *        FFT round-off scale eps * sum_n f(n)^2 * log2(nfft), plus, for
 *        f = lambda, the integer-exactness check |a-b| < 1/2 (C_lambda
 *        is an integer).  The measured errors are printed so they can be
 *        judged, not just asserted.
 *        NOTE: the "worst error" bookkeeping in the first version was
 *        itself broken (it compared against worst*|a| instead of a
 *        fixed absolute tolerance) -> also fixed.
 *
 *  CR-3  C_lambda(N-1) equals Mangerel's L(N) computed by a third path,
 *        and |L(N)| < N-1 on every N tested (Mangerel arXiv:2404.12117
 *        Thm 1.2, unconditional, N_0 ineffective).
 *
 *  CR-4  EXACT closed forms for the non-modular dilated sums
 *           B_f(r) = sum_{m <= (N-1)/r} f(m) f(rm):
 *           B_lambda(r) = lambda(r) * floor((N-1)/r)          [exact]
 *           B_Lambda(r) = 0 unless r is a prime power; if r = p^a,
 *                         B_Lambda(r) = (log p)^2 * #{b>=1 : p^b <= (N-1)/r}
 *        Both verified against brute force.
 *
 *  CR-5  ORTHOGONALITY IDENTITY (exact):
 *           sum_{r=1}^{N-1} C_f(r) = (sum_{u=1}^{N-1} f(u))^2.
 *        Checked for every f at every N.
 *
 *  CR-6  THE DECIDING MEASUREMENT.  Define the STANDOUT of the Goldbach
 *        coordinate among all dilation coordinates:
 *
 *           z(N) := C_Lambda(N-1) / sqrt( sum_{r != N-1} C_Lambda(r)^2 )
 *                 = G(N) / sqrt( sum_{r != N-1} C_Lambda(r)^2 ).      (3)
 *
 *        (the denominator is over N-2 coordinates, so it is an RMS times
 *        sqrt(N-2); z is the z-score of the Goldbach term.)
 *        Same for lambda, as the control.
 *
 *        REGISTERED INTERPRETATION:
 *          - If z_Lambda(N) grows like sqrt(N)/log N (or faster), the
 *            Goldbach term STANDS OUT among the dilation correlations:
 *            the frame isolates it, and a Goldbach proof via this route
 *            is arithmetically conceivable.  POSITIVE result.
 *          - If z_Lambda(N) stays O(1) (like z_lambda), the Goldbach
 *            term does NOT stand out: the frame gives nothing extra.
 *            NEGATIVE result.
 *        Either way the measured law is reported as measured.
 *
 *  CR-7  THE ENERGY SHARE (added 2026-12-15 19:3x, before the final run):
 *        share_f(N) = C_f(N-1)^2 / sum_{r=1}^{N-1} C_f(r)^2,
 *        the fraction of the total dilation energy carried by the single
 *        Goldbach coordinate.  Under a random-phase model each of the N-1
 *        coordinates carries ~1/(N-1) of the energy, so share ~ 1/N.
 *        Registered reading: share >> 1/N means the frame ISOLATES the
 *        Goldbach term (positive); share ~ 1/N means the Goldbach term is
 *        a typical coordinate (negative).  share ~ 1 would mean the
 *        Goldbach term dominates outright (and the frame would be
 *        useless, since it would say nothing about Goldbach specifically).
 *
 * MODES
 * -----
 *   mode 1  the measurement (CR-1..CR-6) over a list of prime N.
 *   mode 2  the non-modular exact closed forms (CR-4) at large N.
 *
 * Usage:  bridge [mode] [N ...]
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

typedef long double ld;

/* ---------------- complex (double precision, like the rest of the project) */
typedef struct { double re, im; } cd;
static inline cd cmul(cd a, cd b) {
    cd r; r.re = a.re * b.re - a.im * b.im; r.im = a.re * b.im + a.im * b.re; return r;
}
static inline cd cadd(cd a, cd b) { cd r; r.re = a.re + b.re; r.im = a.im + b.im; return r; }
static inline void fft(cd *a, int n, int invert) {
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { cd t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * M_PI / len * (invert ? 1.0 : -1.0);
        cd wlen = { cos(ang), sin(ang) };
        for (int i = 0; i < n; i += len) {
            cd w = { 1.0, 0.0 };
            for (int j = 0; j < len / 2; j++) {
                cd u = a[i + j];
                cd v = cmul(a[i + j + len / 2], w);
                a[i + j] = cadd(u, v);
                a[i + j + len / 2] = (cd){ u.re - v.re, u.im - v.im };
                w = cmul(w, wlen);
            }
        }
    }
    if (invert) for (int i = 0; i < n; i++) { a[i].re /= n; a[i].im /= n; }
}

/* ---------------- sieve ---------------- */
static int      NMAX;
static int     *spf;
static int     *omega;
static int8_t  *lamv;
static uint8_t *ispr;
static uint8_t *ispp;
static double  *Lamv;
static double  *LamS;

static void sieve_build(int N) {
    NMAX = N;
    spf   = calloc((size_t)N + 2, sizeof(int));
    omega = calloc((size_t)N + 2, sizeof(int));
    lamv  = calloc((size_t)N + 2, 1);
    ispr  = calloc((size_t)N + 2, 1);
    ispp  = calloc((size_t)N + 2, 1);
    Lamv  = calloc((size_t)N + 2, sizeof(double));
    LamS  = calloc((size_t)N + 2, sizeof(double));
    if (!spf || !omega || !lamv || !ispr || !ispp || !Lamv || !LamS) {
        fprintf(stderr, "oom\n"); exit(1);
    }
    for (int i = 2; i <= N; i++) {
        if (!spf[i]) {
            spf[i] = i;
            if ((long long)i * i <= N)
                for (long long j = (long long)i * i; j <= N; j += i)
                    if (!spf[(size_t)j]) spf[(size_t)j] = i;
        }
    }
    for (int i = 2; i <= N; i++) {
        if (spf[i] == i) { ispr[i] = 1; omega[i] = 1; lamv[i] = -1; }
        else {
            int p = spf[i], t = i, e = 0;
            while (t % p == 0) { t /= p; e++; }
            omega[i] = omega[t] + e;
            lamv[i] = (omega[i] % 2 == 0) ? 1 : -1;
        }
        { int p = spf[i], m = i; while (m % p == 0) m /= p;
          if (m == 1) { ispp[i] = 1; Lamv[i] = log((double)p); } }
        if (ispr[i]) LamS[i] = log((double)i);
    }
    /* lamv[0]: 2026-12-16 (D3).  f(0) := 0 is the correct convention (the
     * sequences are not defined at 0).  For PRIME N -- the only N this
     * program accepts -- the value is never read, because rm mod N != 0
     * for all m,r in [1,N-1].  So this change is a no-op here; it is
     * recorded so that all four programs in this project agree on the
     * convention.  See docs/THEORY.md 2.7.7. */
    lamv[0] = 0; lamv[1] = 1;
}

typedef enum { F_LAM = 0, F_LAMDA = 1, F_LAMSTAR = 2 } Which;
static inline double fval(Which w, int n) {
    switch (w) {
        case F_LAM:   return (double)lamv[n];
        case F_LAMDA: return Lamv[n];
        default:      return LamS[n];
    }
}
static const char *fname(Which w) {
    switch (w) {
        case F_LAM:   return "lambda";
        case F_LAMDA: return "Lambda";
        default:      return "Lambda*";
    }
}

/* ---------------- direct O(N^2) dilation correlation ---------------- */
static double C_direct(Which w, int N, int r) {
    double s = 0; int t = 0;
    for (int m = 1; m < N; m++) { t += r; if (t >= N) t -= N; s += fval(w, m) * fval(w, t); }
    return s;
}

/* Mangerel's L(N), third code path */
static double L_primer(Which w, int N) {
    double s = 0;
    for (int m = 1; m < N; m++) s += fval(w, m) * fval(w, N - m);
    return s;
}

/* The NON-WRAPPING part of the dilation sum:
 *   B_f(r) = sum_{m=1}^{floor((N-1)/r)} f(m) f(r m)
 * (here r*m <= N-1, so r*m mod N = r*m and nothing wraps).
 * The WRAPPING part is W_f(r) = C_f(r) - B_f(r).
 *
 * This decomposition is what separates lambda from Lambda:
 *   lambda is completely multiplicative  => B_lambda(r) = lambda(r)*floor((N-1)/r)
 *     EXACTLY (a large, deterministic, order-N term);
 *   Lambda is multiplicative only on prime powers => B_Lambda(r) = 0 unless
 *     r = p^a, and then B_Lambda(r) = (log p)^2 * #{b>=1 : p^b <= (N-1)/r}
 *     (a tiny, O(log^2 N) term).
 * So for Lambda the ENTIRE dilation correlation is wrap-around, whereas
 * for lambda it is dominated by the non-wrapping part for small r.
 */

/* ---------------- multiplicative structure (N prime) ---------------- */
static long long modpow(long long a, long long e, long long p) {
    long long r = 1; a %= p;
    while (e > 0) { if (e & 1) r = r * a % p; a = a * a % p; e >>= 1; }
    return r;
}
static int is_prime_ll(long long n) {
    if (n < 2) return 0;
    for (long long d = 2; d * d <= n; d += (d == 2 ? 1 : 2)) if (n % d == 0) return 0;
    return 1;
}
static int n_fft_size(int N) {
    int M = N - 1, n = 1; while (n < 2 * M) n <<= 1; return n;
}
static int primitive_root(long long p) {
    /* factor p-1 */
    long long fac[64]; int nf = 0;
    long long m = p - 1;
    for (long long d = 2; d * d <= m; d += (d == 2 ? 1 : 2))
        if (m % d == 0) { fac[nf++] = d; while (m % d == 0) m /= d; }
    if (m > 1) fac[nf++] = m;
    for (long long g = 2; g < p; g++) {
        int ok = 1;
        for (int i = 0; i < nf && ok; i++)
            if (modpow(g, (p - 1) / fac[i], p) == 1) ok = 0;
        if (ok) return (int)g;
    }
    return -1;
}

/* All C_f(r) for r = 1..N-1, via the cyclic group Z/(N-1)Z.
 *
 * For N prime, the multiplicative group is cyclic: fix a generator g and
 * write u = g^k, r = g^j.  Then
 *      C_f(r) = sum_{u != 0} f(u) f(r^{-1} u)
 *             = sum_k F[k] F[(k - j) mod (N-1)],   F[k] = f(g^k).
 * which is a CYCLIC CORRELATION of F with itself -> one FFT.
 *
 * This is exactly the "orthogonality over the multiplicative group" that
 * Mangerel's proof uses (character orthogonality mod N).
 */
static double *C_all_fft(Which w, int N, int g, const int *dlog) {
    int M = N - 1;
    double *F = calloc((size_t)M, sizeof(double));
    long long u = 1;
    for (int k = 0; k < M; k++) { F[k] = fval(w, (int)u); u = u * g % N; }
    int n = 1; while (n < 2 * M) n <<= 1;
    cd *A = calloc((size_t)n, sizeof(cd));
    for (int k = 0; k < M; k++) { A[k].re = F[k]; A[k].im = 0; }
    fft(A, n, 0);
    for (int i = 0; i < n; i++) {
        double re = A[i].re, im = A[i].im;
        A[i].re = re * re + im * im;
        A[i].im = 0;
    }
    fft(A, n, 1);
    /* R[d] = sum_k G[k] G[k-d]   (linear, zero-padded) */
    double *R = calloc((size_t)n, sizeof(double));
    for (int i = 0; i < n; i++) R[i] = A[i].re;
    /* cyclic correlation of length M:
     *   Cyc[j] = sum_k F[k] F[(k-j) mod M] = R[j] + R[M-j]  (j>=1), R[0] for j=0 */
    double *Cyc = calloc((size_t)M, sizeof(double));
    for (int j = 0; j < M; j++) {
        Cyc[j] = (j == 0) ? R[0] : (R[j] + R[M - j]);
    }
    double *C = calloc((size_t)N, sizeof(double));
    long long v = 1;
    for (int j = 0; j < M; j++) { C[(int)v] = Cyc[j]; v = v * g % N; }
    free(A); free(R); free(Cyc); free(F);
    (void)dlog;
    return C;
}

/* ------------------------------------------------------------------ */
int main(int argc, char **argv) {
    int mode = 1;
    int Ns[32], nN = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "m1")) { mode = 1; continue; }
        if (!strcmp(argv[i], "m2")) { mode = 2; continue; }
        int v = atoi(argv[i]);
        if (v < 3) continue;
        if (nN < 32) Ns[nN++] = v;
    }
    if (nN == 0) {
        int def[] = {101, 1009, 10007, 100003};
        nN = 4;
        for (int i = 0; i < 4; i++) Ns[i] = def[i];
    }

    printf("\n################################################################\n");
    printf("# bridge: dilation correlations, lambda vs Lambda\n");
    printf("# the Goldbach sum G(N) is the coordinate r = N-1\n");
    printf("# N list: ");
    for (int i = 0; i < nN; i++) printf("%d ", Ns[i]);
    printf("\n################################################################\n");

    for (int ii = 0; ii < nN; ii++) {
        int N = Ns[ii];
        if (!is_prime_ll(N)) { fprintf(stderr, "N=%d is not prime; need prime N\n", N); return 2; }
        sieve_build(N);
        int g = primitive_root(N);
        if (g < 0) { fprintf(stderr, "no primitive root for N=%d\n", N); return 2; }

        /* ---------- CR-1: Parseval (exact, full) ---------- */
        for (Which w = F_LAM; w <= F_LAMSTAR; w++) {
            double sumf2 = 0;
            for (int n = 1; n < N; n++) { double v = fval(w, n); sumf2 += v * v; }
            double lhs = 0;
            int na = (N <= 20000) ? N : 64;
            for (int a = 0; a < na; a++) {
                double th = 2.0 * M_PI * a / N, cr = cos(th), ci = sin(th);
                double xr = 1.0, xi = 0.0, ar = 0.0, ai = 0.0;
                for (int n = 1; n < N; n++) {
                    double nr = xr * cr - xi * ci, ni = xr * ci + xi * cr;
                    xr = nr; xi = ni;
                    double v = fval(w, n);
                    ar += v * xr; ai += v * xi;
                }
                lhs += ar * ar + ai * ai;
            }
            double rhs = N * sumf2 * ((N <= 20000) ? 1.0 : (double)na / N);
            double rel = fabs(lhs - rhs) / (rhs + 1e-30);
            if (N <= 20000 && !(rel < 1e-8)) {
                fprintf(stderr, "CR-1 FAILED N=%d f=%s rel=%.3e\n", N, fname(w), rel); exit(3);
            }
            printf("  [CR-1] N=%-8d f=%-9s sum f^2 = %.6e   Parseval rel = %.2e  %s\n",
                   N, fname(w), sumf2, rel, (N <= 20000) ? "OK (full)" : "(64 samples)");
        }

        /* ---------- CR-2: FFT path vs direct path ---------- */
        double *Cl = C_all_fft(F_LAM,   N, g, NULL);
        double *CD = C_all_fft(F_LAMDA, N, g, NULL);
        double *CS = C_all_fft(F_LAMSTAR,N, g, NULL);
        {
            int ncheck = (N <= 4000) ? N : 300;
            double el = 0, eD = 0, eS = 0;   /* absolute errors */
            double sl2 = 0, sD2 = 0, sS2 = 0; /* sum f^2 (the natural scale) */
            for (int n = 1; n < N; n++) {
                double v = (double)lamv[n]; sl2 += v * v;
                v = Lamv[n]; sD2 += v * v;
                v = LamS[n]; sS2 += v * v;
            }
            for (int rr = 0; rr < ncheck; rr++) {
                int r = 1 + (int)(((long long)rr * (N - 2)) / (ncheck > 1 ? ncheck - 1 : 1));
                if (r < 1) r = 1;
                double a = C_direct(F_LAM, N, r), b = Cl[r];
                if (fabs(a - b) > el) el = fabs(a - b);
                a = C_direct(F_LAMDA, N, r); b = CD[r];
                if (fabs(a - b) > eD) eD = fabs(a - b);
                a = C_direct(F_LAMSTAR, N, r); b = CS[r];
                if (fabs(a - b) > eS) eS = fabs(a - b);
            }
            /* absolute tolerance = round-off scale of the FFT */
            double log2n = log((double)n_fft_size(N)) / log(2.0);
            double tol_l = 1e-9 * sl2 * log2n, tol_D = 1e-9 * sD2 * log2n, tol_S = 1e-9 * sS2 * log2n;
            /* lambda is INTEGER valued -> exactness check */
            int intbad = 0;
            for (int rr = 0; rr < (ncheck < N ? ncheck : N); rr++) {
                int r = 1 + (int)(((long long)rr * (N - 2)) / ((ncheck < N ? ncheck : N) > 1 ? (ncheck < N ? ncheck : N) - 1 : 1));
                if (r < 1) r = 1;
                double a = C_direct(F_LAM, N, r), b = Cl[r];
                if (fabs(a - round(a)) > 1e-6) intbad++;
                if (fabs(a - b) > 0.5) intbad++;
            }
            if (el > tol_l || eD > tol_D || eS > tol_S || intbad) {
                fprintf(stderr, "CR-2 FAILED N=%d: abs err lam=%.3e (tol %.3e) Lam=%.3e (tol %.3e) LamS=%.3e (tol %.3e) intbad=%d\n",
                        N, el, tol_l, eD, tol_D, eS, tol_S, intbad); exit(3);
            }
            printf("  [CR-2] N=%-8d  FFT vs direct, MAX ABS err: lam=%.2e (tol %.2e)  Lam=%.2e (tol %.2e)  LamS=%.2e (tol %.2e)  OK\n",
                   N, el, tol_l, eD, tol_D, eS, tol_S);
        }

        /* ---------- CR-3: literature cross-check ---------- */
        {
            double cA = C_direct(F_LAM, N, N - 1);
            double cB = L_primer(F_LAM, N);
            double rel = fabs(cA - cB) / (fabs(cA) + 1e-30);
            double rel2 = fabs(Cl[N - 1] - cB) / (fabs(cB) + 1e-30);
            if (!(rel < 1e-9) || !(rel2 < 1e-6)) {
                fprintf(stderr, "CR-3 FAILED N=%d: direct=%.12g primer=%.12g fft=%.12g\n",
                        N, cA, cB, Cl[N - 1]); exit(3);
            }
            printf("  [CR-3] N=%-8d  L(N) = C_lambda(N-1) = %+.6f   (|L| < N-1 = %d : %s)  3 paths OK\n",
                   N, cB, N - 1, (fabs(cB) < (double)(N - 1)) ? "yes" : "NO");
        }

        /* ---------- CR-4: exact closed forms, non-modular ---------- */
        {
            int bad = 0;
            for (int r = 2; r < N && r <= 200; r++) {
                int M = (N - 1) / r;
                double Bl = 0, BD = 0;
                for (int m = 1; m <= M; m++) { Bl += (double)lamv[m] * (double)lamv[r * m]; BD += Lamv[m] * Lamv[r * m]; }
                double model_l = (double)lamv[r] * (double)M;
                double model_D = 0;
                if (ispp[r]) {
                    int p = spf[r], cnt = 0;
                    long long pw = (long long)p;
                    while (pw <= M) { cnt++; pw *= p; }
                    model_D = (double)cnt * log((double)p) * log((double)p);
                }
                if (fabs(Bl - model_l) > 1e-9 * (fabs(model_l) + 1)) { bad++; }
                if (fabs(BD - model_D) > 1e-9 * (model_D + 1)) { bad++; }
            }
            if (bad) { fprintf(stderr, "CR-4 FAILED N=%d: %d mismatches\n", N, bad); exit(3); }
            printf("  [CR-4] N=%-8d  B_lambda(r) = lambda(r)*floor((N-1)/r)  and  "
                   "B_Lambda(r) = 0 unless r is a prime power:  EXACT  OK\n", N);
        }

        /* ---------- CR-5: orthogonality identity ---------- */
        {
            double sl = 0, sd = 0, ss = 0;
            for (int n = 1; n < N; n++) { sl += (double)lamv[n]; sd += Lamv[n]; ss += LamS[n]; }
            double Tl = 0, TD = 0, TS = 0;
            for (int r = 1; r < N; r++) { Tl += Cl[r]; TD += CD[r]; TS += CS[r]; }
            double e1 = fabs(Tl - sl * sl) / (fabs(sl * sl) + 1e-20);
            double e2 = fabs(TD - sd * sd) / (fabs(sd * sd) + 1e-20);
            double e3 = fabs(TS - ss * ss) / (fabs(ss * ss) + 1e-20);
            if (e1 > 1e-8 || e2 > 1e-8 || e3 > 1e-8) {
                fprintf(stderr, "CR-5 FAILED N=%d: e1=%.3e e2=%.3e e3=%.3e\n", N, e1, e2, e3); exit(3);
            }
            printf("  [CR-5] N=%-8d  sum_r C_f(r) = (sum_u f(u))^2 :  lam rel=%.1e  Lam rel=%.1e  Lam* rel=%.1e  OK\n",
                   N, e1, e2, e3);
        }

        /* ---------- CR-6: the deciding measurement ---------- */
        {
            double G = CD[N - 1];                 /* the weighted Goldbach sum */
            double L = Cl[N - 1];                 /* Mangerel's L(N) */
            double sD2 = 0, sL2 = 0;
            for (int r = 1; r < N; r++) {
                if (r == N - 1) continue;
                sD2 += CD[r] * CD[r];
                sL2 += Cl[r] * Cl[r];
            }
            double zD = G / sqrt(sD2 + 1e-300);
            double zL = L / sqrt(sL2 + 1e-300);
            /* also the count of how many coordinates exceed |G| */
            int cntD = 0, cntL = 0;
            for (int r = 1; r < N; r++) {
                if (r == N - 1) continue;
                if (fabs(CD[r]) > fabs(G)) cntD++;
                if (fabs(Cl[r]) > fabs(L)) cntL++;
            }
            /* how many Lambda coordinates are exactly ZERO (the sparse structure) */
            int nzD = 0;
            for (int r = 1; r < N; r++) if (fabs(CD[r]) < 1e-12) nzD++;

            printf("\n  ---- CR-6/CR-7: the deciding measurement ----\n");
            printf("  %-9s %14s %14s %12s %12s %12s %12s\n",
                   "N", "G(N)=C_L(N-1)", "L(N)=C_l(N-1)", "z_Lambda", "z_lambda", "share_L", "share_l");
            printf("  ------------------------------------------------------------------------------------------------------\n");
            double tD2 = 0, tL2 = 0;
            for (int r = 1; r < N; r++) { tD2 += CD[r] * CD[r]; tL2 += Cl[r] * Cl[r]; }
            double shareD = G * G / (tD2 + 1e-300);
            double shareL = L * L / (tL2 + 1e-300);
            printf("  %-9d %14.6f %14.6f %12.6f %12.6f %12.6f %12.6f\n",
                   N, G, L, zD, zL, shareD, shareL);
            printf("     z     = Goldbach coordinate / RMS of the other %d coordinates\n", N - 2);
            printf("     share = C_f(N-1)^2 / sum_r C_f(r)^2  (random phase would give %.3e)\n", 1.0 / (N - 1));
            printf("     #zero = number of Lambda coordinates that are exactly 0: %d of %d\n", nzD, N - 1);
        }

        printf("\n");
        free(Cl); free(CD); free(CS);
        free(spf); free(omega); free(lamv); free(ispr); free(ispp); free(Lamv); free(LamS);
        spf = NULL; omega = NULL; lamv = NULL; ispr = NULL; ispp = NULL; Lamv = NULL; LamS = NULL;
    }

    printf("\n################################################################\n");
    printf("# end of bridge (mode %d)\n", mode);
    printf("################################################################\n");
    return 0;
}
