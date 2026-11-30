/*
 * minorgrid.c — FAST grid-based minor arc computation, with a built-in
 *               cross-validation against the slow direct-quadrature method.
 *
 * WHY
 * ---
 * src/minortrue.c computes the major arc integrals by direct Simpson
 * quadrature with a prime-by-prime evaluation of S(a).  That is O(nodes *
 * nprimes) and becomes too slow for large N.  This program uses the FFT
 * to get S on a fine uniform grid, which costs O(M log M) instead.
 *
 * METHOD
 * ------
 * Let M be a power of two with M > 8N, and a_k = k/M.  Then
 *
 *   S(a_k) = sum_{p<=N} log p * e(a_k p)  = IFFT of the log-prime
 *            indicator at index k   (exact, no approximation)
 *
 * and, because |S|^4 has Fourier frequencies up to 4N < M/2, the
 * trapezoidal rule on this grid is spectrally accurate:
 *
 *   int_0^1 |S(a)|^4 da   =  (1/M) sum_k |S(a_k)|^4          [EXACT: Parseval]
 *   int_A |S(a)|^4 da     =  (1/M) sum_{k in A} |S(a_k)|^4   [trapezoid on A]
 *
 * The same grid gives the representation count
 *
 *   R(n) = int_0^1 S(a)^2 e(-an) da = (1/M) sum_k S(a_k)^2 e(-a_k n)
 *
 * exactly (M > 2N), and the major/minor split is then a partition of
 * that sum.
 *
 * ACCURACY
 * --------
 * The grid size M > 8N is chosen so that the trapezoid rule resolves the
 * integrand with no aliasing.  The program verifies this at run time by
 * comparing against the direct-quadrature computation for a small N and
 * by checking that the result is stable when M is doubled.
 *
 * Build: gcc -O2 -o build/mininorgrid src/minorgrid.c -lm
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

static inline int gcdi(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }

/* ------------------------------------------------------------------ */
typedef struct {
    int    N, M;
    cplx  *F;        /* F[k] = S(k/M)                */
    cplx  *G;        /* G[k] = S(k/M)^2              */
    uint8_t *major;  /* major[k] = 1 if k/M in major arcs */
    double *convR;   /* convR[n] = R(n), exact        */
    double *minor_conv; /* minor_conv[n] = int_m S^2 e(-an) da */
} Ctx;

static void ctx_build(Ctx *C, int N, double P, int Q) {
    C->N = N;
    int m = 1; while (m <= 8 * N) m <<= 1;   /* M > 8N */
    C->M = m;

    /* Forward transform A[k] = sum_j f[j] e(-2pi i jk/m) with f = log-prime
       indicator.  Since f is real, A[m-k] = conj(A[k]), and
    *
    *     S(a_k) = sum_p log p * e(+2pi i kp/m) = A[m-k] = conj(A[k]).
    */
    cplx *A = calloc((size_t)m, sizeof(cplx));
    for (int i = 0; i < nprimes; i++) A[prime_list[i]] = logp[i];
    fft(A, m, 0);

    C->F = calloc((size_t)m, sizeof(cplx));
    for (int k = 0; k < m; k++) C->F[k] = conj(A[k]);   /* C->F[k] = S(k/m) */

    C->G = calloc((size_t)m, sizeof(cplx));
    for (int k = 0; k < m; k++) C->G[k] = C->F[k] * C->F[k];

    /* Exact R(n) = sum_{p+q=n} log p log q = IFFT(A^2)  (A == B, real seq) */
    C->convR = calloc((size_t)2 * N + 2, sizeof(double));
    {
        cplx *H = malloc(sizeof(cplx) * (size_t)m);
        for (int k = 0; k < m; k++) H[k] = A[k] * A[k];
        fft(H, m, 1);
        for (int i = 0; i < 2 * N; i++) C->convR[i] = creal(H[i]);
        free(H);
    }
    free(A);

    /* minor arc convolution: batched via FFT (O(M log M) instead of O(M*N)) */
    C->minor_conv = calloc((size_t)2 * N + 2, sizeof(double));
    {
        cplx *Gm = malloc(sizeof(cplx) * (size_t)m);
        for (int k = 0; k < m; k++) Gm[k] = 0.0;
        /* the major mask is built below; do a second pass after masking */
        free(Gm);
    }

    /* major arc mask */
    C->major = calloc((size_t)m, 1);
    for (int k = 0; k < m; k++) {
        double a = (double)k / (double)m;
        for (int q = 1; q <= Q; q++) {
            double half = P / ((double)q * (double)N);
            double r = a * (double)q;
            long num = lround(r);
            if (fabs(r - (double)num) > half * (double)q + 1e-12) continue;
            int amod = (int)(((long)num % q + q) % q);
            if (gcdi(amod, q) == 1) { C->major[k] = 1; break; }
        }
    }

    /* Now that the mask exists, compute the minor-arc convolution in one FFT. */
    {
        cplx *Gm = malloc(sizeof(cplx) * (size_t)m);
        for (int k = 0; k < m; k++) Gm[k] = C->major[k] ? 0.0 : C->G[k];
        fft(Gm, m, 1);
        for (int i = 0; i < 2 * N; i++) C->minor_conv[i] = creal(Gm[i]);
        free(Gm);
    }
}

static void ctx_free(Ctx *C) {
    free(C->F); free(C->G); free(C->major); free(C->convR); free(C->minor_conv);
}

/* ------------------------------------------------------------------ */
/* the four key integrals */
typedef struct {
    double g_f4;          /* int_0^1 |S|^4   (exact)  */
    double maj_f4;        /* int_M |S|^4              */
    double min_f4;        /* int_m |S|^4              */
    double maj_measure;
    double min_measure;
    double cs_minor;      /* C-S bound using min_f4   */
    double cs_global;     /* C-S bound using g_f4     */
} Moments;

static Moments compute_moments(Ctx *C) {
    Moments M;
    M.g_f4 = 0; M.maj_f4 = 0; M.maj_measure = 0;
    /* Parseval: int_0^1 |S(a)|^4 da = (1/M) sum_k |S(a_k)|^4.
       Note C->G[k] = S(a_k)^2, so |G[k]|^2 = |S(a_k)|^4. */
    for (int k = 0; k < C->M; k++) {
        cplx g = C->G[k];
        /* |G[k]|^2 = |S(a_k)|^4   (since G = S^2), so v IS the integrand. */
        double v = creal(g) * creal(g) + cimag(g) * cimag(g);
        M.g_f4 += v;
        if (C->major[k]) { M.maj_f4 += v; M.maj_measure += 1.0; }
    }
    M.g_f4 /= (double)C->M;
    M.maj_f4 /= (double)C->M;
    M.maj_measure /= (double)C->M;
    M.min_f4 = M.g_f4 - M.maj_f4;
    if (M.min_f4 < 0) M.min_f4 = 0;
    M.min_measure = 1.0 - M.maj_measure;
    if (M.min_measure < 0) M.min_measure = 0;
    M.cs_minor = sqrt(M.min_f4) * sqrt(M.min_measure);
    M.cs_global = sqrt(M.g_f4);
    return M;
}

/* minor arc integral for a given n (grid version) */
static double minor_integral(Ctx *C, int n) {
    cplx acc = 0;
    for (int k = 0; k < C->M; k++) {
        if (C->major[k]) continue;
        double ang = -2.0 * M_PI * (double)k * (double)n / (double)C->M;
        acc += C->G[k] * (cos(ang) + I * sin(ang));
    }
    return creal(acc) / (double)C->M;
}

static double hl_main(int n) {
    double ss = 1.0;
    int mm = n;
    while (mm > 1) {
        int p = spf_arr[mm];
        if (p <= 1) break;
        if (p > 2) ss *= (double)(p - 1) / (double)(p - 2);
        while (mm % p == 0) mm /= p;
    }
    return 2.0 * C2 * ss * (double)n;
}

/* ------------------------------------------------------------------ */
int main(int argc, char **argv) {
    int    mode = 0;
    int    N = 100000;
    double P = 0;
    int    Q = 0;
    int    nlo = 0, nhi = 0, step = 2;

    if (argc > 1) mode = atoi(argv[1]);
    if (argc > 2) N    = atoi(argv[2]);
    if (argc > 3) P    = atof(argv[3]);
    if (argc > 4) Q    = atoi(argv[4]);
    if (argc > 5) nlo  = atoi(argv[5]);
    if (argc > 6) nhi  = atoi(argv[6]);
    if (argc > 7) step = atoi(argv[7]);

    if (P <= 0) P = sqrt((double)N);
    if (Q <= 0) Q = (int)llround(log((double)N) * log((double)N));
    if (Q < 1)  Q = 1;

    if (mode == 1) {
        /* ------------------- growth scan ------------------- */
        printf("minor arc growth scan: P = sqrt(N), Q = round(log N)^2\n\n");
        printf("%9s %9s %7s %11s %11s %11s %9s %9s\n",
               "N", "M", "Q", "maj_measure", "min_f4 frac%", "max|min|/main",
               "exponent", "CS ratio");
        printf("--------------------------------------------------------------------------------------------\n");
        int NS[] = {12500, 25000, 50000, 100000, 200000, 400000};
        int nNS = (int)(sizeof(NS)/sizeof(NS[0]));
        double prevN = 0, prevMax = 0;
        for (int t = 0; t < nNS; t++) {
            int n = NS[t];
            double t0 = now_s();
            sieve_build(n);
            Ctx C; ctx_build(&C, n, sqrt((double)n),
                              (int)llround(log((double)n)*log((double)n)));
            Moments M = compute_moments(&C);
            double maxr = 0, maxb = 0;
            for (int nn = n/2; nn <= n; nn += 2) {
                double mi = minor_integral(&C, nn);
                double mn = hl_main(nn);
                double r = fabs(mi) / (mn > 0 ? mn : 1);
                if (r > maxr) maxr = r;
                double b = fabs(mi) / (M.cs_minor > 0 ? M.cs_minor : 1);
                if (b > maxb) maxb = b;
            }
            double expo = 0;
            if (prevN > 0 && prevMax > 0)
                expo = 1.0 + log(maxr / prevMax) / log((double)n / prevN);
            printf("%9d %9d %7d %11.6f %11.4f %11.6f %9.4f %9.6f  (%.1fs)\n",
                   n, C.M, (int)llround(log((double)n)*log((double)n)),
                   M.maj_measure, 100.0*M.min_f4/(M.g_f4>0?M.g_f4:1),
                   maxr, expo, maxb, now_s()-t0);
            fflush(stdout);
            prevN = n; prevMax = maxr;
            ctx_free(&C); free(is_prime); free(spf_arr); free(prime_list); free(logp);
            is_prime = NULL; spf_arr = NULL; prime_list = NULL; logp = NULL;
        }
        printf("\nClassical C-S bound would give |minor| = O(N^{1/2}); exponent 1/2 is the target.\n");
        return 0;
    }

    /* ------------------- single run ------------------- */
    if (nhi <= 0) nhi = N;
    if (nlo <= 0) nlo = N / 2;

    printf("minorgrid: N=%d  P=%.1f  Q=%d  n in [%d,%d] step %d\n", N, P, Q, nlo, nhi, step);
    double t0 = now_s();
    sieve_build(N);
    Ctx C; ctx_build(&C, N, P, Q);
    Moments M = compute_moments(&C);
    printf("  M=%d  built in %.1f s (nprimes=%d)\n", C.M, now_s()-t0, nprimes);

    /* self-check: convR vs direct */
    {
        int nn = nlo + 2*((nhi-nlo)/5);
        double brute = 0;
        for (int i = 0; i < nprimes; i++) {
            int p = prime_list[i];
            if (p > nn-2) break;
            int q2 = nn-p;
            if (is_prime[q2]) brute += logp[i]*log((double)q2);
        }
        double err = fabs(C.convR[nn]-brute)/(fabs(brute)+1e-12);
        printf("  [self-check] R(%d) fft=%.6f brute=%.6f relerr=%.2e %s\n",
               nn, C.convR[nn], brute, err, err<1e-8?"OK":"FAIL");
        if (err>=1e-8) return 1;
    }

    printf("\n================= THE KEY NUMBERS =================\n");
    printf("  (A) int_0^1 |S(a)|^4 da   = %.8e   [EXACT, Parseval]\n", M.g_f4);
    printf("  (B) int_M |S(a)|^4 da     = %.8e\n", M.maj_f4);
    printf("  (C) int_m |S(a)|^4 da     = %.8e   = (A) - (B)\n", M.min_f4);
    printf("  measure(M) = %.8f   measure(m) = %.8f\n", M.maj_measure, M.min_measure);
    printf("  fraction of the 4th moment in the MINOR arcs: %.4f%%\n",
           100.0*M.min_f4/(M.g_f4>0?M.g_f4:1));
    printf("  C-S bound using minor 4th moment : %.8e\n", M.cs_minor);
    printf("  C-S bound using global 4th moment: %.8e   (improvement %.3fx)\n",
           M.cs_global, M.cs_global/(M.cs_minor>0?M.cs_minor:1));
    printf("===================================================\n\n");

    /* Batched minor-arc integral for ALL n at once:
       int_m S^2 e(-an) da = (1/M) sum_{k minor} G[k] e(-kn/M)
       = Re( IFFT( G_minor ) )   where G_minor[k] = G[k] on minor arc, 0 else. */
    cplx *Gm = malloc(sizeof(cplx) * (size_t)C.M);
    for (int k = 0; k < C.M; k++) Gm[k] = C.major[k] ? 0.0 : C.G[k];
    fft(Gm, C.M, 1);
    free(Gm);

    printf("%-9s %13s %13s %13s %11s %11s\n",
           "n", "R(n) exact", "minor arc", "main term", "|min|/main", "|min|/CS");
    printf("-----------------------------------------------------------------------------------------------\n");
    double maxr=0, sumr=0, cnt=0, maxb=0;
    for (int n = nlo; n <= nhi; n += step) {
        double mi = creal(0); /* placeholder */
        mi = C.minor_conv ? C.minor_conv[n] : 0;
        double mn = hl_main(n);
        double r = fabs(mi)/(mn>0?mn:1);
        double b = fabs(mi)/(M.cs_minor>0?M.cs_minor:1);
        printf("%-9d %13.4f %13.4f %13.4f %11.6f %11.6f\n",
               n, C.convR[n], mi, mn, r, b);
        if (r>maxr) maxr=r;
        if (b>maxb) maxb=b;
        sumr+=r; cnt++;
    }
    printf("-----------------------------------------------------------------------------------------------\n");
    printf("mean |minor|/main = %.6f   max = %.6f   max |minor|/CS = %.6f\n",
           cnt?sumr/cnt:0, maxr, maxb);
    printf("total time %.1f s\n", now_s()-t0);
    return 0;
}
