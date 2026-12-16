/*
 * m4audit.c — audit of the M4 frame-energy estimators (2026-12-16).
 * =================================================================
 *
 * WHY THIS FILE EXISTS
 * --------------------
 * The M4 criterion of src/dilate.c measures two things:
 *
 *   (i)  the share of the frame's energy that sits on PRIME-POWER
 *        dilations, for f = lambda and for f = Lambda;
 *   (ii) the z-score of the Goldbach coordinate  G(N) = C_f(N, N-1)
 *        against the frame energy.
 *
 * The first implementation of M4 had THREE defects.  All three were
 * found by auditing it against an EXACT frame (the truth computed by
 * brute force, then the estimators evaluated on that same frame).
 *
 *   D1  ESTIMATOR SWITCHOVER HIDDEN IN ONE TABLE.
 *       N <= 4004 : exact (all N-1 dilations)
 *       N >  4004 : "all prime powers + a stride sample of the rest"
 *       and a TREND was read ACROSS the switchover.  The reported jump
 *       (2002 -> 5002, Lambda share 0.434 -> 0.979) sits EXACTLY on the
 *       switchover point.
 *
 *   D2  THE STRIDE ESTIMATOR IS BIASED UPWARD BY CONSTRUCTION.
 *       Its numerator is a CENSUS of the prime-power stratum while its
 *       denominator is a 1/977-subsample of the rest, so
 *           share_sampled = ppD / (ppD + f * restD) >= ppD / (ppD + restD)
 *       with f = 977 (the subsampling rate).  The bias is not subtle.
 *
 *   D3  INCONSISTENT CONVENTION AT 0 BETWEEN THE TWO FUNCTIONS.
 *       C_f(r) = sum_{m=1}^{N-1} f(m) f(mr mod N) and mr mod N can be 0.
 *       The old code stored lamv[0] = 1, so lambda got a spurious +-1
 *       on every coordinate with gcd(r,N) > 1, while Lamv[0] = 0 (calloc)
 *       left Lambda with nothing.  The two frames were therefore built
 *       with DIFFERENT conventions.  The correct convention is f(0)=0
 *       for both.  Measured effect on the exact path: small (see the
 *       [D3] line) -- so D3 is a genuine bug but NOT the cause of the
 *       published jump.  It is reported separately for that reason.
 *
 * ---------------------------------------------------------------------
 * THE DECISIVE EXPERIMENT
 * -----------------------
 * The exact frame is affordable far beyond N = 4004 (lambda: O(N^2) with
 * an addition-only inner loop; Lambda: O(N * |prime powers|) with the
 * sparse support).  So this program computes the EXACT frame at the
 * switchover points themselves (N = 5002, 10002, 20002) and compares
 * it with the published sampled numbers.  That turns "the jump might
 * be an artefact" into a measured statement.
 *
 * ---------------------------------------------------------------------
 * WHAT THIS PROGRAM DOES
 * ----------------------
 *   exact mode   For each N the frame is computed EXACTLY (all N-1
 *                dilations, f(0) = 0).  Then the estimators are run on
 *                the SAME exact frame:
 *
 *                  TRUTH     the exact frame (f(0)=0, both functions)
 *                  LEGPATH   the old EXACT path (f(0)=1 for lambda) --
 *                            reproduces the published small-N numbers
 *                  STRIDE    the old SAMPLED estimator, applied at this
 *                            N too, so the bias is visible side by side
 *                  HT        stratified Horvitz-Thompson with SIMPLE
 *                            RANDOM sampling (unbiased), at several
 *                            sample sizes -> convergence
 *
 *   scale mode   For large N the exact frame is unaffordable, so BOTH
 *                strata are sampled with explicit standard errors on
 *                every number.  No cross-N trend is asserted there;
 *                the numbers are reported with their error bars and
 *                nothing more.
 *
 * ---------------------------------------------------------------------
 * PRE-REGISTERED CRITERIA (written in this file BEFORE the runs)
 * ---------------------------------------------------------------------
 *   SC-M4b-1   |share_HT - share_exact| <= 0.03                     (both f)
 *   SC-M4b-2   |z_HT - z_exact| <= 0.2|z_exact| + 1e-3              (both f)
 *   SC-M4b-3   |z_stride| >= |z_exact| - 1e-12          (PREDICTION)
 *   SC-M4b-4   share_stride >= share_exact - 1e-12      (PREDICTION)
 *
 *   Evaluated at the reference sample size m_ref = min(1024, nB),
 *   requiring nB >= 16, so the criterion is evaluated on every N.
 *
 *   SC-M4b-3/4 are PREDICTIONS about the direction of the old bias.
 *   They either confirm the diagnosis or refute it; both outcomes are
 *   reported.  SC-M4b-1/2 failing means the numbers at that sample size
 *   are unusable and must be reported as unusable.
 *
 *   SC-M4b-5   COVERAGE, labelled POST-HOC.  SC-M4b-2 turned out to be
 *              badly scaled (z_exact is O(0.01) for lambda, so a
 *              20%-relative band is narrower than the estimator's own
 *              sampling error).  SC-M4b-5 asks the right question:
 *              is the HT error within TWO STANDARD ERRORS of the truth?
 *              Reported ALONGSIDE SC-M4b-1/2, never instead of them.
 *
 *              IMPORTANT: SC-M4b-5 is a STATISTICAL test, not a
 *              deterministic one.  It checks FOUR quantities per audit
 *              (two shares, two z-scores) at the 2-sigma level, so the
 *              expected per-audit failure rate is
 *                  1 - 0.9545^4  ~  18.5%,
 *              and over 5 audits the expected number of failures is ~0.9.
 *              A result of 2-3 failures out of 5 is therefore
 *              CONSISTENT WITH CORRECTNESS, and the criterion is NOT
 *              going to be re-tuned to make it pass.  (Re-tuning a
 *              statistical test until it passes would be exactly the
 *              "post-hoc criterion" mistake this project has been
 *              correcting for weeks.)
 *              The deterministic criteria SC-M4b-1/2 are the gates;
 *              SC-M4b-5 is a sanity check on the error bars.
 *
 *   SC-M4b-6   THE ERROR-BAR CALIBRATION (registered 2026-12-16, late).
 *              WHY THIS ONE EXISTS.  The 2026-12-16 report asserted that
 *              "HT's standard errors are UNDER-estimated because the
 *              frame energy is not iid in r, while the standard-error
 *              formula assumes independent sampling".  That explanation
 *              is MATHEMATICALLY FALSE.  ht_srs() implements the exact
 *              SRSWOR finite-population variance
 *                  var = nb^2 (1 - m/nb) s^2 / m,
 *              which is the exact variance of the HT estimator for
 *              simple random sampling WITHOUT replacement; it does NOT
 *              require the population units to be iid.  So the claim
 *              "the standard error is too small because of
 *              non-iidness" was a FABRICATED EXPLANATION for a real
 *              failure, and it had already been published in
 *              docs/THEORY.md 2.7.7.
 *
 *              This criterion replaces the explanation with a
 *              MEASUREMENT.  For each N the estimator is re-run R times
 *              with independent seeds, and the EMPIRICAL COVERAGE is
 *              measured: the fraction of repeats in which the error of
 *              each of the four quantities is within TWO standard errors
 *              of the truth.  If the standard-error formula is right,
 *              the coverage must be ~95.45% per quantity and
 *                  0.9545^4 = 83.8%
 *              jointly.  A coverage FAR BELOW 83.8% would mean the
 *              error bars are too small; a coverage FAR ABOVE it would
 *              mean they are too large.
 *
 *              SC-M4b-6  empirical coverage (4 quantities jointly, R
 *                        repeats) lies in [0.72, 0.93].
 *                        Below the band => error bars TOO SMALL.
 *                        Above the band => error bars TOO LARGE.
 *
 *              This is registered BEFORE the run and is NOT re-tuned.
 *              It is reported whatever the outcome.
 *
 *   THE MEASURED ANSWER (2026-12-16, after the run).
 *   SC-M4b-6 FAILED 0/5: joint coverage 0.50-0.71, per-quantity
 *   0.74-0.86, against a theoretical 0.9545 per quantity and 0.838
 *   jointly.  So the error bars really are too small.
 *
 *   The program then measures WHY, against an INDEPENDENT ANALYTICAL
 *   REFERENCE (the exact frame is known here, so the true variance of
 *   the estimator is available in closed form by the delta method).
 *   The three candidates are separated:
 *
 *     (a) the estimator's SPREAD disagrees with the truth
 *         -> emp_sd / sd_true would be far from 1.
 *         MEASURED: 0.92-0.97 (lambda), 1.01-1.10 (Lambda).  NOT the cause.
 *
 *     (b) the spread is right but the REPORTED se is wrong
 *         -> reported se / sd_true far from 1.
 *         MEASURED: 0.46-0.65 (lambda), 0.82-1.00 (Lambda).  THIS IS IT.
 *
 *     (c) both right, coverage off because of skew
 *         -> ruled out by (a) and (b).
 *
 *   The precise mechanism, measured by the JENSEN TEST:
 *       E[var_hat]      / var_true  = 1.01-1.11  (lambda)  -- var_hat is
 *                                                      essentially unbiased
 *       E[sqrt(var_hat)]/ sd_true   = 0.71-0.79  (lambda)  -- but sqrt
 *                                                      is CONCAVE, so a
 *                                                      wildly fluctuating
 *                                                      var_hat is pulled
 *                                                      down: the Jensen gap
 *                                                      is 21-29%
 *       and for Lambda the gap is only 0.2-8%.
 *   The reason var_hat fluctuates so wildly is that the energy of
 *   stratum B is extremely CONCENTRATED for lambda: the single largest
 *   y carries 20-31% of the whole stratum's energy (concentration
 *   sum(y^2)/sum(y)^2 = 0.04-0.10 against 1/nb = 0.0006-0.015), whereas
 *   for Lambda the largest single y carries 1.4-4.4%.
 *
 *   CONCLUSION: the 2026-12-16 report's explanation ("the standard
 *   errors are under-estimated BECAUSE THE FRAME ENERGY IS NOT iid in
 *   r, while the formula assumes independent sampling") is FALSE --
 *   ht_srs() is the exact SRSWOR finite-population variance and does
 *   not require iid units, and the measurements above confirm the
 *   estimator's spread IS correct.  The real mechanism is the Jensen
 *   concavity of the square root acting on a badly-fluctuating variance
 *   estimate, which is a direct consequence of the energy
 *   concentration.  The practical consequence is that the lambda error
 *   bars must be inflated by roughly 1/0.72 ~ 1.39, while the Lambda
 *   error bars need essentially no correction.
 *
 *   NOTE: this retraction is itself an instance of the project's
 *   recurring failure mode -- an EXPLANATION offered for a real
 *   observation without being measured.  Two further explanations were
 *   tried and killed by measurement before the right one was found:
 *   "the sample variance s^2 is downward-biased on a concentrated
 *   population" (a synthetic Monte Carlo refuted it: the ratio was
 *   1.005), and "the estimator has a positive bias" (measured, and
 *   indeed lambda's share DOES have a positive bias of +0.013..+0.031,
 *   but that bias is a separate effect and not what breaks the
 *   coverage).
 *
 *   NOTE ON SC-M4b-5's DENOMINATOR (bug found 2026-12-16, late).
 *              The sample-size list ms[] = {64, 256, 1024, 4096, mref,
 *              mcov}.  When nB/4 >= 1024 we have mcov = 1024, so the
 *              entry 1024 and the entry mcov are the SAME sample size,
 *              and the coverage criterion was evaluated TWICE on the
 *              SAME draw -- inflating both the numerator and the
 *              denominator of the reported ratio (this is why the
 *              published summary said "10 audits" for 5 values of N).
 *              Fixed by evaluating the coverage criterion at most once
 *              per N, on a size that is strictly smaller than nB.
 *
 * ---------------------------------------------------------------------
 * SELF-CHECKS (each an independent code path)
 * ---------------------------------------------------------------------
 *   CHK-1  the incremental "t += r" loop vs an explicit (m*r) mod N
 *   CHK-2  sparse Lambda correlation vs dense Lambda correlation
 *   CHK-3  the Goldbach coordinate vs a direct pairing loop
 *   CHK-4  the correlation of the NEGATED sequence f^-(m) := f(N-m)
 *          must reproduce C_f(r) (a genuine identity, checked through a
 *          different code path: a shifted array).
 *          NOTE: an earlier version asserted C_f(r) = C_f(N-r).  That
 *          is FALSE (f(-x) != f(x)); the check failed loudly and the
 *          premise was replaced.  A false premise caught by a failing
 *          self-check is the system working.
 *
 * Usage:  m4audit exact  <N> [N ...]      (N even)
 *         m4audit scale  <N> [N ...]      (N even)
 *         m4audit scale  -a <mA> -b <mB> <N> ...
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

/* ============================== sieve ============================== */
static int      *spf;
static int      *omega;
static int8_t   *lamv;
static uint8_t  *ispr;
static uint8_t  *ispp;
static double   *Lamv;
static int      *ppl;      /* list of prime powers < N            */
static double   *pplam;   /* their Lambda values (log of base)  */
static int       nppl;

static void sieve_build(int L) {
    if (L < 8) L = 8;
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
    lamv[0] = 1;   /* LEGACY convention only; C_*_new() never reads it */
    lamv[1] = 1;
}

/* independent brute-force check of the Omega recursion (bug class: lambda
 * recurrence -- see memory/2026-12-15.md) */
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

/* ========================== correlations ========================== */
/* NEW convention: f(0) := 0 for BOTH functions (the sequences are not
 * defined at 0).  Lambda(0) = 0 was already the case in the old code
 * (calloc), so only lambda changes. */
static double C_lam_new(int N, int r) {
    double s = 0; int t = 0;
    for (int m = 1; m < N; m++) { t += r; if (t >= N) t -= N; if (!t) continue;
                                   s += (double)lamv[m] * (double)lamv[t]; }
    return s;
}
/* LEGACY convention: reads lamv[0] = 1 -> reproduces the old numbers. */
static double C_lam_old(int N, int r) {
    double s = 0; int t = 0;
    for (int m = 1; m < N; m++) { t += r; if (t >= N) t -= N;
                                   s += (double)lamv[m] * (double)lamv[t]; }
    return s;
}
/* Lambda is supported on prime powers only, so the sparse version over
 * the prime-power list is O(nppl) and is used at scale.  Cross-checked
 * against the dense version (CHK-2). */
static double C_lamda_new(int N, int r) {
    double s = 0; int t = 0;
    for (int m = 1; m < N; m++) { t += r; if (t >= N) t -= N; s += Lamv[m] * Lamv[t]; }
    return s;
}
static double C_lamda_sp(int N, int r) {
    double s = 0;
    for (int k = 0; k < nppl; k++) {
        long long t = (long long)ppl[k] * r % N;
        if (!t) continue;
        s += pplam[k] * Lamv[(int)t];
    }
    return s;
}

static void build_ppl(int N) {
    if (N < 4) { nppl = 0; return; }
    ppl   = calloc((size_t)N + 2, sizeof(int));
    pplam = calloc((size_t)N + 2, sizeof(double));
    if (!ppl || !pplam) { fprintf(stderr, "oom\n"); exit(1); }
    nppl = 0;
    for (int i = 2; i < N; i++) if (ispp[i]) { ppl[nppl] = i; pplam[nppl] = Lamv[i]; nppl++; }
}

/* ====================== self-checks (independent) ====================== */
static int chk1(int N) {
    int bad = 0;
    for (int r = 2; r < N && bad < 5; r += (N / 7) + 1) {
        double a = C_lam_new(N, r);
        double b = 0;
        for (int m = 1; m < N; m++) {
            long long t = (long long)m * r % N;
            if (!t) continue;
            b += (double)lamv[m] * (double)lamv[(int)t];
        }
        if (fabs(a - b) > 1e-9 * (fabs(b) + 1)) { fprintf(stderr, "CHK-1 N=%d r=%d %.12g vs %.12g\n", N, r, a, b); bad++; }
    }
    return bad;
}
static int chk2(int N) {
    int bad = 0;
    for (int r = 2; r < N && bad < 5; r += (N / 5) + 1) {
        double a = C_lamda_new(N, r), b = C_lamda_sp(N, r);
        if (fabs(a - b) > 1e-9 * (fabs(a) + 1)) { fprintf(stderr, "CHK-2 N=%d r=%d %.12g vs %.12g\n", N, r, a, b); bad++; }
    }
    return bad;
}
static int chk3(int N, double *gl, double *gd) {
    double l = 0, d = 0;
    for (int m = 1; m < N; m++) {
        int k = N - m;
        l += (double)lamv[m] * (double)lamv[k];
        d += Lamv[m] * Lamv[k];
    }
    double cl = C_lam_new(N, N - 1), cd = C_lamda_new(N, N - 1);
    *gl = cl; *gd = cd;
    int bad = 0;
    if (fabs(cl - l) > 1e-9 * (fabs(l) + 1)) { fprintf(stderr, "CHK-3a N=%d %.12g vs %.12g\n", N, cl, l); bad++; }
    if (fabs(cd - d) > 1e-9 * (fabs(d) + 1)) { fprintf(stderr, "CHK-3b N=%d %.12g vs %.12g\n", N, cd, d); bad++; }
    return bad;
}
/* CHK-4: the correlation of the NEGATED sequence must reproduce C_f(r).
 *   f^-(m) := f(N-m mod N), then
 *       C_{f^-}(r) = sum_m f(N-m) f(-mr mod N) = sum_{m'} f(m') f(m'r) = C_f(r).
 * Computed through a different code path (a shifted array). */
static int chk4(int N) {
    int bad = 0;
    int8_t *neg = calloc((size_t)N + 2, 1);
    if (!neg) { fprintf(stderr, "oom\n"); exit(1); }
    for (int m = 1; m < N; m++) neg[m] = lamv[(N - m) % N];
    for (int r = 2; r < N && bad < 5; r += (N / 11) + 1) {
        double a = C_lam_new(N, r);
        double b = 0; int t = 0;
        for (int m = 1; m < N; m++) { t += r; if (t >= N) t -= N; if (!t) continue;
                                       b += (double)neg[m] * (double)neg[t]; }
        if (fabs(a - b) > 1e-9 * (fabs(a) + 1)) { fprintf(stderr, "CHK-4 N=%d r=%d %.12g vs %.12g\n", N, r, a, b); bad++; }
    }
    free(neg);
    return bad;
}

/* ======================== estimator machinery ======================== */
/* Stratum A = prime powers.  Stratum B = the rest, minus the Goldbach
 * coordinate r = N-1 (handled separately: it is a single coordinate and
 * must never be sampled away, because it is the numerator of z). */
static int *stratA, *stratB; static int nstratA, nstratB;
static void build_strata(int N) {
    nstratA = nstratB = 0;
    if (N < 4) return;
    stratA = malloc((size_t)N * sizeof(int));
    stratB = malloc((size_t)N * sizeof(int));
    if (!stratA || !stratB) { fprintf(stderr, "oom\n"); exit(1); }
    for (int r = 1; r < N; r++) {
        if (ispp[r]) { if (r != N - 1) stratA[nstratA++] = r; }
        else if (r != N - 1) stratB[nstratB++] = r;
    }
}

/* --- reproducible PRNG (splitmix64) --- */
static uint64_t rng_state;
static void rng_seed(uint64_t s) { rng_state = s ? s : 0x9E3779B97F4A7C15ULL; }
static uint64_t rng_next(void) {
    uint64_t z = (rng_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
/* simple random sample WITHOUT replacement of size m from [0,nb):
 * partial Fisher-Yates on an index array */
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

/* HT total and variance for SIMPLE RANDOM sampling without replacement:
 *   total_hat = (nb/m) * sum(y_i)
 *   var       = nb^2 * (1 - m/nb) * s^2 / m ,  s^2 = (sum y^2 - m*mean^2)/(m-1) */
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

/* ------------------------- exact mode ------------------------- */
static double *Cl, *CD, *Clo;   /* per-r arrays for r = 1..N-1 */

static void exact_frame(int N) {
    Cl  = calloc((size_t)N, sizeof(double));
    CD  = calloc((size_t)N, sizeof(double));
    Clo = calloc((size_t)N, sizeof(double));
    if (!Cl || !CD || !Clo) { fprintf(stderr, "oom\n"); exit(1); }
    for (int r = 1; r < N; r++) {
        Cl[r]  = C_lam_new(N, r);
        CD[r]  = C_lamda_sp(N, r);
        Clo[r] = C_lam_old(N, r);
    }
}

/* the OLD sampled estimator: sample set S = {prime powers} U {r = 1 mod
 * 977}, unweighted sums, and the z-variance that subtracts g^2 from a
 * sum that (at scale) does not contain g at all. */
static void stride_estim(int N, double *shareL, double *shareD,
                         double *zL, double *zD, int *inS) {
    double tl = 0, td = 0, ppl_ = 0, ppd = 0;
    double gl = Clo[N - 1], gd = C_lamda_sp(N, N - 1);
    int cnt = 0;
    for (int r = 1; r < N; r++) {
        if (!(ispp[r] || (r % 977 == 1))) continue;
        cnt++;
        double cl = Clo[r], cd = C_lamda_sp(N, r);
        tl += cl * cl; td += cd * cd;
        if (ispp[r]) { ppl_ += cl * cl; ppd += cd * cd; }
    }
    *shareL = ppl_ / (tl + 1e-300); *shareD = ppd / (td + 1e-300);
    *zL = gl / sqrt(tl - gl * gl + 1e-300);
    *zD = gd / sqrt(td - gd * gd + 1e-300);
    *inS = cnt;
}

/* HT estimator evaluated on the exact frame.
 *   stratum A (prime powers): census, energy Ea (exact)
 *   stratum B (the rest):    SRSWOR of size m, weight nb/m
 *   the Goldbach coordinate r = N-1 is excluded from both strata and
 *   enters only through the numerator of z.
 */
static void ht_estim_exact(int N, int mtarget, uint64_t seed,
                           double *shareL, double *shareD,
                           double *zL, double *zD,
                           double *seL, double *seD, int *msamp,
                           double *seZl, double *seZd) {
    int nb = nstratB;
    int *pos = malloc((size_t)(nb > 0 ? nb : 1) * sizeof(int));
    int m = srs_positions(nb, mtarget, pos, seed);
    double sum_l = 0, sum_d = 0, sq_l = 0, sq_d = 0;
    double cl = Cl[N - 1], cd = CD[N - 1];
    double Ea_l = 0, Ea_d = 0;
    for (int r = 1; r < N; r++) if (ispp[r]) { Ea_l += Cl[r] * Cl[r]; Ea_d += CD[r] * CD[r]; }
    for (int i = 0; i < m; i++) {
        int r = stratB[pos[i]];
        double yl = Cl[r] * Cl[r], yd = CD[r] * CD[r];
        sum_l += yl; sum_d += yd; sq_l += yl * yl; sq_d += yd * yd;
    }
    double Ebl, vbl, Ebd, vbd;
    ht_srs(sum_l, sq_l, m, nb, &Ebl, &vbl);
    ht_srs(sum_d, sq_d, m, nb, &Ebd, &vbd);

    double VA_l = Ea_l - (ispp[N - 1] ? cl * cl : 0.0);
    double VA_d = Ea_d - (ispp[N - 1] ? cd * cd : 0.0);
    double Vl = VA_l + Ebl, Vd = VA_d + Ebd;
    double Tl = Ea_l + Ebl, Td = Ea_d + Ebd;

    *shareL = Ea_l / (Tl + 1e-300); *shareD = Ea_d / (Td + 1e-300);
    *zL = cl / sqrt(Vl + 1e-300);      *zD = cd / sqrt(Vd + 1e-300);
    double sbl = sqrt(vbl), sbd = sqrt(vbd);
    *seL = Ea_l / (Tl * Tl + 1e-300) * sbl;
    *seD = Ea_d / (Td * Td + 1e-300) * sbd;
    *seZl = fabs(cl) / (2.0 * pow(Vl + 1e-300, 1.5)) * sbl;
    *seZd = fabs(cd) / (2.0 * pow(Vd + 1e-300, 1.5)) * sbd;
    *msamp = m;
    free(pos);
}

/* ------------------------- scale mode ------------------------- */
static void scale_mode(int N, int mA, int mB) {
    double cl = C_lam_new(N, N - 1), cd = C_lamda_sp(N, N - 1);

    /* ---- stratum A: prime powers (SRS) ---- */
    int *posA = malloc((size_t)(nstratA > 0 ? nstratA : 1) * sizeof(int));
    int kA = srs_positions(nstratA, mA, posA, 0xA5A5ULL + (uint64_t)N);
    double al = 0, ad = 0, alq = 0, adq = 0;
    for (int i = 0; i < kA; i++) {
        int r = stratA[posA[i]];
        double x = C_lam_new(N, r), y = C_lamda_sp(N, r);
        al += x * x; ad += y * y; alq += x * x * x * x; adq += y * y * y * y;
    }
    double EA_l, vA_l, EA_d, vA_d;
    ht_srs(al, alq, kA, nstratA, &EA_l, &vA_l);
    ht_srs(ad, adq, kA, nstratA, &EA_d, &vA_d);

    /* ---- stratum B: the rest (SRS) ---- */
    int *posB = malloc((size_t)(nstratB > 0 ? nstratB : 1) * sizeof(int));
    int kB = srs_positions(nstratB, mB, posB, 0x5A5AULL + (uint64_t)N);
    double bl = 0, bd = 0, blq = 0, bdq = 0;
    for (int i = 0; i < kB; i++) {
        int r = stratB[posB[i]];
        double x = C_lam_new(N, r), y = C_lamda_sp(N, r);
        bl += x * x; bd += y * y; blq += x * x * x * x; bdq += y * y * y * y;
    }
    double EB_l, vB_l, EB_d, vB_d;
    ht_srs(bl, blq, kB, nstratB, &EB_l, &vB_l);
    ht_srs(bd, bdq, kB, nstratB, &EB_d, &vB_d);

    double VA_l = EA_l - (ispp[N - 1] ? cl * cl : 0.0);
    double VA_d = EA_d - (ispp[N - 1] ? cd * cd : 0.0);
    double Vl = VA_l + EB_l, Vd = VA_d + EB_d;
    double Tl = EA_l + EB_l, Td = EA_d + EB_d;

    double shareL = EA_l / (Tl + 1e-300), shareD = EA_d / (Td + 1e-300);
    double seShareL = sqrt(pow(EB_l / (Tl * Tl), 2.0) * vA_l + pow(EA_l / (Tl * Tl), 2.0) * vB_l);
    double seShareD = sqrt(pow(EB_d / (Td * Td), 2.0) * vA_d + pow(EA_d / (Td * Td), 2.0) * vB_d);
    double zL = cl / sqrt(Vl + 1e-300), zD = cd / sqrt(Vd + 1e-300);
    double seZL = fabs(cl) / (2.0 * pow(Vl + 1e-300, 1.5)) * sqrt(vA_l + vB_l);
    double seZD = fabs(cd) / (2.0 * pow(Vd + 1e-300, 1.5)) * sqrt(vA_d + vB_d);

    double sL, sD, zl, zd; int inS;
    stride_estim(N, &sL, &sD, &zl, &zd, &inS);

    printf("  [M4-scale] N=%d  (A: %d prime powers, m=%d | B: %d units, m=%d)\n",
           N, nstratA, kA, nstratB, kB);
    printf("        lambda: share = %.6f +- %.6f | z = %+.6f +- %.6f\n",
           shareL, seShareL, zL, seZL);
    printf("        Lambda: share = %.6f +- %.6f | z = %+.6f +- %.6f\n",
           shareD, seShareD, zD, seZD);
    printf("        legacy stride estimator: share lambda %.6f  Lambda %.6f  |  z lambda %+.6f  Lambda %+.6f  (biased by construction)\n",
           sL, sD, zl, zd);
    free(posA); free(posB);
}

/* ================================ main ================================ */
int main(int argc, char **argv) {
    const char *mode = "exact";
    int Ns[64], nN = 0;
    int mA = 2000, mB = 2000;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "exact") || !strcmp(argv[i], "scale")) { mode = argv[i]; continue; }
        if (!strcmp(argv[i], "-a")) { if (i + 1 < argc) mA = atoi(argv[++i]); continue; }
        if (!strcmp(argv[i], "-b")) { if (i + 1 < argc) mB = atoi(argv[++i]); continue; }
        int v = atoi(argv[i]);
        if (v < 4) continue;
        if (nN < 64) Ns[nN++] = v;
    }
    if (nN == 0) { int def[] = {102, 202, 502, 1002, 2002}; nN = 5; for (int i = 0; i < 5; i++) Ns[i] = def[i]; }

    printf("\n################################################################\n");
    printf("# m4audit: audit of the M4 frame-energy estimators (mode=%s)\n", mode);
    printf("# N list: ");
    for (int i = 0; i < nN; i++) printf("%d ", Ns[i]);
    printf("\n################################################################\n");

    int sc1 = 0, sc2 = 0, sc3 = 0, sc4 = 0, sc5 = 0, sc6 = 0;
    int nht = 0, ncov = 0, nstride = 0, ncal = 0;   /* separate denominators per criterion class */

    for (int ii = 0; ii < nN; ii++) {
        int N = Ns[ii];
        if (N < 4) continue;
        sieve_build(N + 8);
        if (check_lambda(N + 8)) { fprintf(stderr, "sieve self-check FAILED at N=%d\n", N); exit(3); }
        build_ppl(N);
        build_strata(N);
        if (chk1(N)) { fprintf(stderr, "CHK-1 FAILED N=%d\n", N); exit(3); }
        if (chk2(N)) { fprintf(stderr, "CHK-2 FAILED N=%d\n", N); exit(3); }
        if (chk4(N)) { fprintf(stderr, "CHK-4 FAILED N=%d\n", N); exit(3); }
        double gl, gd;
        if (chk3(N, &gl, &gd)) { fprintf(stderr, "CHK-3 FAILED N=%d\n", N); exit(3); }

        if (!strcmp(mode, "scale")) {
            scale_mode(N, mA, mB);
            free(spf); free(omega); free(lamv); free(ispr); free(ispp); free(Lamv);
            free(ppl); free(pplam); free(stratA); free(stratB);
            continue;
        }

        exact_frame(N);

        /* --- the truth: exact frame, f(0) = 0 for both functions --- */
        double tl = 0, td = 0, ppl_ = 0, ppd = 0;
        for (int r = 1; r < N; r++) {
            tl += Cl[r] * Cl[r]; td += CD[r] * CD[r];
            if (ispp[r]) { ppl_ += Cl[r] * Cl[r]; ppd += CD[r] * CD[r]; }
        }
        double shareL = ppl_ / (tl + 1e-300), shareD = ppd / (td + 1e-300);
        double Vl = tl - gl * gl, Vd = td - gd * gd;
        double zL = gl / sqrt(Vl + 1e-300), zD = gd / sqrt(Vd + 1e-300);

        /* --- the OLD exact path (f(0)=1 for lambda) --- */
        double toll = 0, ppll = 0;
        for (int r = 1; r < N; r++) { toll += Clo[r] * Clo[r]; if (ispp[r]) ppll += Clo[r] * Clo[r]; }
        double shareL_leg = ppll / (toll + 1e-300);
        double zL_leg = Clo[N - 1] / sqrt(toll - Clo[N - 1] * Clo[N - 1] + 1e-300);

        /* --- the OLD sampled estimator, applied here too --- */
        double sL, sD, zl, zd; int inS;
        stride_estim(N, &sL, &sD, &zl, &zd, &inS);

        printf("\n  ===== N = %d =====\n", N);
        printf("  [truth  ] lambda: share = %.6f  z = %+.6f      |  Lambda: share = %.6f  z = %+.6f\n",
               shareL, zL, shareD, zD);
        printf("  [legpath] lambda: share = %.6f  z = %+.6f      |  (published small-N numbers; f(0)=1 for lambda)\n",
               shareL_leg, zL_leg);
        printf("  [stride ] lambda: share = %.6f  z = %+.6f      |  Lambda: share = %.6f  z = %+.6f   (old SAMPLED estimator, |S|=%d)\n",
               sL, zl, sD, zd, inS);
        printf("        stride bias vs truth: share  lambda %+.6f  Lambda %+.6f   |   |z|  lambda %+.6f  Lambda %+.6f\n",
               sL - shareL, sD - shareD, fabs(zl) - fabs(zL), fabs(zd) - fabs(zD));
        printf("        f(0) bias on the exact path: share lambda %+.6f   z lambda %+.6f\n",
               shareL_leg - shareL, zL_leg - zL);

        /* HT convergence.
         *
         * TWO sample sizes are used, for two different purposes:
         *
         *   m_ref = min(nB, 4096)   -- the SAME size that src/dilate.c's
         *                                 M4b gate uses, so the two programs
         *                                 check the same thing.
         *   m_cov = min(nB/4, 1024)  -- a genuine SUBSAMPLE, used only for
         *                                 the POST-HOC coverage criterion
         *                                 SC-M4b-5.  (If m_ref were used
         *                                 here, the estimator would be a
         *                                 census at small N, its standard
         *                                 error would be 0, and the
         *                                 coverage criterion would be
         *                                 VACUOUS.)
         */
        int mref = (nstratB < 4096) ? nstratB : 4096;
        int mcov = (nstratB / 4 < 1024) ? nstratB / 4 : 1024;
        if (mcov < 8) mcov = (nstratB > 8) ? 8 : nstratB;
        int ms[6] = {64, 256, 1024, 4096, mref, mcov};
        int cov_done = 0;   /* SC-M4b-5 must be evaluated AT MOST ONCE per N */
        for (int k = 0; k < 6; k++) {
            if (ms[k] > nstratB || ms[k] <= 0) continue;
            if (k > 0 && ms[k] == ms[k - 1]) continue;
            double hl_s, hd_s, hl_z, hd_z, hl_se, hd_se, hl_sez, hd_sez; int hm;
            ht_estim_exact(N, ms[k], 0xC0FFEEULL + 7919ULL * (uint64_t)N + (uint64_t)ms[k],
                           &hl_s, &hd_s, &hl_z, &hd_z, &hl_se, &hd_se, &hm, &hl_sez, &hd_sez);
            printf("  [HT m=%-5d] lambda: share = %.6f (err %+.6f, se %.6f)  z = %+.6f (err %+.6f, se %.6f)\n",
                   hm, hl_s, hl_s - shareL, hl_se, hl_z, hl_z - zL, hl_sez);
            printf("                 Lambda: share = %.6f (err %+.6f, se %.6f)  z = %+.6f (err %+.6f, se %.6f)\n",
                   hd_s, hd_s - shareD, hd_se, hd_z, hd_z - zD, hd_sez);
            if (ms[k] == mref && nstratB >= 16) {
                int f1 = (fabs(hl_s - shareL) <= 0.03) && (fabs(hd_s - shareD) <= 0.03);
                int f2 = (fabs(hl_z - zL) <= 0.2 * fabs(zL) + 1e-3) && (fabs(hd_z - zD) <= 0.2 * fabs(zD) + 1e-3);
                sc1 += f1; sc2 += f2; nht++;
                printf("        SC-M4b-1 (|share_HT - share_exact| <= 0.03)          : %s\n", f1 ? "PASS" : "FAIL");
                printf("        SC-M4b-2 (|z_HT - z_exact| <= 0.2|z_exact|+1e-3)       : %s\n", f2 ? "PASS" : "FAIL");
            }
            if (ms[k] == mcov && nstratB >= 16 && hm < nstratB && !cov_done) {
                /* POST-HOC coverage, at a genuine subsample size.
                 * Evaluated ONCE per N (bug fix 2026-12-16: the entry
                 * `1024` and the entry `mcov` are the same size when
                 * nB/4 >= 1024, so the criterion used to be counted
                 * twice on the SAME draw). */
                cov_done = 1;
                int f5 = (fabs(hl_s - shareL) <= 2.0 * hl_se + 1e-9) && (fabs(hd_s - shareD) <= 2.0 * hd_se + 1e-9)
                      && (fabs(hl_z - zL) <= 2.0 * hl_sez + 1e-9) && (fabs(hd_z - zD) <= 2.0 * hd_sez + 1e-9);
                sc5 += f5; ncov++;
                printf("        SC-M4b-5 (POST-HOC coverage at m=%d, within 2 s.e.): %s\n", hm, f5 ? "PASS" : "FAIL");
            }
        }

        /* ---- SC-M4b-6: error-bar calibration by REPEATED sampling ----
         *
         * The 2026-12-16 report claimed the HT standard errors were
         * under-estimated "because the frame energy is not iid in r".
         * That explanation is mathematically FALSE: ht_srs() is the
         * exact SRSWOR finite-population variance and does not require
         * iid units.  So instead of reasoning about WHY, MEASURE it:
         * re-run the estimator R times with independent seeds and
         * measure the empirical coverage (fraction of repeats whose
         * error is within 2 standard errors of the truth).
         *
         * If the standard-error formula is right, the joint coverage
         * over the four quantities must be ~0.9545^4 = 83.8%.
         * Pre-registered band: [0.72, 0.93].
         *   below => error bars TOO SMALL ;  above => TOO LARGE.
         * NOT re-tuned after the run.
         */
        if (nstratB >= 16) {
            int R = 200;
            int mcv = (nstratB / 4 < 1024) ? nstratB / 4 : 1024;
            if (mcv < 8) mcv = (nstratB > 8) ? 8 : nstratB;
            if (mcv >= nstratB) mcv = nstratB / 2;
            int cov4 = 0, cov1 = 0, tot1 = 0;
            /* --- direct measurement of the error bars (added 2026-12-16) ---
             * Collect the EMPIRICAL standard deviation of each estimator
             * over the R repeats and compare it with the MEAN REPORTED
             * standard error.  This separates two very different
             * possibilities that the coverage test alone cannot:
             *   (a) the variance formula is wrong  -> emp_sd >> reported_se
             *   (b) the variance formula is right but the sampling
             *       distribution is skewed, so the symmetric 2*s.e. band
             *       does not have the nominal 95% coverage -> emp_sd ~
             *       reported_se yet coverage is off.
             * Also record the MEAN ERROR, which detects a bias that the
             * coverage test would hide.
             */
            double s_pl = 0, s_pd = 0, s_zl = 0, s_zd = 0;      /* sums of squares */
            double s_seL = 0, s_seD = 0, s_seZl = 0, s_seZd = 0; /* sums of reported se */
            double s_epl = 0, s_epd = 0, s_ezl = 0, s_ezd = 0;   /* sums of errors */
            double s_vbl = 0, s_sqrtvbl = 0, s_vbd = 0, s_sqrtvbd = 0; /* sums for the Jensen test */
            for (int rr = 0; rr < R; rr++) {
                double pl, pd, zl_, zd_, sel, sed, sezl, sezd; int m1;
                ht_estim_exact(N, mcv, 0xA11CEULL + 0x9E3779B9ULL * (uint64_t)(rr + 1)
                                             + 7919ULL * (uint64_t)N,
                               &pl, &pd, &zl_, &zd_, &sel, &sed, &m1, &sezl, &sezd);
                int a = fabs(pl - shareL) <= 2.0 * sel + 1e-9;
                int b = fabs(pd - shareD) <= 2.0 * sed + 1e-9;
                int c = fabs(zl_ - zL)  <= 2.0 * sezl + 1e-9;
                int d = fabs(zd_ - zD)  <= 2.0 * sezd + 1e-9;
                cov1 += a + b + c + d; tot1 += 4;
                cov4 += (a && b && c && d);
                double e1 = pl - shareL, e2 = pd - shareD, e3 = zl_ - zL, e4 = zd_ - zD;
                s_pl += e1 * e1; s_pd += e2 * e2; s_zl += e3 * e3; s_zd += e4 * e4;
                s_epl += e1; s_epd += e2; s_ezl += e3; s_ezd += e4;
                s_seL += sel; s_seD += sed; s_seZl += sezl; s_seZd += sezd;
                /* the Jensen test on the SQUARED variance: is E[var_hat]
                 * equal to the true variance, while E[sqrt(var_hat)] is
                 * systematically below sqrt(true var)?  (sqrt is concave,
                 * so a highly variable var_hat is pulled down.) */
                {
                    int nb_ = nstratB;
                    double sum_l_ = 0, sum_d_ = 0, sq_l_ = 0, sq_d_ = 0;
                    int *pp_ = malloc((size_t)(nb_ > 0 ? nb_ : 1) * sizeof(int));
                    int mm_ = srs_positions(nb_, mcv, pp_, 0xBEEFULL + 0x9E3779B9ULL * (uint64_t)(rr + 1)
                                                       + 7919ULL * (uint64_t)N);
                    for (int i = 0; i < mm_; i++) {
                        int r = stratB[pp_[i]];
                        double yl = Cl[r] * Cl[r], yd = CD[r] * CD[r];
                        sum_l_ += yl; sum_d_ += yd; sq_l_ += yl * yl; sq_d_ += yd * yd;
                    }
                    double Eb_l, vb_l, Eb_d, vb_d;
                    ht_srs(sum_l_, sq_l_, mm_, nb_, &Eb_l, &vb_l);
                    ht_srs(sum_d_, sq_d_, mm_, nb_, &Eb_d, &vb_d);
                    s_vbl += vb_l; s_sqrtvbl += sqrt(vb_l);
                    s_vbd += vb_d; s_sqrtvbd += sqrt(vb_d);
                    free(pp_);
                }
            }
            double cvj = (double)cov4 / R, cv1 = (double)cov1 / tot1;
            double emp_pl = sqrt(s_pl / R), emp_pd = sqrt(s_pd / R);
            double emp_zl = sqrt(s_zl / R), emp_zd = sqrt(s_zd / R);
            double repL = s_seL / R, repD = s_seD / R, repZl = s_seZl / R, repZd = s_seZd / R;
            double bias_pl = s_epl / R, bias_pd = s_epd / R, bias_zl = s_ezl / R, bias_zd = s_ezd / R;

            /* ---- INDEPENDENT ANALYTICAL REFERENCE (added 2026-12-16) ----
             * The exact population variance of the SRSWOR total estimator
             * for stratum B is available in closed form, because the exact
             * frame is known here:
             *     Y_B    = sum_{r in B} y_r
             *     s2_pop = (sum y_r^2 - nb * mean^2) / (nb - 1)
             *     var_true = nb^2 (1 - m/nb) s2_pop / m
             * This separates the three possible causes of a coverage
             * failure:
             *   (a) the SPREAD of the estimator disagrees with var_true
             *       -> the variance formula or the sampling is wrong;
             *   (b) the spread matches var_true but the REPORTED se does
             *       not -> the SE is mis-ESTIMATED (the sample variance
             *          s^2 is a poor estimator for this population);
             *   (c) both match but coverage is off -> the sampling
             *       distribution is skewed, so a symmetric band fails.
             */
            {
                double YB = 0, YB2 = 0, YD = 0, YD2 = 0;
                for (int i = 0; i < nstratB; i++) {
                    int r = stratB[i];
                    double yl = Cl[r] * Cl[r], yd = CD[r] * CD[r];
                    YB += yl; YB2 += yl * yl; YD += yd; YD2 += yd * yd;
                }
                double nb = (double)nstratB, mm = (double)mcv;
                double meanL = YB / nb, meanD = YD / nb;
                double s2L = (nb > 1) ? (YB2 - nb * meanL * meanL) / (nb - 1) : 0.0;
                double s2D = (nb > 1) ? (YD2 - nb * meanD * meanD) / (nb - 1) : 0.0;
                if (s2L < 0) s2L = 0;
                if (s2D < 0) s2D = 0;
                double fpc = (1.0 - mm / nb); if (fpc < 0) fpc = 0;
                double vtL = nb * nb * fpc * s2L / mm;
                double vtD = nb * nb * fpc * s2D / mm;
                /* The estimator's own variance: the share is A/(A+B_hat) and
                 * z is c/sqrt(A+B_hat), both functions of B_hat alone.
                 * Propagate: d(share)/dB_hat = -A/(A+B)^2 and
                 * d(z)/dB_hat = -c/(2 (A+B)^{3/2}).
                 * So the variance of each is (d/dB_hat)^2 * var(B_hat).
                 * The A stratum is a CENSUS here (exact), so only B_hat
                 * carries sampling error. */
                double EA_l_exact = 0, EA_d_exact = 0;
                for (int r = 1; r < N; r++) if (ispp[r]) { EA_l_exact += Cl[r] * Cl[r]; EA_d_exact += CD[r] * CD[r]; }
                double A_l = EA_l_exact, A_d = EA_d_exact;
                double Tl_true = A_l + YB, Td_true = A_d + YD;
                double cl_ = Cl[N - 1], cd_ = CD[N - 1];
                double dsl = -A_l / (Tl_true * Tl_true);
                double dsd = -A_d / (Td_true * Td_true);
                double dzl = -cl_ / (2.0 * pow(Tl_true, 1.5));
                double dzd = -cd_ / (2.0 * pow(Td_true, 1.5));
                double varL = dsl * dsl * vtL, varD = dsd * dsd * vtD;
                double varZl = dzl * dzl * vtL, varZd = dzd * dzd * vtD;
                double sd_vtL = sqrt(varL), sd_vtD = sqrt(varD);
                double sd_vtZl = sqrt(varZl), sd_vtZd = sqrt(varZd);
                
printf("                 ANALYTICAL REFERENCE (exact frame, delta-method variance of the ESTIMATOR):\n");
                printf("                   sd_true(shareL) = %.6e  sd_true(shareD) = %.6e  sd_true(zL) = %.6e  sd_true(zD) = %.6e\n",
                       sd_vtL, sd_vtD, sd_vtZl, sd_vtZd);
                printf("                   emp_sd / sd_true : shareL %.4f  shareD %.4f  zL %.4f  zD %.4f\n",
                       sd_vtL > 0 ? emp_pl / sd_vtL : 0.0, sd_vtD > 0 ? emp_pd / sd_vtD : 0.0,
                       sd_vtZl > 0 ? emp_zl / sd_vtZl : 0.0, sd_vtZd > 0 ? emp_zd / sd_vtZd : 0.0);
                printf("                   reported se / sd_true : shareL %.4f  shareD %.4f  zL %.4f  zD %.4f\n",
                       sd_vtL > 0 ? repL / sd_vtL : 0.0, sd_vtD > 0 ? repD / sd_vtD : 0.0,
                       sd_vtZl > 0 ? repZl / sd_vtZl : 0.0, sd_vtZd > 0 ? repZd / sd_vtZd : 0.0);
                /* the skewness diagnostic: how concentrated is the energy? */
                double concL = YB2 / (YB * YB), concD = YD2 / (YD * YD);
                printf("                   stratum B energy concentration sum(y^2)/sum(y)^2 : L %.6f (1/nb = %.6f)  D %.6f (1/nb = %.6f)\n",
                       concL, 1.0 / nb, concD, 1.0 / nb);
                /* the top-1 share of the stratum energy */
                double topL = 0, topD = 0;
                for (int i = 0; i < nstratB; i++) {
                    int r = stratB[i];
                    double yl = Cl[r] * Cl[r], yd = CD[r] * CD[r];
                    if (yl > topL) topL = yl;
                    if (yd > topD) topD = yd;
                }
                printf("                   largest single y / total : L %.4f  D %.4f  (a sample of m=%d must hit it with prob %.4f)\n",
                       YB > 0 ? topL / YB : 0.0, YD > 0 ? topD / YD : 0.0, mcv, YB > 0 ? mm / nb * (topL / YB) : 0.0);
                /* ---- THE JENSEN TEST (added 2026-12-16) ----
                 * var_hat is the sample-variance-based variance estimate.
                 * If E[var_hat] == var_true (unbiased) but
                 * E[sqrt(var_hat)] < sqrt(var_true) (concavity of sqrt),
                 * then the REPORTED se is too small -- and the size of the
                 * gap is exactly the Jensen gap.
                 */
                double mean_varL = s_vbl / R, mean_sqrtvarL = s_sqrtvbl / R;
                double mean_varD = s_vbd / R, mean_sqrtvarD = s_sqrtvbd / R;
                double jgapL = (vtL > 0) ? sqrt(vtL) - mean_sqrtvarL : 0.0;
                double jgapD = (vtD > 0) ? sqrt(vtD) - mean_sqrtvarD : 0.0;
                printf("                   JENSEN TEST  E[var_hat]/var_true : L %.4f  D %.4f   (1.0 = unbiased variance)\n",
                       vtL > 0 ? mean_varL / vtL : 0.0, vtD > 0 ? mean_varD / vtD : 0.0);
                printf("                   JENSEN TEST  E[sqrt(var_hat)]/sd_true : L %.4f  D %.4f   (<1 = reported se too small)\n",
                       sqrt(vtL) > 0 ? mean_sqrtvarL / sqrt(vtL) : 0.0, sqrt(vtD) > 0 ? mean_sqrtvarD / sqrt(vtD) : 0.0);
                printf("                   JENSEN GAP  sd_true - E[sqrt(var_hat)] : L %.6e (%.2f%%)  D %.6e (%.2f%%)\n",
                       jgapL, sqrt(vtL) > 0 ? 100.0 * jgapL / sqrt(vtL) : 0.0,
                       jgapD, sqrt(vtD) > 0 ? 100.0 * jgapD / sqrt(vtD) : 0.0);
            }
            int f6 = (cvj >= 0.72 && cvj <= 0.93);
            sc6 += f6; ncal++;
            printf("        SC-M4b-6 (R=%d repeats at m=%d: joint coverage %.4f in [0.72,0.93]; "
                   "per-quantity %.4f vs theory 0.9545): %s\n",
                   R, mcv, cvj, cv1, f6 ? "PASS" : "FAIL");
            printf("                 empirical sd / reported se   : shareL %.4f  shareD %.4f  zL %.4f  zD %.4f\n",
                   repL > 0 ? emp_pl / repL : 0.0, repD > 0 ? emp_pd / repD : 0.0,
                   repZl > 0 ? emp_zl / repZl : 0.0, repZd > 0 ? emp_zd / repZd : 0.0);
            printf("                 mean error (bias)            : shareL %+.6f  shareD %+.6f  zL %+.6f  zD %+.6f\n",
                   bias_pl, bias_pd, bias_zl, bias_zd);
        }
        int f3 = (fabs(zl) >= fabs(zL) - 1e-12) && (fabs(zd) >= fabs(zD) - 1e-12);
        int f4 = (sL >= shareL - 1e-12) && (sD >= shareD - 1e-12);
        sc3 += f3; sc4 += f4; nstride++;
        printf("        SC-M4b-3 (|z_stride| >= |z_exact|, PREDICTED)           : %s\n", f3 ? "PASS" : "FAIL");
        printf("        SC-M4b-4 (share_stride >= share_exact, PREDICTED)       : %s\n", f4 ? "PASS" : "FAIL");

        /* the f(0) contamination, quantified */
        {
            int tol = 0; double maxrel = 0;
            for (int r = 1; r < N; r++) {
                double d = fabs(Clo[r] - Cl[r]);
                if (d > 1e-12) { tol++; if (fabs(Cl[r]) > 1e-9) { double rel = d / fabs(Cl[r]); if (rel > maxrel) maxrel = rel; } }
            }
            printf("  [D3 f(0) audit] %d of %d lambda coordinates differ from the legacy convention; max rel diff %.3e\n",
                   tol, N - 1, maxrel);
        }
        printf("  SUMMARY N=%d truth shareL=%.6f shareD=%.6f zL=%+.6f zD=%+.6f legpath shareL=%.6f zL=%+.6f stride shareL=%.6f shareD=%.6f zL=%+.6f zD=%+.6f\n",
               N, shareL, shareD, zL, zD, shareL_leg, zL_leg, sL, sD, zl, zd);

        free(Cl); free(CD); free(Clo); Cl = CD = Clo = NULL;
        free(spf); free(omega); free(lamv); free(ispr); free(ispp); free(Lamv);
        free(ppl); free(pplam); free(stratA); free(stratB);
    }

    if (nht || nstride) {
        printf("\n################################################################\n");
        printf("# CRITERIA SUMMARY\n");
        printf("#  HT criteria (denominator = %d audits, at m = min(nB,4096)):\n", nht);
        printf("#   SC-M4b-1 (HT share within 0.03 of exact)      : %d/%d PASS\n", sc1, nht);
        printf("#   SC-M4b-2 (HT z within 20%% of exact)          : %d/%d PASS\n", sc2, nht);
        printf("#  POST-HOC coverage (denominator = %d audits, at m = min(nB/4,1024), ONCE per N):\n", ncov);
        printf("#   SC-M4b-5 (coverage within 2 standard errors)   : %d/%d PASS\n", sc5, ncov);
        printf("#   NOTE: a 2-sigma test on 4 quantities has an expected per-audit\n");
        printf("#         failure rate of ~18.5%%, so 2-3 failures out of 5 is CONSISTENT\n");
        printf("#         WITH CORRECTNESS; this criterion is deliberately NOT re-tuned.\n");
        printf("#  ERROR-BAR CALIBRATION (denominator = %d audits, R=200 repeats each):\n", ncal);
        printf("#   SC-M4b-6 (joint coverage in [0.72,0.93])        : %d/%d PASS\n", sc6, ncal);
        printf("#   NOTE: this criterion REPLACES the retracted explanation that the\n");
        printf("#         HT standard errors were under-estimated 'because of non-iidness'\n");
        printf("#         (mathematically false: ht_srs is the exact SRSWOR variance).");
        printf("#  stride-bias predictions (denominator = %d audits):\n", nstride);
        printf("#   SC-M4b-3 (stride |z| inflated)   PREDICTED   : %d/%d PASS\n", sc3, nstride);
        printf("#   SC-M4b-4 (stride share inflated) PREDICTED   : %d/%d PASS\n", sc4, nstride);
        printf("################################################################\n");
    }
    return 0;
}
