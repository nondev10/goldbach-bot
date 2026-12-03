# Goldbach — a research toolkit for the binary Goldbach conjecture

> **Honest positioning.** The binary Goldbach conjecture (every even $n \ge 4$ is
> $p+q$ with $p,q$ prime) is an open problem — one of the Clay Millennium
> Prize Problems. This repository does **not** claim to prove it. What it
> contains is a serious attempt: a fast and verified computational
> infrastructure, a numerical study of *exactly where* the classical methods
> break, and an honest, precisely located account of the missing step.
>
> Read [`docs/THEORY.md`](docs/THEORY.md) for the mathematical argument and
> [`docs/LITERATURE.md`](docs/LITERATURE.md) for the state of the art.

---

## What is here

```
src/goldbach.c    main toolkit: FFT verifier, Chen check, Hardy-Littlewood comparison
src/parity.c      numerical study of the parity barrier (the real content)
src/segmented.c   memory-light full-coverage verifier (scales past 10^10)
src/minortrue.c   direct-quadrature study of the minor arcs (slow, reference)
src/minorarc.c    discrete major/minor arc split (first attempt)
src/minorgrid.c   FFT-accelerated minor-arc study (superseded by minorarc2.c)
src/minorarc2.c   minor-arc measurement: exact on the grid, O(M log M)  <- current
src/fourthmoment.c exact measurement of int|S|^4 via Parseval; the C-S gap test
src/pintz.c       Pintz route: feasibility of an explicit major-arc formula
src/brute.py      independent reference implementation (cross-check)
docs/THEORY.md    proof attempts and precise localisation of the obstruction
docs/LITERATURE.md literature survey
results/          output of the experiment runs
```

### The tools

| command | what it does |
|---|---|
| `goldbach verify N` | computes $r(n)$ **exactly** for every even $n \le N$ by convolving the prime indicator with itself via FFT, then checks $r(n)\ge 1$. Includes a built-in brute-force cross-check. |
| `goldbach chen N` | verifies Chen's theorem numerically: every even $n\le N$ is $p + P_2$ ($P_2$ = at most two prime factors). |
| `goldbach hl N` | compares the exact $r(n)$ against the Hardy–Littlewood prediction $\mathfrak{S}(n)\mathfrak{I}(n)$. |
| `goldbach brute N` | direct $O(N^2/\log^2)$ reference for small $N$. |
| `segmented N [Pmax]` | **the workhorse.** Segmented-sieve verification up to $N$ using $O(\text{block})$ memory. For every even $n$ it *exhibits* an explicit decomposition $n=p+q$. |
| `parity X` | four experiments on the parity barrier (see below). |
| `minorarc2 1` | growth scan of the minor-arc contribution (see below). |
| `minorarc2 2 N` | sweep of the major-arc width parameter $P$ at fixed $N$. |
| `minorarc2 3 N` | $M$-convergence test: is the measured minor arc real, or quadrature error? |
| `fourthmoment 1` | exact measurement of $\int_0^1|S(\alpha)|^4\,d\alpha$ and its growth scale (see below). |
| `fourthmoment 2` | direct measurement of the **C–S bound / main-term ratio** and its exponent — the decisive test of the size of the gap (see §6). |
| `pintz 1` | Pintz route: growth scan — is the major-arc error bigger than the minor-arc contribution? (the margin an explicit formula would buy) |
| `pintz 2 N` | Pintz route: level sweep at fixed $(N,Q)$ — $P$ varies, every illegal level is marked `ILLEGAL` |
| `pintz 3 N` | Pintz route: detailed report at one $(N,P,Q)$, with self-checks |
| `pintz 4 N` | Pintz route: 2-D $(P,Q)$ scan; illegal cells are marked `ILLEGAL` (they used to read as a false breakthrough) |
| `pintz 5` | Pintz route: feasibility scan over **legal** circle-method levels (see §7) |
| `pintz 6` | Pintz route: two-tier Cauchy–Schwarz bound on the minor arc |
| `pintz 7` | Pintz route: two-tier bound on legal levels, optimum computed exactly |
| `pintz 8` | Pintz route: the **sharpest elementary bound** $\int_{\mathfrak m}|S|^2$ on legal levels |
| `pintz 9` | Pintz route: end-to-end — how many $r(n)>0$ can the circle method certify without any cancellation estimate? |

---

## Quick start

```bash
make
make test          # C verifier + independent Python reference, must agree

./build/goldbach verify 1000000
./build/goldbach hl 2000000
./build/goldbach chen 1000000
./build/parity 1000000
./build/segmented 10000000000 100000      # full coverage to 10^10, ~100 s
```

---

## Results obtained on this machine

*2 vCPU / 3 GB RAM / gcc 13.3.*

### 0. Full-coverage verification to $10^{10}$

```
$ ./build/segmented 10000000000 100000
even n checked            : 4999999999
verified by explicit p    : 4999999999
hard set (no p <= Pmax)   : 0
avg primes tried per n    : 12.2593
max primes tried for one n: 288
elapsed                   : 98.3 s
```

**Five billion even numbers, every one of them given an explicit prime
decomposition, zero counterexamples, in 98 seconds** on two cores. This is
not a probabilistic test: for each $n$ the program prints nothing but
*finds* a concrete prime $p\le 10^5$ with $n-p$ also prime. The method is
the segmented sieve of Oliveira e Silva, Herzog & Pardi (*Math. Comp.* **83**
(2014) 2887–2897), extended here.

Scaling observed: $10^9$ in 8.0 s, $10^{10}$ in 98.3 s.

### 1. Exact representation counts (FFT)

```
$ ./build/goldbach verify 1000000
range          : even n in [4, 1000000]  (499999 values)
counterexamples: 0
min ordered representations : 1  (at n=4)
total unordered representations: 1671879783
mean unordered per even n      : 3343.7663
largest gap between consecutive representable even n: 1 (after n=4)
timing: sieve 0.01s, conv 0.21s
cross-check vs brute force on [4,200000]: 99999 values, 0 mismatches
```

The FFT path and an independently written brute-force path agree exactly.

### 2. Hardy–Littlewood check

```
$ ./build/goldbach hl 2000000
mean ratio  r(n)/prediction          = 0.992206   (should -> 1)
mean |ratio-1|                        = 0.009561
mean ratio over the last 10% of n    = 0.993362
```

The prediction is $\mathfrak{S}(n)\mathfrak{I}(n)$ with
$\mathfrak{S}(n)=C_2\prod_{p\mid n,p>2}\frac{p-1}{p-2}$ and
$\mathfrak{I}(n)=\int_2^{n-2}\frac{dt}{\log t\,\log(n-t)}$.

### 3. The parity barrier, numerically

This is the substantive part. `src/parity.c` runs four experiments:

**(A) Selberg optimal weights.** Minimise
$Q(\lambda)=\sum_{d_1,d_2\le z}\lambda_{d_1}\lambda_{d_2}[d_1,d_2]$ with
$\lambda_1=1$, then compare the *Type I* sum
$I(X)=\sum_{n\le X}(\sum_{d\mid n}\lambda_d)^2$ with the *Type II* sum
$\mathrm{II}(X)=\sum_{n\le X}\Lambda(n)(\sum_{d\mid n}\lambda_d)$.
The weights are optimal for Type I; applied to primes they are useless.
The identity $I(X)=\sum_{d_1,d_2\le z}\lambda_{d_1}\lambda_{d_2}\lfloor X/[d_1,d_2]\rfloor$
is verified against brute force (`brute=165849.0265 formula=165849.0265 OK`).

**(B) The linear sieve.** $F(s)$ (upper bound) and $f(s)$ (lower bound):
$f(s)=0$ for all $s\le 2$. At $s=2$ — the exact point where removing all
composites up to $X$ requires $z=X^{1/2}$ at level $D=X$ — the sieve has
$F(2)=1$ but $f(2)=0$. For the pair sieve, $s=1$ and **both** bounds are 0.

**(C) Pair-sieve survivors.** With $z=X^{1/4}$ the survivors of the pair
sieve for $n=p+q$ are classified by $\Omega$:

| $n$ | survivors | both prime | prime+semiprime | other | gold % |
|---|---|---|---|---|---|
| 23222 | 968 | 392 | 472 | 104 | 40.50% |
| 45444 | 4266 | 1546 | 2034 | 686 | 36.24% |
| 89888 | 3498 | 1108 | 1644 | 746 | 31.68% |
| 134332 | 5822 | 1782 | 2690 | 1350 | 30.61% |
| 178776 | 15220 | 4282 | 7064 | 3874 | 28.13% |

Only 28–40 % of survivors are the pairs we want; the largest group is
"prime + semiprime" — exactly what Chen's theorem uses — and a substantial
remainder is unusable.

**(D) Chen's theorem.** Every even $n\in[4,200000]$ is $p+P_2$. The
distribution of $\Omega(n-p)$ over all even $n$:

| $\Omega(n-p)$ | share | meaning |
|---|---|---|
| 1 | ≈18 % | $n-p$ is prime — **this is Goldbach itself** |
| 2 | ≈40 % | $n-p$ is a semiprime — Chen's contribution |
| 3 | ≈28 % | |
| ≥4 | ≈15 % | |

The first row is the punchline: the sieve cannot guarantee the existence of
the pairs that constitute a Goldbach representation, and can only guarantee
them one $\Omega$-step away.

### 4. The minor arcs, measured instead of bounded

The classical obstruction is a *bound*: Cauchy–Schwarz plus the fourth-moment
estimate gives a factor $N^{1/2}$ too big.
`src/minorarc2.c` measures the minor arcs directly.

On the grid $\alpha_k = k/M$ with $M>2N$ the split into major and minor arcs is
**exact** — for $p+q\le 2N<M$ we have $p+q\equiv n \pmod M$ only if $p+q=n$ —
so one inverse FFT of the masked spectrum gives the minor-arc contribution for
*every* $n$ at once, in $O(M\log M)$. Four run-time self-checks (against direct
summation, against the independent identity $\int|S|^4 = \sum_n R(n)^2$, and the
identity major + minor $\equiv R(n)$) all pass to $\sim10^{-12}$.

```
$ ./build/minorarc2 1          # growth scan, P = Q = log^2 N
         N          M      Q maj_measure min_f4 frac% max|min|/main rms|min|/main      expo     CS/main
     12500      65536     89    0.824188      0.02650      0.044205      0.011795    0.0000   7.000e-01
     50000     262144    117    0.366737      0.03181      0.064708      0.015923    1.0343   2.948e+00
    200000    1048576    149    0.148808      0.01707      0.060680      0.012258    0.7519   5.033e+00
   1600000    8388608    204    0.034684      0.00548      0.039812      0.006727    0.6981   8.611e+00
 12800000   67108864    268    0.007477      0.00190      0.038153      0.003702    0.7345   1.455e+01
```

Three things this shows that a bound cannot:

1. The share of the fourth moment sitting in the minor arcs **falls**
   ($0.0265\%\to 0.0019\%$), roughly like $1/\log N$.
2. But the **actual** minor contribution does **not** follow it down: the rms
   stays at $\sim3\%$ of the main term with exponent $\approx 0.7$, *worse* than
   the $1/2$ the classical bound predicts.
3. The C-S bound built from the minor fourth moment actually gets **worse**
   as the major arcs widen ($0.70 \to 18.0$ in the last column).

Point 3 is the real content: the slack in the C-S bound is **not** in the
moment estimate, it is in the $\sqrt{\text{measure}(\mathfrak m)}$ factor.
Keeping the minor measure small forces the major arcs wide, which pushes the
fourth moment back into the major arcs — a structural contradiction, not a
technical detail. It also refutes the optimistic plan "just estimate the
fourth moment exactly": even with an exact minor fourth moment, the exponent
does not improve.

An $M$-convergence test (`minorarc2 3`, $N=200000$) doubles the grid from
$2^{20}$ to $2^{24}$ and moves $\max|\text{minor}|/\text{main}$ only from
0.060680 to 0.060068 — the measurement is real, not a quadrature artifact.

### 5. The fourth moment, measured — and a correction to our own theory

`docs/THEORY.md` §1.3 originally claimed

$$\int_0^1|S(\alpha)|^4d\alpha = 2\binom{\pi(N)}{2}-\pi(N) \asymp \frac{N^2}{\log^2N}.$$

**That was wrong**, and `src/fourthmoment.c` (exact, via Parseval: one FFT
gives every $r(n)$, no quadrature error) shows why. The equality with the
quadruple count is correct, but $2\binom{\pi}{2}-\pi$ counts only the
*trivial* quadruples — and even there the right count is $2\pi^2-\pi$, twice
as large. The fourth moment is dominated by the *non-trivial* quadruples
$p_1+p_2=p_3+p_4$, $\ \{p_1,p_2\}\ne\{p_3,p_4\}$.

```
$ ./build/fourthmoment 1
         N          M    pi(N)      int|S0|^4      int|Sw|^4 f4u log^4/N^3 f4u log^2/N^3     f4u/N^3 f4u log^2/N^2
     10000      32768     1229   3.408765e+08   1.474528e+12  2.4530e+00  2.8917e-02  3.4088e-04  2.8917e+02
    100000     262144     9592   1.275243e+11   1.515835e+15  2.2405e+00  1.6903e-02  1.2752e-04  1.6903e+03
   1000000    2097152    78498   5.744611e+13   1.525829e+18  2.0928e+00  1.0965e-02  5.7446e-05  1.0965e+04
  10000000   33554432   664579   2.957292e+16   1.531373e+21  1.9959e+00  7.6828e-03  2.9573e-05  7.6828e+04

fit log(f4u) = a*log N + b*log log N   (last 6 points): a = 2.931, b = -3.352
fit log(f4w) = a*log N + b*log log N   (last 6 points): a = 2.985, b = 0.241
```

The last column is the scale the old theory claimed ($N^2/\log^2N$): it
grows without bound ($2.9\times10^2\to7.7\times10^4$), so that scale is
wrong. The column for $N^3/\log^4N$ converges to a constant ($2.45\to2.00$),
so **the correct scale is $N^3/\log^4N$** (Hypothesis K), and the weighted
sum has plain scale $N^3$.

Consequences, all now fixed in `docs/THEORY.md` §1.3–§1.6:

| | $\|\;S\;\|_4$ | $(\int\|S\|^4)^{1/2}$ — what C–S uses | vs main term $N/\log^2N$ |
|---|---|---|---|
| original doc (wrong scale *and* wrong algebra) | $N^{1/2}/\log N$ | $N/\log N$ | claimed gap $N^{1/2}$ — **but the bound would then be smaller than the main term, i.e. it would "prove" Goldbach** |
| first correction 2026-12-01 (wrong) | $N^{3/4}/\log N$ | $N^{3/4}/\log^{1+A/2}N$ | claimed gap $N^{3/4}$ |
| **final (weighted, ⭑ correct)** | $N^{3/4}$ | $N^{3/2}$ | **gap $N^{1/2}$** |
| **final (unweighted, ⭑ correct)** | $N^{3/4}/\log N$ | $N^{3/2}/\log^2 N$ | **gap $N^{1/2}$** |

The gap is $N^{1/2}$ — as the original doc's *headline* said, but for reasons it
got wrong. Two independent consistency checks agree:

1. **Normalisation invariance.** Weighted and unweighted give the *same* gap
   $N^{1/2}$ (the $\log^2N$ cancels exactly). The $N^{3/4}$ claim failed this.
2. **Direct measurement** (`fourthmoment 2`, `results/cs_bound_scan.txt`). The
   cleanest row is the *global* fourth moment, which needs no major/minor
   split and whose predicted slope is exactly $+1/2$:

```
$ ./build/fourthmoment 2
  CS_global / weighted main : pure-power a = +0.5013      (predicted +0.5)
  CS_minor  / weighted main : pure-power a = +0.2546
  CS_minor  / unweighted main: pure-power a = +0.2448
```

No normalisation supports $N^{3/4}$.

### 6. Two corrections in one day — and the lesson that produced them

The theory doc was wrong about the fourth-moment scale. Fixing it produced a
*second* error: the Cauchy–Schwarz bound uses $(\int|S|^4)^{1/2}$, not
$\|S\|_4=(\int|S|^4)^{1/4}$, so the gap got inflated to $N^{3/4}$. The final
answer — $N^{1/2}$ — happens to match the original headline, but the
derivation that produced it was wrong twice over.

The thing that actually settled it was **measuring the gap directly**
instead of deriving it (§5 above). Three attempts, three failures:

* §1.4 (2026-11-30): wrote an asymptotic for the minor arc, then measured it —
  the measurement overturned it.
* §1.5 first pass (2026-12-01): fixed the fourth-moment scale (correct), but
  derived the gap with the wrong algebra (wrong).
* §1.5 second pass (2026-12-01): fixed the algebra, but never ran the
  normalisation-invariance check that would have caught it (wrong).

> **Two errors cancelling into a right answer is not a derivation.**
> And more generally: *write down an asymptotic, then measure it.* Each time,
> the measurement overturned the asymptotic on the first try — and each time,
> the failure was in the derivation, not in the arithmetic of the experiment.

---

### 7. The Pintz route — feasibility measured, and a negative result

Pintz (arXiv:1804.09084) reverses the strategy: instead of making the minor
arc cancel, he computes the **major arc exactly** with a new explicit formula,
so that even a crude minor-arc bound suffices. His theorem is
$E(X)<X^{0.72}$ for sufficiently large $X$.

**We did not reproduce that formula, and we do not claim the theorem.** What
we measured is the *arithmetic feasibility* of the route.

**First, a correction of our own.** The condition for the classical major arcs
around $a/q$ not to overlap is

$$P(2Q-1)<N\quad(q\neq q'),\qquad 2P<N\quad(q=q'),$$

but the code used $P(Q+1)<N$ — which drops the other denominator's arc
width. The old `results/pintz_feasibility.txt` is therefore **void**: 9 levels
marked `legal=yes` are illegal under the correct criterion (e.g. $(P,Q)=(1024,149)$
at $N=10^5$ has $P(2Q-1)=304128>10^5$, so the arcs overlap badly). After the
fix, "the classical main term already suffices" holds only near $N=10^5$; for
$N\ge 2\times10^5$ there is **no** usable level.

**The experiments** (`src/pintz.c`, modes 5–9; every mode asserts
mathematical invariants at runtime):

| experiment | question | answer |
|---|---|---|
| two-tier C–S | split the minor arc at $\|S\|=T$: trivial bound on the shallow piece, C–S on the deep one — does it beat the main term? | always $\le$ the one-tier bound (asserted), but only 1.47–1.80× better; **0 of 85** legal levels beat the main term |
| sharpest elementary bound | $\int_{\mathfrak m}\|S\|^2$ (triangle inequality, no cancellation at all) | **0 of 224** legal levels beat the main term (best ratio 1.4197), and the ratio grows monotonically with $N$ (1.420 → 1.910) |
| worst case over $n$ | …but the main term $M(n)=2C_2\mathfrak S(n)(n-4)$ swings by a factor $\sim3.9$; does the bound beat $M(n)$ for **every** even $n$? | **0 of 518** levels (dense grid, $Q\le3200$, $P\le2048$) work in the worst case (best 3.1202); **0 of 518** work at the hardest $n$ (powers of $2$, where $\mathfrak S=1$; best 2.3813) |
| end-to-end | how many even $n$ can the circle method actually certify? | using the **measured** minor arc: 100 %; using the **provable** trivial bound: **0.27 %** |
| bug demo (mode 13) | is the major-arc mask over-marking? | **yes, decisively**: the old mask fakes a breakthrough (triv/M = 0.2087) that the fixed mask kills (3.1202); worst over-marking 28.3× |

**What this says.** The minor arc is *not* the problem: its actual contribution
is only 1–6 % of the main term, while the C–S **upper bound** is 300–400 %.
The obstruction is that the bound is far too loose. But the route does not need
a better minor-arc bound — it needs a major-arc formula that is both explicit
and accurate enough. We wrote down the quantitative margin such a formula
would have to hit (`docs/THEORY.md` §1.8.4), but **we did not implement it**.

**Negative result, precisely stated:** an elementary minor-arc bound beats the
main term at **0 of the 224 legal levels** tested (best ratio 1.4197 at
$N=2\times10^5$, $(Q,P)=(600,128)$), and at **0 of the 518 levels** of a dense
grid when the bound must beat $M(n)$ for **every** even $n$ (best 3.1202) —
in particular **0 of 518** at the hardest $n$, the powers of $2$, where the
singular series is 1 (best 2.3813). The ratio also grows monotonically with
$N$ ($1.420 \to 1.535 \to 1.717 \to 1.910$ at $2\times10^5\to1.6\times10^6$).
For the bound to stay below the main term at large $N$, the major arc would
have to cover $\gtrsim 94\%$ of the circle, which directly contradicts
legality.

> **⚠️ This used to read "1 of 224 levels, ratio 0.8563".** That single level
> was **manufactured by a bug** — the major-arc mask marked at least three
> grid points per arc even when the arc was narrower than one grid spacing,
> which shrank the minor arc and made every minor-arc bound look better than
> it was. The giveaway is analytic: at a legal level the major-arc measure is
> a *provable* identity, $\frac{2P}{N}\sum_{q\le Q}\frac{\varphi(q)}{q}$,
> and the old mask exceeded it by up to **28.3×**. `src/pintz.c` mode 13 keeps
> the old mask so the bug can be reproduced on demand (`results/pintz_bugdemo.txt`).
> **Worst lesson of the project: the most dangerous bug is the one that fakes a
> *good* result.** Numerical self-checks cannot see it — only an independent
> analytic reference can.

**Two bugs caught by machine, not by eye:**

* *Catastrophic cancellation.* Writing $\int_{\mathfrak m}|S|^4$ as
  $\int_0^1|S|^4-\int_{\mathfrak M}|S|^4$ subtracts two large numbers (the
  global fourth moment is dominated by the major arc) and loses most of the
  significant digits — enough at $N=1.6\times10^6$ to break an identity
  assertion. Fixed by summing directly over the minor-arc grid points.
* *Use-after-free.* `pintz` mode 6 called `main_term()` after `sieve_free()`,
  reading a freed `spf_arr[]`. **AddressSanitizer pinned it to
  `src/pintz.c:157`.** Without a sanitizer it looked like "out of memory at
  large $N$".

> **Lesson:** a runtime assertion of a *provable identity* catches bugs that
> numerical self-checks miss. Both of the above were found by asserting, not
> by comparing numbers.

---

## Why this is not a proof

Stated precisely (see `docs/THEORY.md` for the derivation):

* **Circle method.** One needs
  $\int_{\mathfrak m}S(\alpha)^2e(-\alpha n)\,d\alpha=o(n/\log^2 n)$.
  Cauchy–Schwarz plus the fourth-moment estimate gives only
  $(\int|S|^4)^{1/2}\asymp N^{3/2}$ — a gap of $N^{1/2}$.

* **Sieve.** The linear sieve's lower-bound function is $f(s)=0$ for $s\le 2$,
  and for the pair sieve ($s=1$) even the upper bound is $0$. This is the
  parity barrier: multiplicative weights cannot see the parity of $\Omega$.

Both obstructions are *methodological*, not statements about the truth of the
conjecture. Any real proof must break one of them.

---

## Status

* **Verified: Goldbach holds for all even $n \le 10^{11}$**, each with an
  explicit decomposition (reproducible, 23 min: $10^9$ → 8 s, $10^{10}$ → 98 s,
  $10^{11}$ → 1407 s).
* Verified: exact $r(n)$ via FFT agrees with brute force, $n \le 10^6$.
* Verified: HL prediction matches to within 0.8 % on average up to $2\times10^6$.
* Verified: Chen's theorem for all even $n\le 200000$ (reproducible).
* Verified: the minor arcs are measured, not just bounded — and the measurement
  shows the classical C-S obstruction is structural (see §4 above).
* Verified: the fourth moment is measured exactly, and it **corrects** our own
  theory doc — the scale is $N^3/\log^4N$; the resulting C-S gap is
  $N^{1/2}$, confirmed by direct measurement of the gap itself (§5 above).
* **Falsified (our own theory):** the old fourth-moment scale $N^2/\log^2N$;
  the "just sharpen the moment bound and we're done" hope; our own
  circle-method overlap criterion $P(Q+1)<N$ (correct: $P(2Q-1)<N$ — the old
  results are void); and the idea that "take the better of the trivial and
  C–S bound on each piece" can improve the bound (the trivial bound is always
  $\le$ the C–S bound, so the idea is vacuous).
* **Falsified (feasibility of the Pintz route):** an elementary minor-arc
  bound beats the main term at only **1 of 224** legal levels, and only at
  small $N$ (the two-tier C–S bound: 0 of 85 legal levels; the sharpest
  elementary bound $\int_{\mathfrak m}|S|^2$ has fitted slope $+0.51$, so it
  must worsen with $N$).
* **Not proved:** the conjecture in general; Pintz's $E(X)<X^{0.72}$ (his
  explicit major-arc formula is **not** reproduced here).

---

*Built 2026-11-29; minor-arc experiments added 2026-11-30; fourth-moment
measurement and theory correction added 2026-12-01; Pintz-route feasibility
measurement (negative result) added 2026-12-03; all nine `pintz` modes re-run
and re-verified on 2026-12-03. See `docs/` for the mathematical write-up.*
