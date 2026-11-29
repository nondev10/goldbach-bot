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

---

## Why this is not a proof

Stated precisely (see `docs/THEORY.md` for the derivation):

* **Circle method.** One needs
  $\int_{\mathfrak m}S(\alpha)^2e(-\alpha n)\,d\alpha=o(n/\log^2 n)$.
  Cauchy–Schwarz plus the fourth-moment estimate gives only
  $N^{1/2}/\log^{1+A/2}N$ — a gap of $N^{1/2}$.

* **Sieve.** The linear sieve's lower-bound function is $f(s)=0$ for $s\le 2$,
  and for the pair sieve ($s=1$) even the upper bound is $0$. This is the
  parity barrier: multiplicative weights cannot see the parity of $\Omega$.

Both obstructions are *methodological*, not statements about the truth of the
conjecture. Any real proof must break one of them.

---

## Status

* **Verified: Goldbach holds for all even $n \le 10^{10}$**, each with an
  explicit decomposition (reproducible, 98 s).
* Verified: exact $r(n)$ via FFT agrees with brute force, $n \le 10^6$.
* Verified: HL prediction matches to within 0.8 % on average up to $2\times10^6$.
* Verified: Chen's theorem for all even $n\le 200000$ (reproducible).
* **Not proved:** the conjecture in general.

---

*Built 2026-11-29. See `docs/` for the mathematical write-up.*
