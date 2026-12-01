#!/usr/bin/env python3
"""Why is the measured fourth-moment constant ~2.0 instead of the
predicted (16/3) C2^2 sigma2 ~ 6.14?

Candidate explanation: TRUNCATION.  We only sum primes p <= N, so for
n > N the representation count r0(n) = #{(p,q): p+q=n, p,q <= N} is
truncated: the valid range of p is [n-N, N], not [2, n-2].

This script separates the two effects by comparing:
  (i)  the FULL sum  f4 = sum_{n<=2N} r0(n)^2
  (ii) the HALF sum  f4 = sum_{n<=N} r0(n)^2   (no truncation at all)
against the corresponding asymptotic integrals
  4 C2^2 sigma2 * (1/2) int_0^X n^2/log^4 n dn ,  X = 2N or N.

If truncation is the whole story, the HALF sum should match its integral
much better than the FULL sum does.
"""
import math

C2 = 0.6601618158468695739278121100145557784


def primes_upto(N):
    sieve = bytearray([1]) * (N + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(N ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [i for i in range(2, N + 1) if sieve[i]]


def spf_table(N):
    spf = list(range(N + 1))
    i = 2
    while i * i <= N:
        if spf[i] == i:
            for j in range(i * i, N + 1, i):
                if spf[j] == j:
                    spf[j] = i
        i += 1
    return spf


def ss_of(n, spf):
    f = 1.0
    m = n
    while m > 1:
        p = spf[m]
        if p <= 1:
            break
        if p > 2:
            f *= (p - 1) / (p - 2)
        while m % p == 0:
            m //= p
    return f


def int_n2_log4(X):
    """(1/2) * int_0^X n^2/log^4 n dn , numerically."""
    # substitute n = X t, integrate t^2/log^4(Xt)
    m = 4000
    h = 1.0 / m
    s = 0.0
    for i in range(m + 1):
        t = i * h
        if t <= 0:
            continue
        n = X * t
        f = n * n / (math.log(n) ** 4)
        w = 1.0 if (i == 0 or i == m) else (4.0 if i % 2 else 2.0)
        s += w * f
    return s * h / 3.0


for N in (10000, 30000):
    P = primes_upto(N)
    spf = spf_table(2 * N)
    r0 = [0] * (2 * N + 1)
    for p in P:
        for q in P:
            r0[p + q] += 1

    full = sum(r0[n] ** 2 for n in range(4, 2 * N + 1, 2))
    half = sum(r0[n] ** 2 for n in range(4, N + 1, 2))

    # asymptotic with the exact singular-series weights
    def asym(X):
        return 4 * C2 * C2 * sum(
            (ss_of(n, spf) ** 2 * n * n) / (math.log(n) ** 4)
            for n in range(4, X + 1, 2))

    a_full, a_half = asym(2 * N), asym(N)
    L = math.log(N)

    print(f"N = {N}")
    print(f"  FULL  (n<=2N): measured {full:.6e}   asymptotic {a_full:.6e}   ratio {full/a_full:.4f}"
          f"   implied const {full*L**4/N**3:.4f}")
    print(f"  HALF  (n<=N) : measured {half:.6e}   asymptotic {a_half:.6e}   ratio {half/a_half:.4f}"
          f"   implied const {half*L**4/N**3:.4f}")
    print(f"  (16/3) C2^2 sigma2 = {(16/3)*C2*C2*2.6397:.4f}")
    print()
