#!/usr/bin/env python3
"""Check the normalisations used in docs/THEORY.md 1.3.

Three claims to test:
  (a) int|S|^4 = #{(p1,p2,p3,p4): p1+p2=p3+p4} = 2*C(pi(N),2) - pi(N)
      -- is that count formula right?
  (b) is the code's S(alpha) = sum log p e(alpha p) (weighted) or unweighted?
      The doc's asymptotics (int|S|^4 ~ N^2/log^2 N) belong to the UNWEIGHTED
      S0 = sum e(alpha p); the code uses the WEIGHTED one.
  (c) sqrt(measure(m)) ~ 1/log^(A/2) N -- the doc's C-S bound assumes the
      minor arcs have small measure.  For the classical P=log^A, Q=log^B
      choice, measure(M) ~ 2PQ/N -> 0, so measure(m) -> 1 and that factor
      is ~1, not 1/log^(A/2).
"""
import math


def primes_upto(N):
    sieve = bytearray([1]) * (N + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(N ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [i for i in range(2, N + 1) if sieve[i]]


def check(N):
    P = primes_upto(N)
    pi = len(P)
    r0 = {}
    for p in P:
        for q in P:
            r0[p + q] = r0.get(p + q, 0) + 1
    s0_4 = sum(v * v for v in r0.values())          # int |S0|^4 = sum_n r0(n)^2

    R = {}
    for p in P:
        lp = math.log(p)
        for q in P:
            R[p + q] = R.get(p + q, 0.0) + lp * math.log(q)
    sw_4 = sum(v * v for v in R.values())           # int |Sw|^4 = sum_n R(n)^2

    trivial = 2 * pi * pi - pi                       # (p1,p2) a permutation of (p3,p4)
    doc_formula = 2 * (pi * (pi - 1) // 2) - pi      # the formula written in THEORY.md
    print(f"N={N}  pi(N)={pi}")
    print(f"  int|S0|^4 (unweighted, exact)      = {s0_4:.6e}")
    print(f"  int|Sw|^4 (weighted,   exact)      = {sw_4:.6e}")
    print(f"  trivial part 2*pi^2 - pi          = {trivial:.6e}")
    print(f"  nontrivial (genuine quadruples)    = {s0_4 - trivial:.6e}")
    print(f"  THEORY.md formula 2*C(pi,2)-pi     = {doc_formula:.6e}"
          f"   <-- matches int|S0|^4? {abs(doc_formula - s0_4) < 1e-6}")
    print(f"  doc asymptotic N^2/log^2 N         = {N*N/math.log(N)**2:.6e}"
          f"   (unweighted scale)")
    print(f"  weighted scale N^2*log^2 N         = {N*N*math.log(N)**2:.6e}")
    print(f"  weighted scale N^3                = {N**3:.6e}  (sum_n R(n)^2 ~ int N^3)")
    print(f"  weighted int|Sw|^4 / N^3           = {sw_4/N**3:.4f}")
    print()


for N in (100, 1000, 5000):
    check(N)

print("minor-arc measure for classical major arcs (measured exactly by the C code):")
print("   N        P=Q=log^2N   maj_measure   minor_measure   sqrt(minor_measure)")
for N, maj in ((12500, 0.824188), (50000, 0.366737), (200000, 0.148808),
               (1600000, 0.034684), (12800000, 0.007477), (25600000, 0.004413)):
    mm = 1 - maj
    print(f"{N:>9}   {math.log(N)**2:>10.1f}   {maj:>10.6f}   {mm:>13.6f}   {math.sqrt(mm):>18.6f}")
