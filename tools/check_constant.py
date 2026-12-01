#!/usr/bin/env python3
"""Clean, final comparison of the fourth moment against the HL-based
asymptotic, for BOTH the unweighted and the weighted sum, with the
truncation effect separated.

Definitions
-----------
  r0(n) = #{(p,q) ordered, p,q <= N : p+q = n}      (unweighted count)
  Rw(n) = sum_{p+q=n, p,q<=N} log p log q            (weighted count)
  f4u = sum_n r0(n)^2          = int|S0|^4  (S0 = sum e(a p))
  f4w = sum_n Rw(n)^2          = int|Sw|^4  (Sw = sum log p e(a p))

Asymptotic (HL) prediction, with the exact singular-series weights and
the exact discrete sum (no integral approximation):

  f4u_pred = 4 C2^2 sum_{even n<=2N} ss(n)^2 n^2/log^4 n
  f4w_pred = 4 C2^2 sum_{even n<=2N} ss(n)^2 n^2     (log-weights absorbed)

Truncation control: for n <= N no representation is lost, so comparing
the HALF sums (n <= N) against the same-style asymptotics isolates the
truncation effect from the asymptotic's own error.
"""
import math

C2 = 0.6601618158468695739278121100145557784


def primes_upto(N):
    s = bytearray([1]) * (N + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(N ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(2, N + 1) if s[i]]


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


print(f"{'N':>8} {'f4u meas':>13} {'f4u pred':>13} {'ratio':>7} | "
      f"{'f4u HALF':>13} {'ratio':>7} | {'f4w meas':>13} {'f4w pred':>13} {'ratio':>7}")
print("-" * 108)

for N in (10000, 20000, 30000, 50000):
    P = primes_upto(N)
    spf = spf_table(2 * N)
    r0 = [0] * (2 * N + 1)
    Rw = [0.0] * (2 * N + 1)
    for i, p in enumerate(P):
        lp = math.log(p)
        for j, q in enumerate(P):
            r0[p + q] += 1
            Rw[p + q] += lp * math.log(q)

    ev = range(4, 2 * N + 1, 2)
    f4u_full = sum(r0[n] ** 2 for n in ev)
    f4u_half = sum(r0[n] ** 2 for n in range(4, N + 1, 2))
    f4w_full = sum(Rw[n] ** 2 for n in ev)

    pred_u_full = 4 * C2 * C2 * sum(ss_of(n, spf) ** 2 * n * n / math.log(n) ** 4 for n in ev)
    pred_u_half = 4 * C2 * C2 * sum(ss_of(n, spf) ** 2 * n * n / math.log(n) ** 4
                                    for n in range(4, N + 1, 2))
    pred_w_full = 4 * C2 * C2 * sum(ss_of(n, spf) ** 2 * n * n for n in ev)

    print(f"{N:>8} {f4u_full:>13.4e} {pred_u_full:>13.4e} {f4u_full/pred_u_full:>7.4f} | "
          f"{f4u_half:>13.4e} {f4u_half/pred_u_half:>7.4f} | "
          f"{f4w_full:>13.4e} {pred_w_full:>13.4e} {f4w_full/pred_w_full:>7.4f}")

print()
print("'ratio' columns: measured / HL-based asymptotic.")
print("  FULL  (n<=2N): primes truncated at N -> the HL prediction overcounts")
print("  HALF  (n<=N) : no truncation          -> the pure asymptotic error")
