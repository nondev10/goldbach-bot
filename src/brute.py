#!/usr/bin/env python3
"""
brute.py — independent reference implementation of the binary Goldbach check.

Deliberately written from scratch (no shared code with the C version) so that
it can serve as an independent cross-check of the FFT-based verifier.

Usage:  brute.py [N]        (default N = 10000)
"""
import sys
from math import isqrt


def sieve(n):
    """Return (is_prime list, primes list) up to n."""
    is_p = bytearray([1]) * (n + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, isqrt(n) + 1):
        if is_p[i]:
            is_p[i * i::i] = bytearray(len(is_p[i * i::i]))
    primes = [i for i in range(2, n + 1) if is_p[i]]
    return is_p, primes


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    is_p, primes = sieve(N)
    pset = set(primes)

    counter = 0
    first_bad = None
    min_count = None
    min_at = None
    total = 0
    checked = 0

    for n in range(4, N + 1, 2):
        c = 0
        for p in primes:
            if p > n // 2:
                break
            if (n - p) in pset:
                c += 1
        checked += 1
        total += c
        if c == 0:
            counter += 1
            if first_bad is None:
                first_bad = n
        if min_count is None or c < min_count:
            min_count = c
            min_at = n

    print("=== brute.py reference check ===")
    print(f"range          : even n in [4, {N}]  ({checked} values)")
    print(f"counterexamples: {counter}")
    if first_bad is not None:
        print(f"first          : {first_bad}")
    print(f"min representations: {min_count} at n={min_at}")
    print(f"total unordered representations: {total}")
    print(f"mean per even n: {total / checked:.4f}")
    return 0 if counter == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
