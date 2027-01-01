#!/usr/bin/env python3
"""Check that mode 16 and mode 17 really measure the SAME quantity.

Background
----------
On 2026-12-27 mode 16 and mode 17 were refactored so that both call the
single shared function scan_levels() in src/pintz.c.  Before that they
carried two hand-copied copies of the level scan, and mode 17 had to check
itself against a hard-coded table of ROUNDED reference values -- a check
that could not see a drift smaller than the rounding.

This script is the OUT-OF-PROCESS half of that guarantee.  It compares the
two committed result files line by line:

  results/pintz_factor.txt        (mode 16, N = 1e5 .. 8e5)
  results/pintz_factor_slope.txt  (mode 17, N = 1e5 .. 6.4e6)

Every scan row that appears in BOTH files must be byte-identical.  The two
files also carry different narrative headers and different summary blocks,
which is expected and is not checked here.

It also verifies that the two hard-coded FACTOR constants in mode 18's
crossing analysis (3.3249 and 5.2524) are the ones actually measured in
the committed results -- those are transcriptions, and a transcription is
exactly the kind of thing that goes stale silently.

Exit status: 0 = all checks passed, 1 = a check failed.
"""

import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")

FACTOR16 = os.path.join(RES, "pintz_factor.txt")
SLOPE17 = os.path.join(RES, "pintz_factor_slope.txt")
SRC = os.path.join(ROOT, "src", "pintz.c")

# A scan row is: N Q P then 10 floating-point columns.
ROW_RE = re.compile(r"^\s*(\d+)\s+(\d+)\s+(\d+)\s+(.*)$")


def read_rows(path):
    """Return {key: raw_line} for every scan row in `path`, plus the list
    of raw lines in file order."""
    rows = {}
    order = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            m = ROW_RE.match(line)
            if not m:
                continue
            # a scan row must have N, Q, P and then exactly 10 numbers
            rest = m.group(4).split()
            if len(rest) != 10:
                continue
            if not all(re.fullmatch(r"-?\d+\.\d+(e[+-]\d+)?", t) for t in rest):
                continue
            key = (int(m.group(1)), int(m.group(2)), int(m.group(3)))
            rows[key] = line
            order.append(key)
    return rows, order


def perN_best(rows, order):
    """Per N, the row with the smallest FACTOR NEEDED (column 7 of the row,
    index 6 among the 10 numeric columns: N,Q,P then min_meas,triv,meas,
    FACTOR,headroom,frac,maxmajerr,maj%,triv%,meas% -> FACTOR is index 3
    of `rest`)."""
    best = {}
    for key in order:
        N = key[0]
        rest = ROW_RE.match(rows[key]).group(4).split()
        factor = float(rest[3])
        if N not in best or factor < best[N][1]:
            best[N] = (key, factor)
    return best


def main():
    if not os.path.exists(FACTOR16) or not os.path.exists(SLOPE17):
        print("FAIL: missing result files", file=sys.stderr)
        return 1

    r16, o16 = read_rows(FACTOR16)
    r17, o17 = read_rows(SLOPE17)

    print("mode 16 rows: %d" % len(r16))
    print("mode 17 rows: %d" % len(r17))

    common = sorted(set(r16) & set(r17))
    print("common rows : %d" % len(common))

    failures = []

    if len(common) != len(r16):
        failures.append(
            "mode 16 has %d rows but only %d are present in mode 17"
            % (len(r16), len(common)))

    ndiff = 0
    for key in common:
        if r16[key] != r17[key]:
            ndiff += 1
            if ndiff <= 5:
                failures.append(
                    "row %s differs:\n  mode16: %s\n  mode17: %s"
                    % (key, r16[key], r17[key]))
    if ndiff > 5:
        failures.append("... and %d more differing rows" % (ndiff - 5))
    print("byte-identical common rows: %d / %d" % (len(common) - ndiff, len(common)))

    # --- the per-N best FACTOR, which is what modes 16/17/18 quote ---
    b16 = perN_best(r16, o16)
    b17 = perN_best(r17, o17)
    print("\nper-N best FACTOR NEEDED:")
    print("%10s %10s %10s %10s %8s %8s" % ("N", "mode16", "mode17", "absdiff", "Q16", "P16"))
    for N in sorted(b16):
        k16, f16 = b16[N]
        if N not in b17:
            failures.append("N=%d missing from mode 17's per-N best" % N)
            continue
        k17, f17 = b17[N]
        print("%10d %10.4f %10.4f %10.3e %8d %8d" % (N, f16, f17, abs(f16 - f17), k16[1], k16[2]))
        if k16 != k17:
            failures.append(
                "N=%d best level differs: mode16 (Q=%d,P=%d) vs mode17 (Q=%d,P=%d)"
                % (N, k16[1], k16[2], k17[1], k17[2]))

    # --- mode 18's hard-coded constants must match the measured ones ---
    if os.path.exists(SRC):
        with open(SRC, "r", encoding="utf-8", errors="replace") as fh:
            src = fh.read()
        for lit, wantN, what in (("3.3249", 100000, "factor 3.32"),
                                 ("5.2524", 6400000, "factor 5.25")):
            if lit not in src:
                failures.append("mode 18 constant %s (%s) not found in src/pintz.c"
                                % (lit, what))
                continue
            if wantN not in b16 and wantN not in b17:
                failures.append("N=%d not present in the results" % wantN)
                continue
            meas = (b16.get(wantN) or b17.get(wantN))[1]
            if abs(meas - float(lit)) > 5e-5:
                failures.append(
                    "mode 18 constant %s (%s) != measured %.4f at N=%d"
                    % (lit, what, meas, wantN))
            else:
                print("\nmode 18 constant %s matches the measured FACTOR at N=%d (%.4f)"
                      % (lit, wantN, meas))

    print("")
    if failures:
        print("FAIL (%d problem(s)):" % len(failures))
        for f in failures:
            print("  - %s" % f)
        return 1
    print("OK: mode 16 and mode 17 agree on every common row, and mode 18's")
    print("    hard-coded constants match the measured values.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
