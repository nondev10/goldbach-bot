CC      ?= gcc
CFLAGS  ?= -O2 -Wall -Wextra -Wno-unused-parameter
LDLIBS  ?= -lm
BUILD   := build
SRC     := src

BINS := $(BUILD)/goldbach $(BUILD)/parity $(BUILD)/segmented $(BUILD)/brute.py \
        $(BUILD)/minorarc2 $(BUILD)/minortrue $(BUILD)/minorarc $(BUILD)/minorgrid \
        $(BUILD)/fourthmoment $(BUILD)/pintz $(BUILD)/paritybreak \
        $(BUILD)/dilate $(BUILD)/bridge $(BUILD)/bridge2 $(BUILD)/m4audit

.PHONY: all clean run test run-verify run-hl run-chen run-parity run-seg run-seg-big \
        run-minor run-minor-sweep run-minor-conv run-f4 run-cs \
        run-pintz-feas run-pintz-growth run-pintz-detail run-pintz-sweep run-pintz-2d \
        run-pintz-twotier run-pintz-twotier-legal run-pintz-trivial run-pintz-e2e \
        run-pintz-worstcase run-pintz-singular run-pintz-resolution run-pintz-bugdemo \
        run-pintz-margin run-pintz-frontier run-pintz-factor \
        run-pintz-slope run-pintz-weight \
        run-paritybreak run-paritybreak-m1 run-paritybreak-m2 run-paritybreak-m3 \
        run-paritybreak-m4 run-dilate run-dilate-big run-dilate-cal \
        run-m4audit run-m4audit-scale

all: $(BINS)

$(BUILD):
	@mkdir -p $(BUILD)

$(BUILD)/goldbach: $(SRC)/goldbach.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/parity: $(SRC)/parity.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/paritybreak: $(SRC)/paritybreak.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/dilate: $(SRC)/dilate.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/bridge: $(SRC)/bridge.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/bridge2: $(SRC)/bridge2.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/m4audit: $(SRC)/m4audit.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/segmented: $(SRC)/segmented.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/minorarc2: $(SRC)/minorarc2.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/minortrue: $(SRC)/minortrue.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/minorarc: $(SRC)/minorarc.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/minorgrid: $(SRC)/minorgrid.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/fourthmoment: $(SRC)/fourthmoment.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/pintz: $(SRC)/pintz.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/brute.py: $(SRC)/brute.py | $(BUILD)
	@cp $< $@ && chmod +x $@

clean:
	rm -rf $(BUILD)

test: all
	./$(BUILD)/goldbach verify 100000
	./$(BUILD)/brute.py 2000
	./$(BUILD)/segmented 1000000 1000
	python3 tools/check_mode16_17_agree.py

run-verify: $(BUILD)/goldbach
	./$(BUILD)/goldbach verify 10000000 results/verify_1e7.json

run-hl: $(BUILD)/goldbach
	./$(BUILD)/goldbach hl 2000000

run-chen: $(BUILD)/goldbach
	./$(BUILD)/goldbach chen 1000000 results/chen_1e6.json

run-parity: $(BUILD)/parity
	./$(BUILD)/parity 1000000

run-seg: $(BUILD)/segmented
	./$(BUILD)/segmented 1000000000 100000

run-seg-big: $(BUILD)/segmented
	./$(BUILD)/segmented 10000000000 100000

# --- minor arc experiments -------------------------------------------------
run-minor: $(BUILD)/minorarc2
	./$(BUILD)/minorarc2 1

run-minor-sweep: $(BUILD)/minorarc2
	./$(BUILD)/minorarc2 2 1000000

run-minor-conv: $(BUILD)/minorarc2
	./$(BUILD)/minorarc2 3 200000

run-f4: $(BUILD)/fourthmoment
	./$(BUILD)/fourthmoment 1

run-cs: $(BUILD)/fourthmoment
	./$(BUILD)/fourthmoment 2

# --- Pintz route: feasibility of the explicit major-arc formula -------------
#
# NOTE: modes 6/7/8/9 are SLOW (they run many levels); run them with
# generous timeouts.  All of them assert mathematical invariants at
# runtime and abort with a diagnostic if an invariant is violated.
#
#   mode 1  growth scan: is the major-arc error bigger than the minor
#           contribution?  (Pintz route's margin, as N grows)
#   mode 2  level sweep at fixed (N, Q): P varies, legality is checked
#   mode 3  detailed report at one (N, P, Q)
#   mode 4  2-D (P, Q) scan; illegal cells are marked ILLEGAL
#   mode 5  feasibility scan over legal levels (N, Q, P)
#   mode 6  two-tier Cauchy-Schwarz at the classical level
#   mode 7  two-tier Cauchy-Schwarz on LEGAL levels (exact optimum)
#   mode 8  the sharpest elementary bound int_m |S|^2 on LEGAL levels
#   mode 9  end-to-end: how many r(n) can the circle method certify?
run-pintz-feas: $(BUILD)/pintz
	./$(BUILD)/pintz 5 > results/pintz_feasibility.txt 2>&1
	@tail -20 results/pintz_feasibility.txt

run-pintz-growth: $(BUILD)/pintz
	./$(BUILD)/pintz 1 > results/pintz_growth.txt 2>&1
	@cat results/pintz_growth.txt

run-pintz-detail: $(BUILD)/pintz
	./$(BUILD)/pintz 3 200000 > results/pintz_detail_2e5.txt 2>&1
	@cat results/pintz_detail_2e5.txt

run-pintz-sweep: $(BUILD)/pintz
	./$(BUILD)/pintz 2 200000 > results/pintz_level_sweep.txt 2>&1
	@tail -20 results/pintz_level_sweep.txt

run-pintz-2d: $(BUILD)/pintz
	./$(BUILD)/pintz 4 400000 > results/pintz_2d_scan.txt 2>&1
	@tail -20 results/pintz_2d_scan.txt

run-pintz-twotier: $(BUILD)/pintz
	./$(BUILD)/pintz 6 > results/pintz_twotier.txt 2>&1
	@tail -10 results/pintz_twotier.txt

run-pintz-twotier-legal: $(BUILD)/pintz
	./$(BUILD)/pintz 7 > results/pintz_twotier_legal.txt 2>&1
	@tail -10 results/pintz_twotier_legal.txt

run-pintz-trivial: $(BUILD)/pintz
	./$(BUILD)/pintz 8 > results/pintz_trivial_bound.txt 2>&1
	@tail -8 results/pintz_trivial_bound.txt

run-pintz-e2e: $(BUILD)/pintz
	./$(BUILD)/pintz 9 > results/pintz_endtoend.txt 2>&1
	@tail -8 results/pintz_endtoend.txt

run-pintz-worstcase: $(BUILD)/pintz
	./$(BUILD)/pintz 10 > results/pintz_worstcase.txt 2>&1
	@tail -8 results/pintz_worstcase.txt

run-pintz-singular: $(BUILD)/pintz
	./$(BUILD)/pintz 11 > results/pintz_singularseries.txt 2>&1
	@tail -8 results/pintz_singularseries.txt

run-pintz-resolution: $(BUILD)/pintz
	./$(BUILD)/pintz 12 > results/pintz_resolution.txt 2>&1
	@tail -12 results/pintz_resolution.txt

run-pintz-bugdemo: $(BUILD)/pintz
	./$(BUILD)/pintz 13 > results/pintz_bugdemo.txt 2>&1
	@tail -8 results/pintz_bugdemo.txt

# mode 14 (2026-12-05): the MARGIN CONDITION for an explicit major-arc
# formula.  eps_max(n) = 1 - minb/|maj(n)|; the HL main term drops out.
run-pintz-margin: $(BUILD)/pintz
	./$(BUILD)/pintz 14 > results/pintz_margin.txt 2>&1
	@tail -24 results/pintz_margin.txt

# mode 15 (2026-12-05): the LEGALITY FRONTIER -- fine Q scan with P at
# its maximum legal value, to make the negative result adversarial-proof.
run-pintz-frontier: $(BUILD)/pintz
	./$(BUILD)/pintz 15 > results/pintz_frontier.txt 2>&1
	@tail -12 results/pintz_frontier.txt

# mode 16 (2026-12-05): HOW GOOD MUST THE MINOR-ARC BOUND BE?
# FACTOR NEEDED = the factor by which a provable minor-arc bound must
# improve on the trivial one for the Pintz route to certify r(n) > 0.
run-pintz-factor: $(BUILD)/pintz
	./$(BUILD)/pintz 16 > results/pintz_factor.txt 2>&1
	@tail -16 results/pintz_factor.txt

run-pintz-slope: $(BUILD)/pintz
	./$(BUILD)/pintz 17 > results/pintz_factor_slope.txt 2>&1
	@tail -30 results/pintz_factor_slope.txt

run-pintz-weight: $(BUILD)/pintz
	./$(BUILD)/pintz 18 > results/pintz_sieveweight.txt 2>&1
	@tail -30 results/pintz_sieveweight.txt

# --- parity barrier (bypassing it) -------------------------------------
run-paritybreak: $(BUILD)/paritybreak
	./$(BUILD)/paritybreak 1 1000000 > results/paritybreak_m1.txt 2>&1
	./$(BUILD)/paritybreak 2 1000000 > results/paritybreak_m2.txt 2>&1
	./$(BUILD)/paritybreak 3 1000000 > results/paritybreak_m3.txt 2>&1
	@tail -8 results/paritybreak_m3.txt

run-paritybreak-m1: $(BUILD)/paritybreak
	./$(BUILD)/paritybreak 1 1000000 > results/paritybreak_m1.txt 2>&1
	@tail -12 results/paritybreak_m1.txt

run-paritybreak-m2: $(BUILD)/paritybreak
	./$(BUILD)/paritybreak 2 1000000 > results/paritybreak_m2.txt 2>&1
	@tail -12 results/paritybreak_m2.txt

run-paritybreak-m3: $(BUILD)/paritybreak
	./$(BUILD)/paritybreak 3 1000000 > results/paritybreak_m3.txt 2>&1
	@tail -12 results/paritybreak_m3.txt

# mode 4 (2026-12-05): the architecture x depth budget table.
# The sieve survives iff D > 4; the twist is exact iff D < 3;
# => the incompatibility window is D in (3, 4].
run-paritybreak-m4: $(BUILD)/paritybreak
	./$(BUILD)/paritybreak 4 1000000 > results/paritybreak_m4.txt 2>&1
	@tail -16 results/paritybreak_m4.txt

run-dilate: $(BUILD)/dilate
	$(BUILD)/dilate 102 110 138 180 302 > results/dilate_m1.txt 2>&1
	@tail -20 results/dilate_m1.txt

run-dilate-big: $(BUILD)/dilate
	$(BUILD)/dilate big 102 202 502 1002 2002 5002 10002 20002 50002 100002 200002 500002 1000002 > results/dilate_big.txt 2>&1
	@grep -E "^  =====|share on prime|Goldbach coordinate|error bars" results/dilate_big.txt | tail -40

# The ERROR-BAR CALIBRATION (2026-12-26).  It re-runs the PRODUCTION
# estimator with independent seeds and measures its own error bars
# against the EXACT frame, per N.  It writes:
#   results/dilate_cal.txt  the human-readable table
#   results/dilate_cal.dat  the machine-readable calibration that the
#                           production path reads back (so the numbers
#                           in the report and the numbers in the code
#                           cannot drift apart silently).
# NOTE: the exit status is non-zero if any pre-registered criterion
# fails.  SC-CAL-2 currently fails at 4 of the 5 sampling N -- that is
# the honest result and it is NOT to be "fixed" by re-tuning.
run-dilate-cal: $(BUILD)/dilate
	@$(BUILD)/dilate cal -f -r 1200 102 202 502 1002 2002 5002 10002 20002 50002 100002 > results/dilate_cal.txt 2> results/dilate_cal.err; \
	  rc=$$?; cat results/dilate_cal.txt; \
	  if [ $$rc -ne 0 ]; then echo "--- stderr (the failures) ---"; cat results/dilate_cal.err; fi; \
	  exit $$rc

# M4 audit: recompute the frame-energy estimators on the EXACT frame and
# measure the bias of the old (published) estimator against the truth.
run-m4audit: $(BUILD)/m4audit
	$(BUILD)/m4audit exact 102 202 502 1002 2002

run-m4audit-scale: $(BUILD)/m4audit
	$(BUILD)/m4audit exact 5002 10002 20002 50002 100002
