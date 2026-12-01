CC      ?= gcc
CFLAGS  ?= -O2 -Wall -Wextra -Wno-unused-parameter
LDLIBS  ?= -lm
BUILD   := build
SRC     := src

BINS := $(BUILD)/goldbach $(BUILD)/parity $(BUILD)/segmented $(BUILD)/brute.py \
        $(BUILD)/minorarc2 $(BUILD)/minortrue $(BUILD)/minorarc $(BUILD)/minorgrid \
        $(BUILD)/fourthmoment

.PHONY: all clean run test run-verify run-hl run-chen run-parity run-seg run-seg-big \
        run-minor run-minor-sweep run-minor-conv run-f4 run-cs

all: $(BINS)

$(BUILD):
	@mkdir -p $(BUILD)

$(BUILD)/goldbach: $(SRC)/goldbach.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/parity: $(SRC)/parity.c | $(BUILD)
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

$(BUILD)/brute.py: $(SRC)/brute.py | $(BUILD)
	@cp $< $@ && chmod +x $@

clean:
	rm -rf $(BUILD)

test: all
	./$(BUILD)/goldbach verify 100000
	./$(BUILD)/brute.py 2000
	./$(BUILD)/segmented 1000000 1000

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
