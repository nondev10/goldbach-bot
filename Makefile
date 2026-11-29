CC      ?= gcc
CFLAGS  ?= -O2 -Wall -Wextra -Wno-unused-parameter
LDLIBS  ?= -lm
BUILD   := build
SRC     := src

BINS := $(BUILD)/goldbach $(BUILD)/parity $(BUILD)/segmented $(BUILD)/brute.py

.PHONY: all clean run test run-verify run-hl run-chen run-parity run-seg run-seg-big

all: $(BINS)

$(BUILD):
	@mkdir -p $(BUILD)

$(BUILD)/goldbach: $(SRC)/goldbach.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/parity: $(SRC)/parity.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BUILD)/segmented: $(SRC)/segmented.c | $(BUILD)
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
