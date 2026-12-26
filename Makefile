CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
LDLIBS  += -lm
PYTHON  ?= python3

MODEL   := src/beam.c
HEADERS := src/beam.h

.PHONY: all test check clean
all: test_beam

test_beam: $(MODEL) tests/test_beam.c $(HEADERS) tests/check.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) tests/test_beam.c $(LDLIBS)

# Unit tests of the models against theory.
test: test_beam
	./test_beam

# Build and tests.
check: all test

clean:
	rm -f test_beam theory_figs
