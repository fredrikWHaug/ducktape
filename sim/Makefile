CFLAGS = -std=c99 -Wall -Wextra -pedantic -O2
LDLIBS = -lm

sim: sim.c

test: sim
	./tests/run.sh

clean:
	rm -f sim

.PHONY: test clean
