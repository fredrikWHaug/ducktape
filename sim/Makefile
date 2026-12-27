CFLAGS = -std=c99 -Wall -Wextra -pedantic -O2
LDLIBS = -lm
SRC = main.c netlist.c expr.c solve.c mos1.c analysis.c

sim: $(SRC) sim.h
	$(CC) $(CFLAGS) -o $@ $(SRC) $(LDLIBS)

test: sim
	./tests/run.sh

clean:
	rm -f sim

.PHONY: test clean
