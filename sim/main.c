/*
 * sim: DC operating point, DC sweep, AC small-signal and transient analysis by modified nodal analysis.
 *
 * netlist -> parse (netlist.c) -> unknowns and matrix (solve.c) -> analysis (analysis.c) -> CSV on stdout
 *                                                          devices: mos1.c
 */
#include <stdarg.h>
#include <stdlib.h>
#include "sim.h"

void die(const char *fmt, ...)
{
	va_list ap;

	va_start(ap, fmt);
	fputs("sim: ", stderr);
	vfprintf(stderr, fmt, ap);
	fputc('\n', stderr);
	va_end(ap);
	exit(1);
}

int main(int argc, char **argv)
{
	FILE *f = argc > 1 ? fopen(argv[1], "r") : stdin;

	if (!f)
		die("cannot open %s", argv[1]);
	parse(f, argc > 1 ? argv[1] : "-");

	N = nnodes - 1;
	for (int k = 0; k < nelems; k++)
		if (hasbranch(&elems[k]))
			elems[k].br = N++;
	A = malloc((size_t)N * N * sizeof *A);
	b = malloc(N * sizeof *b);
	double *x = calloc(N, sizeof *x);   /* Newton starts from all zeros */

	if (ac.type)
		runac(x);
	else if (tran.step > 0)
		runtran(x);
	else if (dc.e)
		rundc(x);
	else
		runop(x);
	return 0;
}
