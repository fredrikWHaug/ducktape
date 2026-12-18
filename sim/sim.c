/*
 * sim: DC operating point of a linear R, V, I netlist by modified nodal analysis.
 *
 * netlist -> parse -> stamp matrix -> solve -> node voltages, source currents
 *
 * Unknowns x = [v(1) .. v(n), i(V_1) .. i(V_m)]. Ground (node 0) is not an unknown.
 * Row r < n is KCL at node r+1: sum of currents leaving the node = 0.
 * Row n+k is the branch equation of the k-th voltage source.
 */
#include <ctype.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NAMELEN 64

/* The element type is name[0]: 'r', 'v' or 'i'. */
typedef struct {
	char name[NAMELEN];
	int p, n;     /* node indices; 0 is ground */
	double val;   /* ohms, volts or amps */
} Elem;

static Elem *elems;
static int nelems;
static char (*nodes)[NAMELEN];   /* nodes[0] is ground */
static int nnodes = 1;

static double *A, *b;   /* N x N row-major, and right-hand side */
static int N;

static void die(const char *fmt, ...)
{
	va_list ap;

	va_start(ap, fmt);
	fputs("sim: ", stderr);
	vfprintf(stderr, fmt, ap);
	fputc('\n', stderr);
	va_end(ap);
	exit(1);
}

static int node(const char *s)
{
	if (!strcmp(s, "0") || !strcmp(s, "gnd"))
		return 0;
	for (int i = 1; i < nnodes; i++)
		if (!strcmp(nodes[i], s))
			return i;
	nodes = realloc(nodes, (nnodes + 1) * sizeof *nodes);
	strcpy(nodes[nnodes], s);
	return nnodes++;
}

/* SPICE number with optional scale suffix: 1k, 4.7u, 2meg. Trailing letters are ignored (10kohm). */
static double value(const char *s)
{
	char *e;
	double v = strtod(s, &e);

	if (e == s)
		die("bad number '%s'", s);
	switch (*e) {
	case 't': return v * 1e12;
	case 'g': return v * 1e9;
	case 'k': return v * 1e3;
	case 'm': return v * (strncmp(e, "meg", 3) ? 1e-3 : 1e6);
	case 'u': return v * 1e-6;
	case 'n': return v * 1e-9;
	case 'p': return v * 1e-12;
	case 'f': return v * 1e-15;
	}
	return v;
}

/* SPICE is case-insensitive; everything is lowercased on read. */
static void parse(FILE *f)
{
	char line[1024], t[5][NAMELEN];

	if (!fgets(line, sizeof line, f))   /* first line is the title, as in SPICE */
		die("empty netlist");
	while (fgets(line, sizeof line, f)) {
		line[strcspn(line, "\n")] = 0;
		for (char *c = line; *c; c++)
			*c = tolower((unsigned char)*c);
		int nt = sscanf(line, "%63s %63s %63s %63s %63s", t[0], t[1], t[2], t[3], t[4]);
		if (nt < 1 || t[0][0] == '*')
			continue;
		if (!strcmp(t[0], ".end"))
			break;
		if (t[0][0] == '.')
			continue;   /* .op is the only analysis */
		if (!strchr("rvi", t[0][0]) || nt < 4)
			die("cannot read: %s", line);

		Elem e;
		strcpy(e.name, t[0]);
		e.p = node(t[1]);
		e.n = node(t[2]);
		e.val = value(nt == 5 && !strcmp(t[3], "dc") ? t[4] : t[3]);
		if (e.name[0] == 'r' && e.val == 0)
			die("%s: zero resistance", e.name);
		elems = realloc(elems, (nelems + 1) * sizeof *elems);
		elems[nelems++] = e;
	}
}

/* Add v at (row i, column j). Index -1 is ground and is dropped. */
static void stamp(int i, int j, double v)
{
	if (i >= 0 && j >= 0)
		A[i * N + j] += v;
}

/*
 * Solve A x = b (n x n, row-major) by Gaussian elimination with partial pivoting.
 * A and b are overwritten; x is left in b. Returns -1 if A is singular.
 */
static int solve(int n, double *A, double *b)
{
	double amax = 0;

	for (int i = 0; i < n * n; i++)
		amax = fmax(amax, fabs(A[i]));
	for (int k = 0; k < n; k++) {
		int p = k;
		for (int i = k + 1; i < n; i++)
			if (fabs(A[i * n + k]) > fabs(A[p * n + k]))
				p = i;
		/* A pivot this small relative to the matrix means a floating node or a loop of voltage sources. */
		if (fabs(A[p * n + k]) <= 1e-12 * amax)
			return -1;
		if (p != k) {
			for (int j = k; j < n; j++) {
				double t = A[k * n + j];
				A[k * n + j] = A[p * n + j];
				A[p * n + j] = t;
			}
			double t = b[k];
			b[k] = b[p];
			b[p] = t;
		}
		for (int i = k + 1; i < n; i++) {
			double f = A[i * n + k] / A[k * n + k];
			for (int j = k; j < n; j++)
				A[i * n + j] -= f * A[k * n + j];
			b[i] -= f * b[k];
		}
	}
	for (int i = n - 1; i >= 0; i--) {
		for (int j = i + 1; j < n; j++)
			b[i] -= A[i * n + j] * b[j];
		b[i] /= A[i * n + i];
	}
	return 0;
}

int main(int argc, char **argv)
{
	FILE *f = argc > 1 ? fopen(argv[1], "r") : stdin;

	if (!f)
		die("cannot open %s", argv[1]);
	parse(f);

	int n = nnodes - 1, m = 0;
	for (int k = 0; k < nelems; k++)
		m += elems[k].name[0] == 'v';
	N = n + m;
	A = calloc((size_t)N * N, sizeof *A);
	b = calloc(N, sizeof *b);

	for (int k = 0, br = n; k < nelems; k++) {
		Elem *e = &elems[k];
		int p = e->p - 1, q = e->n - 1;   /* unknown index; ground becomes -1 */
		double g;
		switch (e->name[0]) {
		case 'r':   /* current p -> q through R is (vp - vq) / R */
			g = 1 / e->val;
			stamp(p, p, g);
			stamp(q, q, g);
			stamp(p, q, -g);
			stamp(q, p, -g);
			break;
		case 'i':   /* current flows from p through the source to q */
			if (p >= 0)
				b[p] -= e->val;
			if (q >= 0)
				b[q] += e->val;
			break;
		case 'v':   /* vp - vq = V; branch current flows from p through the source to q */
			stamp(p, br, 1);
			stamp(q, br, -1);
			stamp(br, p, 1);
			stamp(br, q, -1);
			b[br++] = e->val;
			break;
		}
	}

	if (solve(N, A, b))
		die("singular matrix: floating node or loop of voltage sources");
	for (int i = 0; i < n; i++)
		printf("v(%s),%.15g\n", nodes[i + 1], b[i]);
	for (int k = 0, br = n; k < nelems; k++)
		if (elems[k].name[0] == 'v')
			printf("i(%s),%.15g\n", elems[k].name, b[br++]);
	return 0;
}
