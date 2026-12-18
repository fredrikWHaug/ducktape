/*
 * sim: DC operating point and DC sweep by modified nodal analysis and Newton iteration.
 *
 * netlist -> parse -> [stamp linearised circuit at x -> solve -> x]* -> CSV row, once per sweep point
 *
 * Output is CSV: a header of column names, then one row for .op or one row per .dc point.
 * Columns: [sweep source,] v(node)..., i(vsource)..., @m[id], @m[gm], @m[gds]...
 *
 * Unknowns x = [v(1) .. v(n), i(V_1) .. i(V_m)]. Ground (node 0) is not an unknown.
 * Row r < n is KCL at node r+1: sum of currents leaving the node = 0.
 * Row n+k is the branch equation of the k-th voltage source.
 * Unknown indices are node - 1, so ground is -1; stamp() and rhs() drop it.
 */
#include <ctype.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NAMELEN 64
#define MAXTOK 64
#define MAXITER 100
/* Far tighter than SPICE's 1e-3 so tests can demand 1e-9 against exact answers.
   Newton converges quadratically, so the extra iterations are few. */
#define RELTOL 1e-9
#define ABSTOL 1e-12

typedef struct {
	char name[NAMELEN];
	int pol;                  /* +1 nmos, -1 pmos */
	double vto, kp, lambda;   /* V, A/V^2, 1/V */
} Model;

/* The element type is name[0]: 'r', 'v', 'i' or 'm'. */
typedef struct {
	char name[NAMELEN];
	int t[3];                 /* terminals. R, V, I: (+, -). M: (d, g, s); the body is not modelled */
	double val;               /* R, V, I: ohms, volts or amps */
	double w, l;              /* M: metres */
	char model[NAMELEN];
	int mod;                  /* index into models */
	double id, gm, gds;       /* M at the last load: current into the declared drain, A/V, A/V */
} Elem;

static Elem *elems;
static int nelems;
static Model *models;
static int nmodels;
static char (*nodes)[NAMELEN];   /* nodes[0] is ground */
static int nnodes = 1;

static double *A, *b;   /* N x N row-major, and right-hand side */
static int N;

/* .dc src start stop step. With a sweep there is no separate operating point. */
static struct {
	char src[NAMELEN];   /* empty: no sweep */
	double start, stop, step;
	Elem *e;
} dc;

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
	snprintf(nodes[nnodes], NAMELEN, "%s", s);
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

/* .model name nmos|pmos [level=1] [vto=] [kp=] [lambda=] */
static void model(char **tok, int nt)
{
	Model m = {.vto = 0, .kp = 2e-5, .lambda = 0};   /* SPICE level 1 defaults */

	if (nt < 3)
		die(".model: too few fields");
	snprintf(m.name, NAMELEN, "%s", tok[1]);
	if (!strcmp(tok[2], "nmos"))
		m.pol = 1;
	else if (!strcmp(tok[2], "pmos"))
		m.pol = -1;
	else
		die("%s: unsupported model type %s", m.name, tok[2]);
	for (int i = 3; i < nt; i += 2) {
		if (i + 1 == nt)
			die("%s: %s has no value", m.name, tok[i]);
		double v = value(tok[i + 1]);
		if (!strcmp(tok[i], "vto"))
			m.vto = v;
		else if (!strcmp(tok[i], "kp"))
			m.kp = v;
		else if (!strcmp(tok[i], "lambda"))
			m.lambda = v;
		else if (strcmp(tok[i], "level") || v != 1)
			die("%s: unsupported parameter %s", m.name, tok[i]);
	}
	models = realloc(models, (nmodels + 1) * sizeof *models);
	models[nmodels++] = m;
}

static void element(char **tok, int nt)
{
	Elem e = {0};

	snprintf(e.name, NAMELEN, "%s", tok[0]);
	switch (e.name[0]) {
	case 'r':
	case 'v':
	case 'i':
		if (nt < 4)
			die("%s: too few fields", e.name);
		e.t[0] = node(tok[1]);
		e.t[1] = node(tok[2]);
		e.val = value(nt >= 5 && !strcmp(tok[3], "dc") ? tok[4] : tok[3]);
		if (e.name[0] == 'r' && e.val == 0)
			die("%s: zero resistance", e.name);
		break;
	case 'm':   /* m d g s b model [w=] [l=] */
		if (nt < 6)
			die("%s: too few fields", e.name);
		for (int i = 0; i < 3; i++)
			e.t[i] = node(tok[i + 1]);
		snprintf(e.model, NAMELEN, "%s", tok[5]);
		e.w = e.l = 100e-6;   /* SPICE defaults */
		for (int i = 6; i < nt; i += 2) {
			if (i + 1 == nt)
				die("%s: %s has no value", e.name, tok[i]);
			if (!strcmp(tok[i], "w"))
				e.w = value(tok[i + 1]);
			else if (!strcmp(tok[i], "l"))
				e.l = value(tok[i + 1]);
			else
				die("%s: unsupported parameter %s", e.name, tok[i]);
		}
		break;
	default:
		die("%s: unsupported element", e.name);
	}
	elems = realloc(elems, (nelems + 1) * sizeof *elems);
	elems[nelems++] = e;
}

/* SPICE is case-insensitive; everything is lowercased on read. '=' and parentheses separate tokens. */
static void parse(FILE *f)
{
	const char *sep = " \t\r\n=()";
	char line[1024], *tok[MAXTOK];

	if (!fgets(line, sizeof line, f))   /* first line is the title, as in SPICE */
		die("empty netlist");
	while (fgets(line, sizeof line, f)) {
		int nt = 0;
		for (char *c = line; *c; c++)
			*c = tolower((unsigned char)*c);
		for (char *s = strtok(line, sep); s && nt < MAXTOK; s = strtok(NULL, sep))
			tok[nt++] = s;
		if (nt == 0 || tok[0][0] == '*')
			continue;
		if (!strcmp(tok[0], ".end"))
			break;
		if (!strcmp(tok[0], ".model")) {
			model(tok, nt);
		} else if (!strcmp(tok[0], ".dc")) {
			if (nt < 5)
				die(".dc: expected source start stop step");
			snprintf(dc.src, NAMELEN, "%s", tok[1]);
			dc.start = value(tok[2]);
			dc.stop = value(tok[3]);
			dc.step = value(tok[4]);
		} else if (tok[0][0] != '.') {   /* other dot lines, such as .op, need nothing */
			element(tok, nt);
		}
	}
	for (int k = 0; k < nelems; k++) {
		Elem *e = &elems[k];
		if ((e->name[0] == 'v' || e->name[0] == 'i') && !strcmp(e->name, dc.src))
			dc.e = e;
		if (e->name[0] != 'm')
			continue;
		for (e->mod = 0; e->mod < nmodels && strcmp(models[e->mod].name, e->model); e->mod++)
			;
		if (e->mod == nmodels)
			die("%s: no model %s", e->name, e->model);
	}
	if (dc.src[0] && !dc.e)
		die(".dc: no voltage or current source %s", dc.src);
}

/* Add v at (row i, column j). */
static void stamp(int i, int j, double v)
{
	if (i >= 0 && j >= 0)
		A[i * N + j] += v;
}

static void rhs(int i, double v)
{
	if (i >= 0)
		b[i] += v;
}

/* Conductance g between unknowns i and j: current i -> j is g (vi - vj). */
static void cond(int i, int j, double g)
{
	stamp(i, i, g);
	stamp(j, j, g);
	stamp(i, j, -g);
	stamp(j, i, -g);
}

static double volt(const double *x, int i)
{
	return i >= 0 ? x[i] : 0;
}

/*
 * Square-law MOSFET (SPICE level 1 without body effect) in the nmos frame with vds >= 0.
 * id flows drain to source. ngspice applies (1 + lambda vds) in both regions; so do we.
 */
static void mos(const Model *m, double w, double l, double vgs, double vds,
                double *id, double *gm, double *gds)
{
	double beta = m->kp * w / l, vov = vgs - m->pol * m->vto, cl = 1 + m->lambda * vds;

	if (vov <= 0) {
		*id = *gm = *gds = 0;
	} else if (vds < vov) {   /* triode */
		*id = beta * (vov - vds / 2) * vds * cl;
		*gm = beta * vds * cl;
		*gds = beta * (vov - vds) * cl + beta * (vov - vds / 2) * vds * m->lambda;
	} else {                  /* saturation */
		*id = beta / 2 * vov * vov * cl;
		*gm = beta * vov * cl;
		*gds = beta / 2 * vov * vov * m->lambda;
	}
}

/*
 * Newton companion of a MOSFET at x: id ~ id0 + gm (vgs - vgs0) + gds (vds - vds0),
 * i.e. a conductance gds from d to s, a transconductance gm, and a constant current.
 */
static void mosload(Elem *e, const double *x)
{
	const Model *m = &models[e->mod];
	int d = e->t[0] - 1, g = e->t[1] - 1, s = e->t[2] - 1, rev = 0;

	/* Level 1 is symmetric: the source is whichever of d, s is lower in the nmos frame. */
	if (m->pol * (volt(x, d) - volt(x, s)) < 0) {
		int t = d;
		d = s;
		s = t;
		rev = 1;
	}
	double vgs = volt(x, g) - volt(x, s), vds = volt(x, d) - volt(x, s), id;
	mos(m, e->w, e->l, m->pol * vgs, m->pol * vds, &id, &e->gm, &e->gds);
	id *= m->pol;   /* current into d; its derivatives are gm and gds for either polarity */
	cond(d, s, e->gds);
	stamp(d, g, e->gm);
	stamp(d, s, -e->gm);
	stamp(s, g, -e->gm);
	stamp(s, s, e->gm);
	double ieq = id - e->gm * vgs - e->gds * vds;
	rhs(d, -ieq);
	rhs(s, ieq);
	e->id = rev ? -id : id;
}

/* Stamp the circuit linearised at x into A and b. */
static void load(const double *x)
{
	memset(A, 0, (size_t)N * N * sizeof *A);
	memset(b, 0, N * sizeof *b);
	for (int k = 0, br = nnodes - 1; k < nelems; k++) {
		Elem *e = &elems[k];
		int p = e->t[0] - 1, q = e->t[1] - 1;
		switch (e->name[0]) {
		case 'r':
			cond(p, q, 1 / e->val);
			break;
		case 'i':   /* current flows from p through the source to q */
			rhs(p, -e->val);
			rhs(q, e->val);
			break;
		case 'v':   /* vp - vq = V; branch current flows from p through the source to q */
			stamp(p, br, 1);
			stamp(q, br, -1);
			stamp(br, p, 1);
			stamp(br, q, -1);
			b[br++] = e->val;
			break;
		case 'm':
			mosload(e, x);
			break;
		}
	}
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

/* Newton iteration from x. On return x is the solution and devices hold their op at x. */
static void newton(double *x)
{
	for (int it = 0;; it++) {
		if (it == MAXITER)
			die("no convergence after %d Newton iterations", MAXITER);
		load(x);
		if (solve(N, A, b))
			die("singular matrix: floating node or loop of voltage sources");
		int done = 1;
		for (int i = 0; i < N; i++)
			if (fabs(b[i] - x[i]) > RELTOL * fmax(fabs(b[i]), fabs(x[i])) + ABSTOL)
				done = 0;
		memcpy(x, b, N * sizeof *x);
		if (done)
			break;
	}
	load(x);
}

static const char *sep;   /* "" before a row's first cell, "," after */

static void cell(const char *name, double v, const double *x)
{
	fputs(sep, stdout);
	if (x)
		printf("%.15g", v);
	else
		fputs(name, stdout);
	sep = ",";
}

/* One CSV row: the column names when x is NULL, else the values at x. */
static void row(const double *x)
{
	char s[NAMELEN + 8];

	sep = "";
	if (dc.e)
		cell(dc.e->name, dc.e->val, x);
	for (int i = 1; i < nnodes; i++) {
		snprintf(s, sizeof s, "v(%s)", nodes[i]);
		cell(s, x ? x[i - 1] : 0, x);
	}
	for (int k = 0, br = nnodes - 1; k < nelems; k++) {
		if (elems[k].name[0] != 'v')
			continue;
		snprintf(s, sizeof s, "i(%s)", elems[k].name);
		cell(s, x ? x[br] : 0, x);
		br++;
	}
	for (int k = 0; k < nelems; k++) {
		Elem *e = &elems[k];
		if (e->name[0] != 'm')
			continue;
		snprintf(s, sizeof s, "@%s[id]", e->name);
		cell(s, e->id, x);
		snprintf(s, sizeof s, "@%s[gm]", e->name);
		cell(s, e->gm, x);
		snprintf(s, sizeof s, "@%s[gds]", e->name);
		cell(s, e->gds, x);
	}
	putchar('\n');
}

int main(int argc, char **argv)
{
	FILE *f = argc > 1 ? fopen(argv[1], "r") : stdin;

	if (!f)
		die("cannot open %s", argv[1]);
	parse(f);

	int m = 0;
	for (int k = 0; k < nelems; k++)
		m += elems[k].name[0] == 'v';
	N = nnodes - 1 + m;
	A = malloc((size_t)N * N * sizeof *A);
	b = malloc(N * sizeof *b);
	double *x = calloc(N, sizeof *x);   /* Newton starts from all zeros */

	if (!dc.e) {
		newton(x);
		row(NULL);
		row(x);
		return 0;
	}
	if (dc.step == 0)
		die(".dc: zero step");
	/* The small margin keeps stop as the last point despite rounding in (stop - start) / step. */
	int npts = (int)floor((dc.stop - dc.start) / dc.step + 1e-9) + 1;
	if (npts < 1)
		die(".dc: step points away from stop");
	row(NULL);
	for (int k = 0; k < npts; k++) {
		dc.e->val = dc.start + k * dc.step;   /* not accumulated, so error does not grow along the sweep */
		newton(x);   /* each point starts from the previous point's solution */
		row(x);
	}
	return 0;
}
