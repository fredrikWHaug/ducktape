/*
 * sim: DC operating point, DC sweep, AC small-signal and transient analysis by modified nodal analysis.
 *
 * netlist -> parse -> op by Newton: [stamp circuit linearised at x -> solve -> x]* -> CSV row
 *                     .dc: one op per sweep point, starting from the previous one -> one row each
 *                     .ac: op, then one complex solve per frequency around it -> one row each
 *                     .tran: op at t = 0, then one Newton solve per fixed time step -> one row each
 *
 * Output is CSV: a header of column names, then one row for .op or one per sweep point.
 * DC and transient columns: [sweep source or time,] v(node)..., i(branch)...,
 *                           @m[id], @m[gm], @m[gds], @m[cgs], @m[cgd]...
 * AC columns: frequency, vm(node), vp(node)..., im(branch), ip(branch)...
 *             magnitude and phase in radians, named as in ngspice.
 *
 * Unknowns x = [v(1) .. v(n), branch currents]. V and L have a branch current. Ground is not an unknown.
 * Row r < n is KCL at node r+1: sum of currents leaving the node = 0.
 * A branch row is that element's branch equation.
 * Unknown indices are node - 1, so ground is -1; stamp() and rhs() drop it.
 * A and b are complex for AC; DC stamps only real values into them.
 */
#include <complex.h>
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
#define PI 3.14159265358979323846   /* M_PI is not in C99 */
#define EPSOX (3.9 * 8.854214871e-12)   /* F/m, oxide permittivity; ngspice's value of eps0 */

typedef struct {
	char name[NAMELEN];
	int pol;                  /* +1 nmos, -1 pmos */
	double vto, kp, lambda;   /* V, A/V^2, 1/V */
	double tox;               /* m; 0: no intrinsic gate capacitance */
	double cgso, cgdo;        /* F/m of width, overlap */
} Model;

/* The element type is name[0]: 'r', 'c', 'l', 'v', 'i' or 'm'. */
typedef struct {
	char name[NAMELEN];
	int t[3];                 /* terminals. R C L V I: (+, -). M: (d, g, s); the body is not modelled */
	double val;               /* ohms, farads, henries, volts or amps; V, I: the value at the current time in .tran */
	double complex ac;        /* V, I: AC phasor */
	char wave;                /* V, I: 'p' pulse, 's' sin, or 0 */
	double wp[7];             /* V, I: waveform parameters as written */
	int nwp;
	/* Voltage across and current p -> q at the last accepted time point.
	   C, L: [0]. M: [0] the gate-source and [1] the gate-drain capacitance, gate side as p. */
	double vprev[2], iprev[2];
	int br;                   /* V, L: index of the branch-current unknown */
	double w, l;              /* M: metres */
	char model[NAMELEN];
	int mod;                  /* index into models */
	/* M at the last DC load. id is into the declared drain; cgs, cgd are to the declared source and drain. */
	double id, gm, gds;       /* A, A/V, A/V */
	double cgs, cgd;          /* F */
	int rev;                  /* drain and source act swapped */
} Elem;

static Elem *elems;
static int nelems;
static Model *models;
static int nmodels;
static char (*nodes)[NAMELEN];   /* nodes[0] is ground */
static int nnodes = 1;

static double complex *A, *b;   /* N x N row-major, and right-hand side */
static int N;

/* .dc src start stop step. With a sweep there is no separate operating point. */
static struct {
	char src[NAMELEN];   /* empty: no sweep */
	double start, stop, step;
	Elem *e;
} dc;

/* .ac dec|lin n fstart fstop */
static struct {
	char type;              /* 'd' or 'l'; 0: no AC analysis */
	int n;                  /* points per decade, or total points for lin */
	double fstart, fstop;   /* Hz */
} ac;

/* .tran tstep tstop: fixed step tstep, s. */
static struct {
	double step, stop;   /* step 0: no transient analysis */
} tran;

static double h;          /* time step of the current .tran solve, s; 0 for DC */
static int trap = 1;      /* trapezoidal integration, else backward Euler (.options method=trap|be) */
static double gshunt;     /* S from every node to ground in DC and transient solves; nonzero only when op() needs it */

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

static int isnum(const char *s)
{
	char *e;

	strtod(s, &e);
	return e != s;
}

static int hasbranch(const Elem *e)
{
	return e->name[0] == 'v' || e->name[0] == 'l';
}

/* .model name nmos|pmos [level=1] [vto=] [kp=] [lambda=] [tox=] [cgso=] [cgdo=] */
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
		else if (!strcmp(tok[i], "tox"))
			m.tox = v;
		else if (!strcmp(tok[i], "cgso"))
			m.cgso = v;
		else if (!strcmp(tok[i], "cgdo"))
			m.cgdo = v;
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
	case 'c':
	case 'l':
		if (nt < 4)
			die("%s: too few fields", e.name);
		e.t[0] = node(tok[1]);
		e.t[1] = node(tok[2]);
		e.val = value(tok[3]);
		if (e.name[0] == 'r' && e.val == 0)
			die("%s: zero resistance", e.name);
		break;
	case 'v':   /* v p n [[dc] value] [ac mag [phase]] [pulse(...) | sin(...)] */
	case 'i':
		if (nt < 4)
			die("%s: too few fields", e.name);
		e.t[0] = node(tok[1]);
		e.t[1] = node(tok[2]);
		for (int i = 3; i < nt; i++) {
			if (!strcmp(tok[i], "dc") && i + 1 < nt) {
				e.val = value(tok[++i]);
			} else if (!strcmp(tok[i], "ac") && i + 1 < nt) {
				double mag = value(tok[++i]), ph = 0;   /* phase in degrees, as in SPICE */
				if (i + 1 < nt && isnum(tok[i + 1]))
					ph = value(tok[++i]);
				e.ac = mag * cexp(I * ph * PI / 180);
			} else if (!strcmp(tok[i], "pulse") || !strcmp(tok[i], "sin")) {
				e.wave = tok[i][0];
				while (i + 1 < nt && e.nwp < 7 && isnum(tok[i + 1]))
					e.wp[e.nwp++] = value(tok[++i]);
				if (e.nwp < (e.wave == 'p' ? 2 : 3))
					die("%s: too few waveform parameters", e.name);
			} else {
				e.val = value(tok[i]);
			}
		}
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
		} else if (!strcmp(tok[0], ".ac")) {
			if (nt < 5 || (strcmp(tok[1], "dec") && strcmp(tok[1], "lin")))
				die(".ac: expected dec|lin n fstart fstop");
			ac.type = tok[1][0];
			ac.n = (int)value(tok[2]);
			ac.fstart = value(tok[3]);
			ac.fstop = value(tok[4]);
			if (ac.n < 1 || ac.fstop < ac.fstart || (ac.type == 'd' && ac.fstart <= 0))
				die(".ac: bad n, fstart or fstop");
		} else if (!strcmp(tok[0], ".tran")) {
			if (nt != 3)
				die(".tran: expected tstep tstop");
			tran.step = value(tok[1]);
			tran.stop = value(tok[2]);
			if (tran.step <= 0 || tran.stop < tran.step)
				die(".tran: bad tstep or tstop");
		} else if (!strcmp(tok[0], ".options") || !strcmp(tok[0], ".option")) {
			for (int i = 1; i < nt; i += 2) {
				if (i + 1 < nt && !strcmp(tok[i], "method") && !strcmp(tok[i + 1], "trap"))
					trap = 1;
				else if (i + 1 < nt && !strcmp(tok[i], "method") && !strcmp(tok[i + 1], "be"))
					trap = 0;
				else
					die("unsupported option %s", tok[i]);
			}
		} else if (tok[0][0] != '.') {   /* other dot lines, such as .op, need nothing */
			element(tok, nt);
		}
	}
	if (!!dc.src[0] + !!ac.type + (tran.step > 0) > 1)
		die("one analysis per netlist: .dc, .ac or .tran");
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
static void stamp(int i, int j, double complex v)
{
	if (i >= 0 && j >= 0)
		A[i * N + j] += v;
}

static void rhs(int i, double complex v)
{
	if (i >= 0)
		b[i] += v;
}

/* Admittance y between unknowns i and j: current i -> j is y (vi - vj). */
static void adm(int i, int j, double complex y)
{
	stamp(i, i, y);
	stamp(j, j, y);
	stamp(i, j, -y);
	stamp(j, i, -y);
}

/* Branch current k flows from i through the element to j; the branch row starts as vi - vj. */
static void branch(int i, int j, int k)
{
	stamp(i, k, 1);
	stamp(j, k, -1);
	stamp(k, i, 1);
	stamp(k, j, -1);
}

/* MOSFET linear part: gds from d to s, and gm (vg - vs) flowing from d to s. */
static void mosstamp(int d, int g, int s, double gm, double gds)
{
	adm(d, s, gds);
	stamp(d, g, gm);
	stamp(d, s, -gm);
	stamp(s, g, -gm);
	stamp(s, s, gm);
}

static double volt(const double *x, int i)
{
	return i >= 0 ? x[i] : 0;
}

/*
 * Square-law MOSFET (SPICE level 1 without body effect) in the nmos frame with vds >= 0.
 * Returns id, drain to source, and sets e's gm, gds and intrinsic (Meyer) cgs, cgd.
 * ngspice applies (1 + lambda vds) in both regions; so do we.
 * Gate-to-body capacitance is left out: the body is not modelled.
 */
static double mos(Elem *e, const Model *m, double vgs, double vds)
{
	double beta = m->kp * e->w / e->l, vov = vgs - m->pol * m->vto, cl = 1 + m->lambda * vds;
	double c = m->tox > 0 ? 2.0 / 3 * EPSOX / m->tox * e->w * e->l : 0;   /* 2/3 Cox W L */
	double id = 0;

	e->gm = e->gds = e->cgs = e->cgd = 0;
	if (vov > 0 && vds < vov) {   /* triode */
		double d = 2 * vov - vds;
		id = beta * (vov - vds / 2) * vds * cl;
		e->gm = beta * vds * cl;
		e->gds = beta * (vov - vds) * cl + beta * (vov - vds / 2) * vds * m->lambda;
		e->cgs = c * (1 - (vov - vds) * (vov - vds) / (d * d));
		e->cgd = c * (1 - vov * vov / (d * d));
	} else if (vov > 0) {         /* saturation */
		id = beta / 2 * vov * vov * cl;
		e->gm = beta * vov * cl;
		e->gds = beta / 2 * vov * vov * m->lambda;
		e->cgs = c;
	}
	return id;
}

/*
 * Current through capacitor c (F) at voltage v over one transient step, from its last accepted state;
 * 0 at the op (h == 0). Backward Euler i = c/h (v - vprev); trapezoidal i = 2c/h (v - vprev) - iprev.
 */
static double capcur(double c, double v, double vprev, double iprev)
{
	return h > 0 ? (trap ? 2 : 1) * c / h * (v - vprev) - (trap ? iprev : 0) : 0;
}

/* That capacitor from unknown i to j as a companion: conductance (trap ? 2 : 1) c/h plus its current at v = 0. */
static void capstamp(int i, int j, double c, double vprev, double iprev)
{
	double ieq = capcur(c, 0, vprev, iprev);

	adm(i, j, (trap ? 2 : 1) * c / h);
	rhs(i, -ieq);
	rhs(j, ieq);
}

/*
 * Newton companion of a MOSFET at x: id ~ id0 + gm (vgs - vgs0) + gds (vds - vds0),
 * i.e. the linear part plus a constant current. Also records the gate capacitances at x;
 * in transient they become companions too, with the capacitance of the present iterate.
 */
static void mosload(Elem *e, const double *x)
{
	const Model *m = &models[e->mod];

	/* Level 1 is symmetric: the source is whichever of d, s is lower in the nmos frame. */
	e->rev = m->pol * (volt(x, e->t[0] - 1) - volt(x, e->t[2] - 1)) < 0;
	int d = e->t[e->rev ? 2 : 0] - 1, g = e->t[1] - 1, s = e->t[e->rev ? 0 : 2] - 1;
	double vgs = volt(x, g) - volt(x, s), vds = volt(x, d) - volt(x, s);
	double id = m->pol * mos(e, m, m->pol * vgs, m->pol * vds);   /* into d; derivatives gm, gds either polarity */
	mosstamp(d, g, s, e->gm, e->gds);
	double ieq = id - e->gm * vgs - e->gds * vds;
	rhs(d, -ieq);
	rhs(s, ieq);
	e->id = e->rev ? -id : id;
	if (e->rev) {   /* intrinsic caps follow the acting terminals; overlap stays with the declared ones, as in ngspice */
		double t = e->cgs;
		e->cgs = e->cgd;
		e->cgd = t;
	}
	e->cgs += m->cgso * e->w;
	e->cgd += m->cgdo * e->w;
	if (h > 0) {
		capstamp(g, e->t[2] - 1, e->cgs, e->vprev[0], e->iprev[0]);
		capstamp(g, e->t[0] - 1, e->cgd, e->vprev[1], e->iprev[1]);
	}
}

/*
 * Stamp the circuit into A and b.
 * x != NULL, h == 0: DC, linearised at x for Newton. w is 0, so capacitors are open and inductors short.
 * x != NULL, h > 0: one transient step of size h; C and L are companions built from their last accepted state.
 * x == NULL: AC small-signal at w (rad/s) around the op held in the MOSFETs; sources give only their phasors.
 * The inductor companion: backward Euler v = L/h (i - iprev); trapezoidal v = 2L/h (i - iprev) - vprev.
 */
static void load(const double *x, double w)
{
	memset(A, 0, (size_t)N * N * sizeof *A);
	memset(b, 0, N * sizeof *b);
	for (int i = 0; x && i < nnodes - 1; i++)
		stamp(i, i, gshunt);
	for (int k = 0; k < nelems; k++) {
		Elem *e = &elems[k];
		int p = e->t[0] - 1, q = e->t[1] - 1;
		double complex src = x ? e->val : e->ac;
		switch (e->name[0]) {
		case 'r':
			adm(p, q, 1 / e->val);
			break;
		case 'c':
			if (x && h > 0)
				capstamp(p, q, e->val, e->vprev[0], e->iprev[0]);
			else
				adm(p, q, I * w * e->val);
			break;
		case 'l':   /* vp - vq - z i = rhs, z = jwL, or the companion's resistance */
			branch(p, q, e->br);
			if (x && h > 0) {
				double r = (trap ? 2 : 1) * e->val / h;
				stamp(e->br, e->br, -r);
				b[e->br] = -r * e->iprev[0] - (trap ? e->vprev[0] : 0);
			} else {
				stamp(e->br, e->br, -I * w * e->val);
			}
			break;
		case 'v':   /* vp - vq = V */
			branch(p, q, e->br);
			b[e->br] = src;
			break;
		case 'i':   /* current flows from p through the source to q */
			rhs(p, -src);
			rhs(q, src);
			break;
		case 'm':
			if (x) {
				mosload(e, x);
			} else {
				int d = e->t[0] - 1, g = e->t[1] - 1, s = e->t[2] - 1;
				mosstamp(e->rev ? s : d, g, e->rev ? d : s, e->gm, e->gds);
				adm(g, s, I * w * e->cgs);
				adm(g, d, I * w * e->cgd);
			}
			break;
		}
	}
}

/*
 * Solve A x = b (n x n, row-major) by Gaussian elimination with partial pivoting.
 * A and b are overwritten; x is left in b. Returns -1 if A is singular.
 */
static int solve(int n, double complex *A, double complex *b)
{
	for (int k = 0; k < n; k++) {
		int p = k;
		for (int i = k + 1; i < n; i++)
			if (cabs(A[i * n + k]) > cabs(A[p * n + k]))
				p = i;
		/* ngspice's absolute pivot tolerance: below it the matrix is singular. It sits under gmin (1e-12 S),
		   so a node held only by gmin still solves. */
		if (cabs(A[p * n + k]) < 1e-13)
			return -1;
		if (p != k) {
			for (int j = k; j < n; j++) {
				double complex t = A[k * n + j];
				A[k * n + j] = A[p * n + j];
				A[p * n + j] = t;
			}
			double complex t = b[k];
			b[k] = b[p];
			b[p] = t;
		}
		for (int i = k + 1; i < n; i++) {
			double complex f = A[i * n + k] / A[k * n + k];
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

/*
 * Newton iteration from x. Returns 0 with x the solution and devices holding their op at x,
 * SINGULAR, or NOCONV after MAXITER iterations; on failure x is left wherever Newton got to.
 */
enum { SINGULAR = 1, NOCONV };

static int newton(double *x)
{
	for (int it = 0; it < MAXITER; it++) {
		load(x, 0);
		if (solve(N, A, b))
			return SINGULAR;
		int done = 1;
		for (int i = 0; i < N; i++) {
			double v = creal(b[i]);
			if (!(fabs(v - x[i]) <= RELTOL * fmax(fabs(v), fabs(x[i])) + ABSTOL))   /* NaN fails too */
				done = 0;
			x[i] = v;
		}
		if (done) {
			load(x, 0);
			return 0;
		}
	}
	return NOCONV;
}

/*
 * DC solution from x: plain Newton, else gmin stepping. gshunt from every node to ground steps from
 * 1e-3 S down to 1e-12 S by decades, each solve starting from the last, then is removed for an exact answer.
 * A node with no DC path is singular without gshunt, so it keeps ngspice's gmin of 1e-12 S.
 */
static void op(double *x)
{
	static double *x0;   /* the starting point, then the last gmin-stepped solution */
	int r;

	x0 = realloc(x0, N * sizeof *x0);
	memcpy(x0, x, N * sizeof *x);
	gshunt = 0;
	if (newton(x) == 0)
		return;
	memcpy(x, x0, N * sizeof *x);
	for (int k = 3; k <= 12; k++) {
		gshunt = pow(10, -k);
		if ((r = newton(x)))
			die(r == SINGULAR ? "singular matrix: loop of voltage sources or inductors"
			                  : "no dc convergence, even with gmin stepping");
	}
	memcpy(x0, x, N * sizeof *x);
	gshunt = 0;
	if (newton(x) == 0)
		return;
	fputs("sim: warning: a node has no dc path; 1e-12 S to ground holds it\n", stderr);
	memcpy(x, x0, N * sizeof *x);
	gshunt = 1e-12;
	newton(x);   /* converged from here a moment ago; this restores the devices' op */
}

/*
 * Source value at t (s). Missing PULSE times default as in SPICE: td 0, tr and tf tstep, pw and per tstop.
 * pulse(v1 v2 [td [tr [tf [pw [per]]]]]), sin(vo va freq [td [theta]]).
 */
static double wave(const Elem *e, double t)
{
	const double *p = e->wp;
	int n = e->nwp;

	if (e->wave == 's') {
		double td = n > 3 ? p[3] : 0, theta = n > 4 ? p[4] : 0;
		if (t < td)
			return p[0];
		return p[0] + p[1] * exp(-(t - td) * theta) * sin(2 * PI * p[2] * (t - td));
	}
	double td = n > 2 ? p[2] : 0, tr = n > 3 ? p[3] : tran.step, tf = n > 4 ? p[4] : tran.step;
	double pw = n > 5 ? p[5] : tran.stop, per = n > 6 ? p[6] : tran.stop, u = t - td;
	if (u < 0)
		return p[0];
	if (per > 0)
		u = fmod(u, per);
	if (u < tr)
		return p[0] + (p[1] - p[0]) * u / tr;
	if (u < tr + pw)
		return p[1];
	if (u < tr + pw + tf)
		return p[1] + (p[0] - p[1]) * (u - tr - pw) / tf;
	return p[0];
}

/* Record x as the last accepted time point. With h == 0 (the op at t = 0) capacitors carry no current. */
static void accept(const double *x)
{
	for (int k = 0; k < nelems; k++) {
		Elem *e = &elems[k];
		double v = volt(x, e->t[0] - 1) - volt(x, e->t[1] - 1);
		if (e->name[0] == 'c') {
			e->iprev[0] = capcur(e->val, v, e->vprev[0], e->iprev[0]);
			e->vprev[0] = v;
		} else if (e->name[0] == 'l') {
			e->iprev[0] = x[e->br];
			e->vprev[0] = v;
		} else if (e->name[0] == 'm') {
			double cap[2] = {e->cgs, e->cgd};
			for (int j = 0; j < 2; j++) {   /* gate to the declared source, then to the declared drain */
				double vc = volt(x, e->t[1] - 1) - volt(x, e->t[j ? 0 : 2] - 1);
				e->iprev[j] = capcur(cap[j], vc, e->vprev[j], e->iprev[j]);
				e->vprev[j] = vc;
			}
		}
	}
}

static const char *sep;   /* "" before a row's first cell, "," after */

static void cell(const char *name, double v, int names)
{
	fputs(sep, stdout);
	if (names)
		fputs(name, stdout);
	else
		printf("%.15g", v);
	sep = ",";
}

/* One DC or transient row, led by column col = v unless col is NULL: names when x is NULL, else values at x. */
static void dcrow(const char *col, double v, const double *x)
{
	char s[NAMELEN + 8];

	sep = "";
	if (col)
		cell(col, v, !x);
	for (int i = 1; i < nnodes; i++) {
		snprintf(s, sizeof s, "v(%s)", nodes[i]);
		cell(s, x ? x[i - 1] : 0, !x);
	}
	for (int k = 0; k < nelems; k++) {
		Elem *e = &elems[k];
		if (!hasbranch(e))
			continue;
		snprintf(s, sizeof s, "i(%s)", e->name);
		cell(s, x ? x[e->br] : 0, !x);
	}
	for (int k = 0; k < nelems; k++) {
		Elem *e = &elems[k];
		if (e->name[0] != 'm')
			continue;
		snprintf(s, sizeof s, "@%s[id]", e->name);
		cell(s, e->id, !x);
		snprintf(s, sizeof s, "@%s[gm]", e->name);
		cell(s, e->gm, !x);
		snprintf(s, sizeof s, "@%s[gds]", e->name);
		cell(s, e->gds, !x);
		snprintf(s, sizeof s, "@%s[cgs]", e->name);
		cell(s, e->cgs, !x);
		snprintf(s, sizeof s, "@%s[cgd]", e->name);
		cell(s, e->cgd, !x);
	}
	putchar('\n');
}

/* One AC row at f (Hz): the column names when x is NULL, else magnitude and phase of x. */
static void acrow(double f, const double complex *x)
{
	char s[NAMELEN + 8];

	sep = "";
	cell("frequency", f, !x);
	for (int i = 1; i < nnodes; i++) {
		snprintf(s, sizeof s, "vm(%s)", nodes[i]);
		cell(s, x ? cabs(x[i - 1]) : 0, !x);
		snprintf(s, sizeof s, "vp(%s)", nodes[i]);
		cell(s, x ? carg(x[i - 1]) : 0, !x);
	}
	for (int k = 0; k < nelems; k++) {
		Elem *e = &elems[k];
		if (!hasbranch(e))
			continue;
		snprintf(s, sizeof s, "im(%s)", e->name);
		cell(s, x ? cabs(x[e->br]) : 0, !x);
		snprintf(s, sizeof s, "ip(%s)", e->name);
		cell(s, x ? carg(x[e->br]) : 0, !x);
	}
	putchar('\n');
}

int main(int argc, char **argv)
{
	FILE *f = argc > 1 ? fopen(argv[1], "r") : stdin;

	if (!f)
		die("cannot open %s", argv[1]);
	parse(f);

	N = nnodes - 1;
	for (int k = 0; k < nelems; k++)
		if (hasbranch(&elems[k]))
			elems[k].br = N++;
	A = malloc((size_t)N * N * sizeof *A);
	b = malloc(N * sizeof *b);
	double *x = calloc(N, sizeof *x);   /* Newton starts from all zeros */

	if (ac.type) {
		op(x);   /* the operating point the small-signal circuit is linearised around */
		int npts = ac.n;
		if (ac.type == 'd')   /* the small margin keeps fstop as the last point despite rounding */
			npts = (int)floor(log10(ac.fstop / ac.fstart) * ac.n + 1e-9) + 1;
		acrow(0, NULL);
		for (int k = 0; k < npts; k++) {
			double f = ac.type == 'd' ? ac.fstart * pow(10, (double)k / ac.n)
			         : ac.fstart + k * (ac.fstop - ac.fstart) / (npts > 1 ? npts - 1 : 1);
			load(NULL, 2 * PI * f);
			if (solve(N, A, b))
				die("singular matrix at %g Hz", f);
			acrow(f, b);
		}
		return 0;
	}
	if (tran.step > 0) {
		for (int k = 0; k < nelems; k++)
			if (elems[k].wave)
				elems[k].val = wave(&elems[k], 0);
		op(x);   /* the op at t = 0 is the initial state; any gshunt it needed stays for the run */
		accept(x);
		dcrow("time", 0, NULL);
		dcrow("time", 0, x);
		h = tran.step;
		int npts = (int)floor(tran.stop / tran.step + 1e-9);
		for (int n = 1; n <= npts; n++) {
			double t = n * h;   /* not accumulated, so error does not grow along the run */
			for (int k = 0; k < nelems; k++)
				if (elems[k].wave)
					elems[k].val = wave(&elems[k], t);
			if (newton(x))   /* starts from the previous time point */
				die("no convergence at t = %g s", t);
			accept(x);
			dcrow("time", t, x);
		}
		return 0;
	}
	if (!dc.e) {
		op(x);
		dcrow(NULL, 0, NULL);
		dcrow(NULL, 0, x);
		return 0;
	}
	if (dc.step == 0)
		die(".dc: zero step");
	/* The small margin keeps stop as the last point despite rounding in (stop - start) / step. */
	int npts = (int)floor((dc.stop - dc.start) / dc.step + 1e-9) + 1;
	if (npts < 1)
		die(".dc: step points away from stop");
	dcrow(dc.e->name, 0, NULL);
	for (int k = 0; k < npts; k++) {
		dc.e->val = dc.start + k * dc.step;   /* not accumulated, so error does not grow along the sweep */
		op(x);   /* each point starts from the previous point's solution */
		dcrow(dc.e->name, dc.e->val, x);
	}
	return 0;
}
