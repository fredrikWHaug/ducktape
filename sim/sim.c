/*
 * sim: DC operating point, DC sweep, AC small-signal and transient analysis by modified nodal analysis.
 *
 * netlist -> parse -> op by Newton: [stamp circuit linearised at x -> solve -> x]* -> CSV row
 *                     .dc: one op per sweep point, starting from the previous one -> one row each
 *                     .ac: op, then one complex solve per frequency around it -> one row each
 *                     .tran: op at t = 0, then one Newton solve per time step (adaptive, or fixed by option)
 *                            -> one row every tstep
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
#define MAXTOK 2048   /* fields per logical line; a BSIM4 model card has several hundred */
#define MAXDEPTH 32   /* nested .include and .lib */
#define MAXITER 100
/* Far tighter than SPICE's 1e-3 so tests can demand 1e-9 against exact answers.
   Newton converges quadratically, so the extra iterations are few. */
#define RELTOL 1e-9
#define ABSTOL 1e-12
#define PI 3.14159265358979323846   /* M_PI is not in C99 */
/* Adaptive .tran: local truncation error allowed per step, relative plus absolute (V or A). */
#define LTERTOL 1e-6
#define LTEATOL 1e-9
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
static int trapopt = 1;   /* .options method=trap|be */
static int trap = 1;      /* the present step is trapezoidal, else backward Euler */
static int adaptive = 1;  /* .options step=adaptive|fixed; adaptive by default, as in ngspice */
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

/* One statement, already split into lowercase tokens. */
static void statement(char **tok, int nt)
{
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
			const char *v = i + 1 < nt ? tok[i + 1] : "";
			if (!strcmp(tok[i], "method") && (!strcmp(v, "trap") || !strcmp(v, "be")))
				trapopt = v[0] == 't';
			else if (!strcmp(tok[i], "step") && (!strcmp(v, "fixed") || !strcmp(v, "adaptive")))
				adaptive = v[0] == 'a';
			else
				die("unsupported option %s", tok[i]);
		}
	} else if (tok[0][0] != '.') {   /* other dot lines, such as .op, need nothing */
		element(tok, nt);
	}
}

/* One physical line without its newline, of any length; NULL at end of file. The buffer is reused. */
static char *getln(FILE *f)
{
	static char *s;
	static size_t cap;
	size_t n = 0;
	int c;

	while ((c = getc(f)) != EOF && c != '\n') {
		if (n + 2 > cap)
			s = realloc(s, cap = cap ? 2 * cap : 256);
		s[n++] = c;
	}
	if (c == EOF && n == 0)
		return NULL;
	if (!cap)
		s = realloc(s, cap = 256);
	s[n] = 0;
	return s;
}

static char *copy(const char *s)
{
	return strcpy(malloc(strlen(s) + 1), s);
}

static int readfile(FILE *f, const char *name, const char *section, int depth);

/* Read file p, named relative to the directory of the file from unless absolute; quotes around p are dropped. */
static void include(const char *from, char *p, const char *section, int depth)
{
	size_t n = strlen(p);
	const char *slash = strrchr(from, '/');

	if ((p[0] == '"' || p[0] == '\'') && n >= 2 && p[n - 1] == p[0])
		p[n - 1] = 0, p++;
	if (depth == MAXDEPTH)
		die("%s: includes nested deeper than %d", from, MAXDEPTH);
	n = p[0] == '/' || !slash ? 0 : (size_t)(slash - from) + 1;
	char *path = malloc(n + strlen(p) + 1);
	memcpy(path, from, n);
	strcpy(path + n, p);
	FILE *f = fopen(path, "r");
	if (!f)
		die("%s: cannot open %s", from, path);
	if (!readfile(f, path, section, depth + 1) && section)
		die("%s: no section %s", path, section);
	fclose(f);
	free(path);
}

/*
 * One logical line of the file named name. *active says whether statements here are read: outside a .lib
 * section block when section is NULL, inside the block named section otherwise.
 * Returns 1 when reading the file should stop: at .end, or at the end of the wanted section.
 */
static int logical(char *line, const char *name, const char *section, int *active, int depth)
{
	char *tok[MAXTOK];
	int nt = 0;

	for (char *s = strtok(line, " \t\r=()"); s; s = strtok(NULL, " \t\r=()")) {
		if (nt == MAXTOK)
			die("%s: a line has more than %d fields", name, MAXTOK);
		tok[nt++] = s;
	}
	if (nt == 0)
		return 0;
	for (char *c = tok[0]; *c; c++)
		*c = tolower((unsigned char)*c);
	int inc = !strcmp(tok[0], ".include") || !strcmp(tok[0], ".inc");
	int lib = !strcmp(tok[0], ".lib");
	for (int i = 1; i < nt; i++)   /* SPICE is case-insensitive; file names are not */
		for (char *c = tok[i]; *c && !(i == 1 && (inc || (lib && nt >= 3))); c++)
			*c = tolower((unsigned char)*c);

	if (lib && nt == 2) {   /* a section block starts */
		*active = section ? *active || !strcmp(tok[1], section) : 0;
		return 0;
	}
	if (!strcmp(tok[0], ".endl")) {
		if (section && *active)
			return 1;
		*active = !section;
		return 0;
	}
	if (!*active)
		return 0;
	if (!strcmp(tok[0], ".end"))
		return 1;
	if (inc || lib) {
		if (nt != (inc ? 2 : 3))
			die("%s: expected %s", name, inc ? ".include file" : ".lib file section");
		include(name, tok[1], lib ? tok[2] : NULL, depth);
	} else {
		statement(tok, nt);
	}
	return 0;
}

/*
 * Read the statements of netlist file f, named name. A line starting with '+' continues the previous one;
 * comment and blank lines in between do not break the continuation. section: as in logical().
 * Returns whether the wanted section was found (meaningless when section is NULL).
 */
static int readfile(FILE *f, const char *name, const char *section, int depth)
{
	char *cur = NULL, *p;
	int active = !section, stop = 0;

	while (!stop && (p = getln(f))) {
		p += strspn(p, " \t");
		if (*p == '*' || *p == 0 || *p == '\r')
			continue;
		if (*p == '+') {
			if (!cur)
				die("%s: '+' continues nothing", name);
			cur = realloc(cur, strlen(cur) + strlen(p) + 1);
			strcat(cur, " ");
			strcat(cur, p + 1);
			continue;
		}
		char *next = copy(p);   /* before logical(): an include there reuses getln's buffer */
		if (cur)
			stop = logical(cur, name, section, &active, depth);
		free(cur);
		cur = next;
	}
	if (cur && !stop)
		stop = logical(cur, name, section, &active, depth);
	free(cur);
	return active || stop;   /* in a section, both mean it was entered */
}

/* The netlist in f, named name; its first line is the title, as in SPICE. */
static void parse(FILE *f, const char *name)
{
	if (!getln(f))
		die("empty netlist");
	readfile(f, name, NULL, 0);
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
 * PULSE times (s): pulse(v1 v2 [td [tr [tf [pw [per]]]]]).
 * Missing ones default as in SPICE: td 0, tr and tf tstep, pw and per tstop.
 */
static void pulsetimes(const Elem *e, double *td, double *tr, double *tf, double *pw, double *per)
{
	const double *p = e->wp;
	int n = e->nwp;

	*td = n > 2 ? p[2] : 0;
	*tr = n > 3 ? p[3] : tran.step;
	*tf = n > 4 ? p[4] : tran.step;
	*pw = n > 5 ? p[5] : tran.stop;
	*per = n > 6 ? p[6] : tran.stop;
}

/* Source value at t (s). sin(vo va freq [td [theta]]); PULSE as in pulsetimes(). */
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
	double td, tr, tf, pw, per;
	pulsetimes(e, &td, &tr, &tf, &pw, &per);
	double u = t - td;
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

/* The first source corner after t (s), or tstop. Slopes change abruptly there, so steps land on it. */
static double nextbreak(double t)
{
	double tb = tran.stop, eps = 1e-9 * tran.step;

	for (int k = 0; k < nelems; k++) {
		const Elem *e = &elems[k];
		if (e->wave == 's' && e->nwp > 3 && e->wp[3] > t + eps)
			tb = fmin(tb, e->wp[3]);
		if (e->wave != 'p')
			continue;
		double td, tr, tf, pw, per;
		pulsetimes(e, &td, &tr, &tf, &pw, &per);
		double corner[4] = {0, tr, tr + pw, tr + pw + tf};
		double k0 = per > 0 && t > td ? floor((t - td) / per) : 0;
		for (double c = k0; c <= k0 + 1; c++)   /* this period and the next */
			for (int j = 0; j < 4; j++) {
				double tc = td + c * (per > 0 ? per : 0) + corner[j];
				if (tc > t + eps)
					tb = fmin(tb, tc);
			}
	}
	return tb;
}

static void sources(double t)
{
	for (int k = 0; k < nelems; k++)
		if (elems[k].wave)
			elems[k].val = wave(&elems[k], t);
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

static double *hx[3], ht[3];   /* the last accepted solutions and their times, newest first */
static int nhist;              /* how many of them belong to the present smooth stretch (none cross a corner) */

/*
 * The j-th stored quantity of e at solution x: a capacitor's voltage, an inductor's current, a MOSFET's
 * gate-source (j = 0) and gate-drain (j = 1) voltage. These are what integration approximates, and unlike
 * source currents they cannot jump.
 */
static double state(const Elem *e, int j, const double *x)
{
	if (e->name[0] == 'l')
		return x[e->br];
	if (e->name[0] == 'm')
		return volt(x, e->t[1] - 1) - volt(x, e->t[j ? 0 : 2] - 1);
	return volt(x, e->t[0] - 1) - volt(x, e->t[1] - 1);
}

/*
 * Largest ratio, over all stored quantities, of the local truncation error of a step of size h ending at
 * (tn, x) to its allowed size. Derivatives come from divided differences over x and the history:
 * trapezoidal error h^3/12 q''' with q''' ~ 6 dd3; backward Euler h^2/2 q'' with q'' ~ 2 dd2.
 */
static double lte(const double *x, double tn)
{
	int n = trap ? 4 : 3;   /* points needed: order + 2 */
	double r = 0;

	for (int k = 0; k < nelems; k++) {
		const Elem *e = &elems[k];
		int ns = e->name[0] == 'm' ? 2 : e->name[0] == 'c' || e->name[0] == 'l';
		for (int s = 0; s < ns; s++) {
			double pt[4] = {tn, ht[0], ht[1], ht[2]}, q[4];
			q[0] = state(e, s, x);
			for (int j = 1; j < n; j++)
				q[j] = state(e, s, hx[j - 1]);
			double q1 = fmax(fabs(q[0]), fabs(q[1]));
			for (int d = 1; d < n; d++)
				for (int j = 0; j < n - d; j++)
					q[j] = (q[j] - q[j + 1]) / (pt[j] - pt[j + d]);
			double err = trap ? h * h * h / 2 * fabs(q[0]) : h * h * fabs(q[0]);
			r = fmax(r, err / (LTERTOL * q1 + LTEATOL));
		}
	}
	return r;
}

static void remember(const double *x, double t)
{
	double *oldest = hx[2];

	hx[2] = hx[1], ht[2] = ht[1];
	hx[1] = hx[0], ht[1] = ht[0];
	hx[0] = oldest, ht[0] = t;
	memcpy(hx[0], x, N * sizeof *x);
	nhist = nhist < 3 ? nhist + 1 : 3;
}

static void dcrow(const char *col, double v, const double *x);

/*
 * .tran: the op at t = 0, then steps to tstop with one CSV row every tstep.
 * Fixed: every step is tstep. Adaptive: steps shrink or grow (at most 2x, at most to the next target) to keep the
 * local truncation error within tolerance; rejected steps are retried smaller. Steps land on every output time
 * and every source corner. After a corner the history restarts and the first step is backward Euler, which
 * stops trapezoidal ringing on abrupt edges.
 */
static void transient(double *x)
{
	int nout = (int)floor(tran.stop / tran.step + 1e-9);

	trap = trapopt;
	sources(0);
	op(x);   /* the initial state; any gshunt it needed stays for the run */
	accept(x);
	dcrow("time", 0, NULL);
	dcrow("time", 0, x);
	if (!adaptive) {
		h = tran.step;
		for (int n = 1; n <= nout; n++) {
			double t = n * h;   /* not accumulated, so error does not grow along the run */
			sources(t);
			if (newton(x))   /* starts from the previous time point */
				die("no convergence at t = %g s", t);
			accept(x);
			dcrow("time", t, x);
		}
		return;
	}

	double *xa = malloc(N * sizeof *xa), t = 0, hn = tran.step / 100, tb = nextbreak(0);
	for (int j = 0; j < 3; j++)
		hx[j] = malloc(N * sizeof *hx[j]);
	memcpy(xa, x, N * sizeof *x);
	nhist = 0;
	remember(x, 0);
	for (int iout = 1; iout <= nout;) {
		double tout = iout * tran.step, target = fmin(tout, tb);
		int land = target - t < 1.01 * hn;   /* also avoids leaving a sliver before the target */
		double tn = land ? target : t + hn;
		h = tn - t;
		trap = nhist < 2 ? 0 : trapopt;   /* the first step after a corner is backward Euler */
		memcpy(x, xa, N * sizeof *x);
		sources(tn);
		double r = newton(x) ? HUGE_VAL : nhist >= (trap ? 3 : 2) ? lte(x, tn) : 0;
		if (r > 1) {   /* Newton failed or the error is too large: retry smaller */
			hn = h * (isinf(r) ? 0.125 : fmax(0.1, 0.9 * pow(r, trap ? -1.0 / 3 : -0.5)));
			if (hn < 1e-9 * tran.step)
				die("time step too small at t = %g s", t);
			continue;
		}
		accept(x);
		memcpy(xa, x, N * sizeof *x);
		t = tn;
		remember(x, t);
		hn = h * (r > 0 ? fmin(2, 0.9 * pow(r, trap ? -1.0 / 3 : -0.5)) : 2);
		hn = fmin(hn, tran.step);
		if (land && target == tout)
			dcrow("time", t, x), iout++;
		if (land && target == tb) {
			nhist = 0;
			remember(x, t);
			hn = fmin(hn, tran.step / 100);
			tb = nextbreak(t);
		}
	}
	trap = trapopt;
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
	parse(f, argc > 1 ? argv[1] : "-");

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
		transient(x);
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
