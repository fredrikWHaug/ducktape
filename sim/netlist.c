/*
 * Reading netlists: files, lines, tokens, then elements, models, analyses and options.
 *
 * file -> physical lines -> '+' lines joined -> logical line -> tokens
 *      -> .include f / .lib f section: that file, read the same way
 *      -> .subckt ... .ends: kept as lines; X instances expand them once everything is read
 *      -> .param: kept as expressions, evaluated when first used
 *      -> anything else: kept as tokens; read as statements, then X lines, once everything is read
 *
 * Nothing is evaluated while files are read, so a value may use a parameter defined further down.
 */
#include <ctype.h>
#include <stdlib.h>
#include <string.h>
#include "sim.h"

#define MAXTOK 2048   /* fields per logical line; a BSIM4 model card has several hundred */
#define MAXDEPTH 32   /* nested .include and .lib, and nested subcircuit instances */

Elem *elems;
int nelems;
Model *models;
int nmodels;
char (*nodes)[NAMELEN];
int nnodes = 1;
struct Dc dc;
struct Ac ac;
struct Tran tran;
int trapopt = 1;
int adaptive = 1;

/* A .subckt definition: its ports, its parameters' defaults as written, and its body as logical lines. */
typedef struct {
	char *name;
	char **port;
	int nport;
	char **pname, **pexpr;
	int nparam;
	char **line;
	int nline;
} Subckt;

static Subckt *subckts;
static int nsubckts;
static Subckt *defining;   /* the .subckt being read, until its .ends */
static char **pending;     /* top-level X lines, expanded once the whole netlist is read */
static int npending;
static struct {            /* top-level statements, read once the whole netlist is read */
	char **tok;
	int nt;
} *later;
static int nlater;

/* The instance being expanded: its path (x1, or x1.x2 when nested), and the outer node each port connects to. */
static struct Ctx {
	const char *path;
	const Subckt *s;
	char **actual;
	struct Ctx *up;
} *ctx;

static char *copyn(const char *s, size_t n)
{
	char *c = malloc(n + 1);

	memcpy(c, s, n);
	c[n] = 0;
	return c;
}

static char *copy(const char *s)
{
	return copyn(s, strlen(s));
}

static void freev(char **v, int n)
{
	while (n > 0)
		free(v[--n]);
	free(v);
}

/* The global name of node s as written here: inside an instance, a port is the outer node it connects to, and
   any other node but ground is the instance's own, named path.s. */
static const char *nodename(const char *s, char *buf)
{
	if (!ctx || !strcmp(s, "0") || !strcmp(s, "gnd"))
		return s;
	for (int i = 0; i < ctx->s->nport; i++)
		if (!strcmp(ctx->s->port[i], s))
			return ctx->actual[i];
	if (snprintf(buf, NAMELEN, "%s.%s", ctx->path, s) >= NAMELEN)
		die("node name %s.%s is too long", ctx->path, s);
	return buf;
}

static int node(const char *s)
{
	char buf[NAMELEN];

	s = nodename(s, buf);
	if (!strcmp(s, "0") || !strcmp(s, "gnd"))
		return 0;
	for (int i = 1; i < nnodes; i++)
		if (!strcmp(nodes[i], s))
			return i;
	if (strlen(s) >= NAMELEN)
		die("node name %s is too long", s);
	nodes = realloc(nodes, (nnodes + 1) * sizeof *nodes);
	strcpy(nodes[nnodes], s);
	return nnodes++;
}

/* An expression in {}, '' or "", the three ways SPICE netlists write one. */
static int braced(const char *s)
{
	size_t n = strlen(s);

	return n >= 2 && ((s[0] == '{' && s[n - 1] == '}') || ((s[0] == '\'' || s[0] == '"') && s[n - 1] == s[0]));
}

/*
 * A value: a SPICE number (1k, 4.7u, 2meg; trailing letters ignored, 10kohm), an expression in {}, '' or "",
 * or a bare expression such as a parameter name (tc1r=tc1rsgpu, as SKY130 writes model cards).
 */
static double value(const char *s)
{
	char *e;
	double v;

	if (braced(s)) {
		e = copy(s + 1);
		e[strlen(e) - 1] = 0;
		v = eval(e);
		free(e);
		return v;
	}
	v = number(s, &e);
	return e == s || *e ? eval(s) : v;   /* not wholly a number: 2*rsn is an expression, not 2 */
}

static int isnum(const char *s)
{
	char *e;

	number(s, &e);
	return e != s || braced(s);
}

int hasbranch(const Elem *e)
{
	return e->name[0] == 'v' || e->name[0] == 'l';
}

/*
 * .model name type [p = value ...]. Every parameter is kept. A level-1 nmos or pmos is the square-law device, and
 * may only use that device's parameters; any other card (BSIM4, diodes, ...) waits for its device, and a device
 * using it is an error until then.
 */
static void model(char **tok, int nt)
{
	Model m = {.level = 1, .vto = 0, .kp = 2e-5, .lambda = 0};   /* SPICE level 1 defaults */

	if (nt < 3)
		die(".model: too few fields");
	snprintf(m.name, NAMELEN, "%s", tok[1]);
	snprintf(m.type, sizeof m.type, "%s", tok[2]);
	m.pol = !strcmp(m.type, "nmos") ? 1 : !strcmp(m.type, "pmos") ? -1 : 0;
	m.pname = malloc((nt / 2) * sizeof *m.pname);
	m.pval = malloc((nt / 2) * sizeof *m.pval);
	for (int i = 3; i < nt; i += 2) {
		if (i + 1 == nt)
			die("%s: %s has no value", m.name, tok[i]);
		m.pname[m.np] = copy(tok[i]);
		m.pval[m.np] = value(tok[i + 1]);
		if (!strcmp(tok[i], "level"))
			m.level = m.pval[m.np];
		m.np++;
	}
	for (int i = 0; m.pol && m.level == 1 && i < m.np; i++) {
		const char *p = m.pname[i];
		double v = m.pval[i];
		if (!strcmp(p, "vto"))
			m.vto = v;
		else if (!strcmp(p, "kp"))
			m.kp = v;
		else if (!strcmp(p, "lambda"))
			m.lambda = v;
		else if (!strcmp(p, "tox"))
			m.tox = v;
		else if (!strcmp(p, "cgso"))
			m.cgso = v;
		else if (!strcmp(p, "cgdo"))
			m.cgdo = v;
		else if (strcmp(p, "level"))
			die("%s: unsupported level-1 parameter %s", m.name, p);
	}
	models = realloc(models, (nmodels + 1) * sizeof *models);
	models[nmodels++] = m;
}

static void element(char **tok, int nt)
{
	Elem e = {0};
	int n = ctx ? snprintf(e.name, NAMELEN, "%c.%s.%s", tok[0][0], ctx->path, tok[0])   /* ngspice's r.x1.r1 */
	            : snprintf(e.name, NAMELEN, "%s", tok[0]);

	if (n >= NAMELEN)
		die("element name %s is too long", tok[0]);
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

/* The next '=' in s outside {}, '' and parentheses, or NULL. */
static char *nexteq(char *s)
{
	int depth = 0, quote = 0;

	for (; *s; s++) {
		if (*s == '\'')
			quote = !quote;
		else if (!quote && (*s == '(' || *s == '{'))
			depth++;
		else if (!quote && (*s == ')' || *s == '}'))
			depth--;
		else if (!quote && !depth && *s == '=')
			return s;
	}
	return NULL;
}

/*
 * The assignments "a = expr b = expr ..." in s, as new strings in *name and *expr; returns how many.
 * Each name is the word before an '=' outside {}, '' and parentheses; its expression runs to the next name.
 */
static int assigns(char *s, char ***name, char ***expr, const char *file)
{
	char *eq = nexteq(s);
	int n = 0;

	*name = *expr = NULL;
	while (eq) {
		char *ne = eq, *nb, *next = nexteq(eq + 1), *x = eq + 1, *end, *t;
		while (ne > s && isspace((unsigned char)ne[-1]))
			ne--;
		for (nb = ne; nb > s && !isspace((unsigned char)nb[-1]); nb--)
			;
		if (nb == ne)
			die("%s: no name before '='", file);
		end = next ? next : x + strlen(x);
		while (next && end > x && isspace((unsigned char)end[-1]))   /* back over the next name */
			end--;
		while (next && end > x && !isspace((unsigned char)end[-1]))
			end--;
		x += strspn(x, " \t");
		for (t = end; t > x && isspace((unsigned char)t[-1]); t--)
			;
		*name = realloc(*name, (n + 1) * sizeof **name);
		*expr = realloc(*expr, (n + 1) * sizeof **expr);
		(*name)[n] = copyn(nb, ne - nb);
		(*expr)[n++] = copyn(x, t - x);
		s = end;
		eq = next;
	}
	return n;
}

/* The value of an assignment's expression, bare or in {} or ''. */
static double paramval(const char *x)
{
	return braced(x) ? value(x) : eval(x);
}

/* name = x, an assignment's expression, to be evaluated when first used. */
static void def(const char *name, const char *x)
{
	char *e = braced(x) ? copyn(x + 1, strlen(x) - 2) : copy(x);

	defparam(name, e);
	free(e);
}

/* .param a = expr [b = expr ...], given what follows ".param". */
static void params(char *s, const char *file)
{
	char **name, **expr;
	int n = assigns(s, &name, &expr, file);

	if (n == 0)
		die("%s: .param without '='", file);
	for (int i = 0; i < n; i++)
		def(name[i], expr[i]);
	freev(name, n);
	freev(expr, n);
}

/*
 * The words of a .subckt or X line before its assignments, into w; returns how many. *rest is set to the
 * assignments, which start at the word before the first '=' outside {}, '' and parentheses. A "params:" word
 * is dropped, as ngspice allows it. The line is cut in place.
 */
static int words(char *s, char **w, char **rest, const char *file)
{
	char *eq = nexteq(s), *r = s + strlen(s);
	int n = 0;

	if (eq) {
		for (r = eq; r > s && isspace((unsigned char)r[-1]); r--)
			;
		while (r > s && !isspace((unsigned char)r[-1]))
			r--;
		if (r == s)
			die("%s: no name before '='", file);
		r[-1] = 0;   /* the blank before the first name */
	}
	*rest = r;
	for (char *t = s; *(t += strspn(t, " \t\r()"));) {
		char *e = t + strcspn(t, " \t\r()");
		int last = !*e;
		*e = 0;
		if (strcmp(t, "params:")) {
			if (n == MAXTOK)
				die("%s: a line has more than %d fields", file, MAXTOK);
			w[n++] = t;
		}
		if (last)
			break;
		t = e + 1;
	}
	return n;
}

/* .subckt name ports... [params:] [p = default ...]: record a definition until its .ends. */
static void define(char *line, const char *file)
{
	char *w[MAXTOK], *rest;
	int n = words(line, w, &rest, file);

	if (n < 2)
		die("%s: .subckt without a name", file);
	subckts = realloc(subckts, (nsubckts + 1) * sizeof *subckts);
	Subckt *s = &subckts[nsubckts++];
	s->name = copy(w[1]);
	s->nport = n - 2;
	s->port = malloc(s->nport * sizeof *s->port);
	for (int i = 0; i < s->nport; i++)
		s->port[i] = copy(w[i + 2]);
	s->nparam = assigns(rest, &s->pname, &s->pexpr, file);
	s->line = NULL;
	s->nline = 0;
	defining = s;
}

static int logical(char *line, const char *name, const char *section, int *active, int depth);

/*
 * x name nodes... sub [p = expr ...]: expand subcircuit sub here. Its ports take the instance's nodes. Its
 * parameters take the instance's values, evaluated out here, or else their defaults, evaluated inside; they
 * live in a scope of their own, together with any .param in the body.
 */
static void instance(char *line, const char *file, int depth)
{
	char *w[MAXTOK], *rest, **pname, **pexpr, buf[NAMELEN], path[NAMELEN];
	int n = words(line, w, &rest, file), np = assigns(rest, &pname, &pexpr, file);
	const Subckt *s = NULL;

	if (n < 2)
		die("%s: instance without a subcircuit", file);
	for (int i = nsubckts - 1; i >= 0 && !s; i--)   /* a later definition wins */
		if (!strcmp(subckts[i].name, w[n - 1]))
			s = &subckts[i];
	if (!s)
		die("%s: no subcircuit %s", w[0], w[n - 1]);
	if (n - 2 != s->nport)
		die("%s: %s has %d ports, not %d", w[0], s->name, s->nport, n - 2);
	if (depth == MAXDEPTH)
		die("%s: subcircuits nested deeper than %d", w[0], MAXDEPTH);
	if ((ctx ? snprintf(path, NAMELEN, "%s.%s", ctx->path, w[0]) : snprintf(path, NAMELEN, "%s", w[0])) >= NAMELEN)
		die("%s: instance path too long", w[0]);
	char **actual = malloc(s->nport * sizeof *actual);
	for (int i = 0; i < s->nport; i++)
		actual[i] = copy(nodename(w[i + 1], buf));
	double *v = malloc(np * sizeof *v);
	for (int j = 0; j < np; j++) {
		int i = 0;
		while (i < s->nparam && strcmp(s->pname[i], pname[j]))
			i++;
		if (i == s->nparam)
			die("%s: %s has no parameter %s", w[0], s->name, pname[j]);
		v[j] = paramval(pexpr[j]);
	}

	int outer = pushscope();
	for (int i = 0; i < s->nparam; i++) {
		int j = np - 1;
		while (j >= 0 && strcmp(pname[j], s->pname[i]))
			j--;
		if (j >= 0)
			setparam(s->pname[i], v[j]);
		else
			def(s->pname[i], s->pexpr[i]);
	}
	struct Ctx c = {path, s, actual, ctx};
	ctx = &c;
	for (int i = 0; i < s->nline; i++) {
		char *l = copy(s->line[i]);   /* logical() cuts its line up */
		int active = 1;
		logical(l, s->name, NULL, &active, depth + 1);
		free(l);
	}
	ctx = c.up;
	popscope(outer);
	freev(actual, s->nport);
	freev(pname, np);
	freev(pexpr, np);
	free(v);
}

/* Whether the first word of w is k. */
static int iskw(const char *w, const char *k)
{
	size_t n = strlen(k);

	return !strncmp(w, k, n) && (w[n] == 0 || isspace((unsigned char)w[n]));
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
	char *w = line + strspn(line, " \t");

	for (char *c = w; *c && !isspace((unsigned char)*c); c++)   /* the keyword; tok[0] would be lowered anyway */
		*c = tolower((unsigned char)*c);
	if (defining) {   /* a .subckt body is kept as written, except that a .model in it is read now, as global */
		if (iskw(w, ".ends")) {
			defining = NULL;
			return 0;
		}
		if (iskw(w, ".subckt"))
			die("%s: .subckt inside .subckt %s", name, defining->name);
		if (!iskw(w, ".model")) {
			defining->line = realloc(defining->line, (defining->nline + 1) * sizeof *defining->line);
			defining->line[defining->nline++] = copy(w);
			return 0;
		}
	} else if (*active && iskw(w, ".ends")) {
		die("%s: .ends without .subckt", name);
	}
	if (iskw(w, ".param") || iskw(w, ".subckt") || w[0] == 'x') {
		if (!*active)
			return 0;
		for (char *c = w; *c; c++)   /* names and expressions only, no file names: all case-insensitive */
			*c = tolower((unsigned char)*c);
		if (w[0] == 'x' && ctx) {
			instance(w, name, depth);
		} else if (w[0] == 'x') {
			pending = realloc(pending, (npending + 1) * sizeof *pending);
			pending[npending++] = copy(w);
		} else if (w[1] == 's') {
			define(w, name);
		} else {
			params(w + 6, name);
		}
		return 0;
	}
	/* Fields are separated by blanks, '=' and parentheses; an expression in {}, '' or "" stays one field. */
	for (char *s = line; *(s += strspn(s, " \t\r=()"));) {
		if (nt == MAXTOK)
			die("%s: a line has more than %d fields", name, MAXTOK);
		tok[nt++] = s;
		if (*s == '{' || *s == '\'' || *s == '"') {
			char *close = strchr(s + 1, *s == '{' ? '}' : *s);
			if (!close)
				die("%s: unclosed %c", name, *s);
			s = close + 1;
			if (*s && !strchr(" \t\r=()", *s))
				die("%s: text runs on after an expression", name);
		} else {
			s += strcspn(s, " \t\r=()");
		}
		if (*s)
			*s++ = 0;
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
	} else if (ctx) {
		statement(tok, nt);
	} else {
		later = realloc(later, (nlater + 1) * sizeof *later);
		later[nlater].tok = malloc(nt * sizeof *later[nlater].tok);
		for (int i = 0; i < nt; i++)
			later[nlater].tok[i] = copy(tok[i]);
		later[nlater++].nt = nt;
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
		p[strcspn(p, ";")] = 0;   /* ';' starts a comment anywhere in a line, as in ngspice */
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
void parse(FILE *f, const char *name)
{
	if (!getln(f))
		die("empty netlist");
	readfile(f, name, NULL, 0);
	if (defining)
		die("%s: .subckt %s has no .ends", name, defining->name);
	for (int i = 0; i < nlater; i++) {
		statement(later[i].tok, later[i].nt);
		freev(later[i].tok, later[i].nt);
	}
	for (int i = 0; i < npending; i++)
		instance(pending[i], name, 0);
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
		const Model *m = &models[e->mod];
		if (!m->pol)
			die("%s: model %s is a %s, not a mosfet", e->name, m->name, m->type);
		if (m->level != 1)
			die("%s: model %s is level %g; only level 1 simulates so far", e->name, m->name, m->level);
	}
	if (dc.src[0] && !dc.e)
		die(".dc: no voltage or current source %s", dc.src);
}
