/*
 * Reading netlists: files, lines, tokens, then elements, models, analyses and options.
 *
 * file -> physical lines -> '+' lines joined -> logical line -> tokens
 *      -> .include f / .lib f section: that file, read the same way
 *      -> anything else: one statement
 */
#include <ctype.h>
#include <stdlib.h>
#include <string.h>
#include "sim.h"

#define MAXTOK 2048   /* fields per logical line; a BSIM4 model card has several hundred */
#define MAXDEPTH 32   /* nested .include and .lib */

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

int hasbranch(const Elem *e)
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
void parse(FILE *f, const char *name)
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
