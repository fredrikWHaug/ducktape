/*
 * Parameters and expressions.
 *
 * expr  = term {('+' | '-') term}
 * term  = unary {('*' | '/') unary}
 * unary = ('-' | '+') unary | power
 * power = atom [('^' | '**') unary]          so -2^2 = -4 and 2^3^2 = 2^9
 * atom  = number | name | name '(' expr {',' expr} ')' | '(' expr ')' | '"' expr '"'
 *
 * Names are parameters, defined anywhere in the netlist, or the functions sqrt exp log abs tanh cosh floor, min max pow pwr, agauss.
 * log is natural, as in ngspice.
 */
#include <ctype.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "sim.h"

/*
 * Innermost scope last: params[base ..] belong to the subcircuit instance being expanded, if any. A parameter
 * defined by defparam() keeps its expression until first used, so it may use parameters defined after it.
 * scope is the base of the scope it was defined in; it sees only parameters whose scope is at most that.
 */
static struct {
	char *name, *expr;   /* expr is NULL once v holds the value */
	double v;
	int scope, busy;     /* busy while expr is being evaluated: meeting it again is a cycle */
} *params;
static int nparams, base;

static const char *p, *whole;   /* the parse position, and the expression for messages */

/* SPICE number at s with optional scale suffix: 1k, 4.7u, 2meg; further letters are ignored (10kohm).
   *end is set past it; *end == s when s does not start with a number. */
double number(const char *s, char **end)
{
	double v = strtod(s, end), k = 1;

	if (*end == s)
		return 0;
	switch (**end) {
	case 't': k = 1e12; break;
	case 'g': k = 1e9; break;
	case 'k': k = 1e3; break;
	case 'm': k = strncmp(*end, "meg", 3) ? 1e-3 : 1e6; break;
	case 'u': k = 1e-6; break;
	case 'n': k = 1e-9; break;
	case 'p': k = 1e-12; break;
	case 'f': k = 1e-15; break;
	}
	while (isalpha((unsigned char)**end))
		(*end)++;
	return v * k;
}

/* The slot for name in the innermost scope, emptied. Within one scope a later definition wins, as when a corner
   overrides a default; in an inner scope it shadows the outer one until popscope(). */
static int slot(const char *name)
{
	for (int i = base; i < nparams; i++)
		if (!strcmp(params[i].name, name)) {
			free(params[i].expr);
			params[i].expr = NULL;
			return i;
		}
	params = realloc(params, (nparams + 1) * sizeof *params);
	params[nparams].name = strcpy(malloc(strlen(name) + 1), name);
	params[nparams].expr = NULL;
	params[nparams].scope = base;
	params[nparams].busy = 0;
	return nparams++;
}

void setparam(const char *name, double v)
{
	int i = slot(name);   /* before indexing: slot() may move params */

	params[i].v = v;
}

/* name = expression s, evaluated when first used. */
void defparam(const char *name, const char *s)
{
	int i = slot(name);

	params[i].expr = strcpy(malloc(strlen(s) + 1), s);
}

/* Open a scope; pass the result to popscope() to close it and drop everything defined in it. */
int pushscope(void)
{
	int outer = base;

	base = nparams;
	return outer;
}

void popscope(int outer)
{
	while (nparams > base) {
		nparams--;
		free(params[nparams].name);
		free(params[nparams].expr);
	}
	base = outer;
}

static void fail(const char *why)
{
	die("expression '%s': %s", whole, why);
}

static void skip(void)
{
	p += strspn(p, " \t");
}

static double expr(void);
static double unary(void);

static double paramv(int i)
{
	if (params[i].busy)
		die("parameter %s is defined in terms of itself", params[i].name);
	if (params[i].expr) {   /* evaluated where it was defined: in its own scope, not the one using it */
		const char *sp = p, *sw = whole;
		int sb = base;
		params[i].busy = 1;
		base = params[i].scope;
		params[i].v = eval(params[i].expr);
		base = sb, p = sp, whole = sw;
		params[i].busy = 0;
		free(params[i].expr);
		params[i].expr = NULL;
	}
	return params[i].v;
}

/* name(args) for the n-character name at b, with the parenthesis already passed. */
static double call(const char *b, int n)
{
	double a[3];
	int na = 0;

	do {
		if (na == 3)
			fail("too many arguments");
		a[na++] = expr();
		skip();
	} while (*p == ',' && p++);
	if (*p++ != ')')
		fail("expected ')'");
	char f[8] = "";
	if (n < (int)sizeof f)
		memcpy(f, b, n), f[n] = 0;
	if (na == 1 && !strcmp(f, "sqrt")) return sqrt(a[0]);
	if (na == 1 && !strcmp(f, "exp")) return exp(a[0]);
	if (na == 1 && !strcmp(f, "log")) return log(a[0]);
	if (na == 1 && !strcmp(f, "abs")) return fabs(a[0]);
	if (na == 1 && !strcmp(f, "tanh")) return tanh(a[0]);
	if (na == 1 && !strcmp(f, "cosh")) return cosh(a[0]);
	if (na == 1 && !strcmp(f, "floor")) return floor(a[0]);
	if (na == 2 && !strcmp(f, "min")) return fmin(a[0], a[1]);
	if (na == 2 && !strcmp(f, "max")) return fmax(a[0], a[1]);
	if (na == 2 && !strcmp(f, "pow")) return pow(a[0], a[1]);
	if (na == 2 && !strcmp(f, "pwr")) return copysign(pow(fabs(a[0]), a[1]), a[0]);
	/* agauss(nominal, variation, sigmas) is a Monte Carlo draw; until Monte Carlo exists it is the nominal. */
	if (na == 3 && !strcmp(f, "agauss")) return a[0];
	fail("unknown function, or wrong number of arguments");
	return 0;
}

static double atom(void)
{
	skip();
	if (*p == '(' || *p == '"') {   /* SKY130 writes {"-tol_nfom/2-nfom_dw/2"}: quotes group like parentheses */
		char close = *p++ == '(' ? ')' : '"';
		double v = expr();
		skip();
		if (*p++ != close)
			fail(close == ')' ? "expected ')'" : "expected '\"'");
		return v;
	}
	if (isdigit((unsigned char)*p) || *p == '.') {
		char *e;
		double v = number(p, &e);
		if (e == p)
			fail("bad number");
		p = e;
		return v;
	}
	if (!isalpha((unsigned char)*p) && *p != '_')
		fail(*p ? "unexpected character" : "unexpected end");
	const char *b = p;
	while (isalnum((unsigned char)*p) || *p == '_')
		p++;
	int n = p - b;
	skip();
	if (*p == '(') {
		p++;
		return call(b, n);
	}
	for (int i = nparams - 1; i >= 0; i--)   /* innermost first */
		if (params[i].scope <= base && (int)strlen(params[i].name) == n && !strncmp(params[i].name, b, n))
			return paramv(i);
	die("expression '%s': unknown parameter %.*s", whole, n, b);
	return 0;
}

static double power(void)
{
	double v = atom();

	skip();
	if (*p == '^' || (p[0] == '*' && p[1] == '*')) {
		p += *p == '^' ? 1 : 2;
		return pow(v, unary());
	}
	return v;
}

static double unary(void)
{
	skip();
	if (*p == '-' || *p == '+') {
		int neg = *p++ == '-';
		double v = unary();
		return neg ? -v : v;
	}
	return power();
}

static double term(void)
{
	double v = unary();

	for (;;) {
		skip();
		if (*p == '*' && p[1] != '*')
			p++, v *= unary();
		else if (*p == '/')
			p++, v /= unary();
		else
			return v;
	}
}

static double expr(void)
{
	double v = term();

	for (;;) {
		skip();
		if (*p == '+')
			p++, v += term();
		else if (*p == '-')
			p++, v -= term();
		else
			return v;
	}
}

double eval(const char *s)
{
	whole = p = s;
	double v = expr();
	skip();
	if (*p)
		fail("unexpected character");
	return v;
}
