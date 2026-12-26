/*
 * Solving the circuit, and writing the results as CSV.
 *
 * op:    [stamp circuit linearised at x -> solve -> x]* by Newton, with gmin stepping if needed -> one row
 * .dc:   one op per sweep point, starting from the previous one -> one row each
 * .ac:   op, then one complex solve per frequency around it -> one row each
 * .tran: op at t = 0, then one Newton solve per time step (adaptive, or fixed by option) -> one row every tstep
 *
 * Output: a header of column names, then the rows.
 * DC and transient columns: [sweep source or time,] v(node)..., i(branch)...,
 *                           @m[id], @m[gm], @m[gds], @m[cgs], @m[cgd]...
 * AC columns: frequency, vm(node), vp(node)..., im(branch), ip(branch)...
 *             magnitude and phase in radians, named as in ngspice.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "sim.h"

#define MAXITER 100
/* Far tighter than SPICE's 1e-3 so tests can demand 1e-9 against exact answers.
   Newton converges quadratically, so the extra iterations are few. */
#define RELTOL 1e-9
#define ABSTOL 1e-12
/* Adaptive .tran: local truncation error allowed per step, relative plus absolute (V or A). */
#define LTERTOL 1e-6
#define LTEATOL 1e-9

double h;
static int trap = 1;      /* the present step is trapezoidal, else backward Euler */
static double gshunt;     /* S from every node to ground in DC and transient solves; nonzero only when op() needs it */

double volt(const double *x, int i)
{
	return i >= 0 ? x[i] : 0;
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
void capstamp(int i, int j, double c, double vprev, double iprev)
{
	double ieq = capcur(c, 0, vprev, iprev);

	adm(i, j, (trap ? 2 : 1) * c / h);
	rhs(i, -ieq);
	rhs(j, ieq);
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
			if (x)
				mosload(e, x);
			else
				mosac(e, w);
			break;
		}
	}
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

void runop(double *x)
{
	op(x);
	dcrow(NULL, 0, NULL);
	dcrow(NULL, 0, x);
}

void rundc(double *x)
{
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
}

void runac(double *x)
{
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

/*
 * .tran: the op at t = 0, then steps to tstop with one CSV row every tstep.
 * Fixed: every step is tstep. Adaptive: steps shrink or grow (at most 2x, at most to the next target) to keep the
 * local truncation error within tolerance; rejected steps are retried smaller. Steps land on every output time
 * and every source corner. After a corner the history restarts and the first step is backward Euler, which
 * stops trapezoidal ringing on abrupt edges.
 */
void runtran(double *x)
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
