/* The square-law MOSFET: SPICE level 1 without body effect, with Meyer gate capacitances. */
#include "sim.h"

#define EPSOX (3.9 * 8.854214871e-12)   /* F/m, oxide permittivity; ngspice's value of eps0 */

/* MOSFET linear part: gds from d to s, and gm (vg - vs) flowing from d to s. */
static void mosstamp(int d, int g, int s, double gm, double gds)
{
	adm(d, s, gds);
	stamp(d, g, gm);
	stamp(d, s, -gm);
	stamp(s, g, -gm);
	stamp(s, s, gm);
}

/*
 * The device in the nmos frame with vds >= 0.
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
 * Newton companion of a MOSFET at x: id ~ id0 + gm (vgs - vgs0) + gds (vds - vds0),
 * i.e. the linear part plus a constant current. Also records the gate capacitances at x;
 * in transient they become companions too, with the capacitance of the present iterate.
 */
void mosload(Elem *e, const double *x)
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

/* Small-signal MOSFET at w (rad/s) around the op recorded by the last mosload(). */
void mosac(const Elem *e, double w)
{
	int d = e->t[0] - 1, g = e->t[1] - 1, s = e->t[2] - 1;

	mosstamp(e->rev ? s : d, g, e->rev ? d : s, e->gm, e->gds);
	adm(g, s, I * w * e->cgs);
	adm(g, d, I * w * e->cgd);
}
