/*
 * sim: shared types and declarations.
 *
 * Unknowns x = [v(1) .. v(n), branch currents]. V and L have a branch current. Ground is not an unknown.
 * Row r < n is KCL at node r+1: sum of currents leaving the node = 0.
 * A branch row is that element's branch equation.
 * Unknown indices are node - 1, so ground is -1; stamp() and rhs() drop it.
 * A and b are complex for AC; DC stamps only real values into them.
 */
#include <complex.h>
#include <stdio.h>

#define NAMELEN 128   /* names of nodes, elements and models; nested subcircuits make them long */
#define PI 3.14159265358979323846   /* M_PI is not in C99 */

typedef struct {
	char name[NAMELEN];
	char type[16];            /* as written: nmos, pmos, d, npn, r, ... */
	double level;             /* 1 unless the card says otherwise */
	char **pname;             /* every parameter of the card, in order, for the devices that read them */
	double *pval;
	int np;
	int pol;                  /* +1 nmos, -1 pmos, 0 not a mosfet */
	/* level 1 */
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

/* netlist.c: the circuit and what to do with it, as read. */
extern Elem *elems;
extern int nelems;
extern Model *models;
extern int nmodels;
extern char (*nodes)[NAMELEN];   /* nodes[0] is ground */
extern int nnodes;

/* .dc src start stop step. With a sweep there is no separate operating point. */
extern struct Dc {
	char src[NAMELEN];   /* empty: no sweep */
	double start, stop, step;
	Elem *e;
} dc;

/* .ac dec|lin n fstart fstop */
extern struct Ac {
	char type;              /* 'd' or 'l'; 0: no AC analysis */
	int n;                  /* points per decade, or total points for lin */
	double fstart, fstop;   /* Hz */
} ac;

/* .tran tstep tstop: rows every tstep, s. */
extern struct Tran {
	double step, stop;   /* step 0: no transient analysis */
} tran;

extern int trapopt;    /* .options method=trap|be */
extern int adaptive;   /* .options step=adaptive|fixed; adaptive by default, as in ngspice */

void parse(FILE *f, const char *name);
int hasbranch(const Elem *e);

/* solve.c: the equations A x = b. */
extern double complex *A, *b;   /* N x N row-major, and right-hand side */
extern int N;

void stamp(int i, int j, double complex v);
void rhs(int i, double complex v);
void adm(int i, int j, double complex y);
void branch(int i, int j, int k);
int solve(int n, double complex *A, double complex *b);

/* mos1.c: the square-law MOSFET. */
void mosload(Elem *e, const double *x);
void mosac(const Elem *e, double w);

/* analysis.c: solving the circuit and writing the results. */
extern double h;   /* time step of the current .tran solve, s; 0 for DC */

double volt(const double *x, int i);
void capstamp(int i, int j, double c, double vprev, double iprev);
void runop(double *x);
void rundc(double *x);
void runac(double *x);
void runtran(double *x);

/* expr.c: parameters and expressions. */
double number(const char *s, char **end);
double eval(const char *s);
void setparam(const char *name, double v);
void defparam(const char *name, const char *s);
int pushscope(void);
void popscope(int outer);

/* main.c */
void die(const char *fmt, ...);
