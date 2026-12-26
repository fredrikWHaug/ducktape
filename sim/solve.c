/* The equations A x = b: stamping elements into them, and solving them. */
#include "sim.h"

double complex *A, *b;
int N;

/* Add v at (row i, column j). */
void stamp(int i, int j, double complex v)
{
	if (i >= 0 && j >= 0)
		A[i * N + j] += v;
}

void rhs(int i, double complex v)
{
	if (i >= 0)
		b[i] += v;
}

/* Admittance y between unknowns i and j: current i -> j is y (vi - vj). */
void adm(int i, int j, double complex y)
{
	stamp(i, i, y);
	stamp(j, j, y);
	stamp(i, j, -y);
	stamp(j, i, -y);
}

/* Branch current k flows from i through the element to j; the branch row starts as vi - vj. */
void branch(int i, int j, int k)
{
	stamp(i, k, 1);
	stamp(j, k, -1);
	stamp(k, i, 1);
	stamp(k, j, -1);
}

/*
 * Solve A x = b (n x n, row-major) by Gaussian elimination with partial pivoting.
 * A and b are overwritten; x is left in b. Returns -1 if A is singular.
 */
int solve(int n, double complex *A, double complex *b)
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
