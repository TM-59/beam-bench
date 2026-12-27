/* Dense linear algebra for the models. */
#ifndef LINALG_H
#define LINALG_H

/* Solve the m x m row-major system a x = b by Gaussian elimination with partial pivoting. The
 * solution replaces b and a is overwritten. Returns 0, or -1 when a pivot vanishes against the
 * largest entry. */
int solve_linear(double *a, double *b, int m);

/* The eigenvalues lambda[0] <= ... <= lambda[n - 1] of a x = lambda b x for symmetric a and
 * symmetric positive definite b, both n x n row-major and overwritten, by the Cholesky reduction
 * and cyclic Jacobi rotations. Unless x is NULL, x[i * n + j] is component i of the eigenvector j,
 * scaled so that x^T b x = 1. Returns 0, or -1 when n < 1, b is not positive definite, the
 * rotations do not converge or memory runs out. */
int symmetric_eigen(double *a, double *b, int n, double *lambda, double *x);

#endif
