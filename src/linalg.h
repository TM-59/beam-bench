/* Dense linear algebra for the models. */
#ifndef LINALG_H
#define LINALG_H

/* Solve the m x m row-major system a x = b by Gaussian elimination with partial pivoting. The
 * solution replaces b and a is overwritten. Returns 0, or -1 when a pivot vanishes against the
 * largest entry. */
int solve_linear(double *a, double *b, int m);

#endif
