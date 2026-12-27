/* Beam finite elements with cubic Hermite shape functions: two nodes, each with the deflection w and
 * the slope w' as degrees of freedom. */
#ifndef HERMITE_H
#define HERMITE_H

#include "beam.h"

/* The element matrices of an element of length h: k of int w''^2 dx and g of int w'^2 dx, in the
 * order (w_1, w'_1, w_2, w'_2). */
void hermite_element(double h, double k[4][4], double g[4][4]);

/* Number the degrees of freedom that the supports leave free: dof[2 i] for w and dof[2 i + 1] for
 * w' at node i = 0..elements, -1 for a held one. Returns how many are free. */
int hermite_dofs(int elements, BeamEnd left, BeamEnd right, int *dof);

/* Add the same element matrix e for every element to the n x n row-major matrix m. */
void hermite_assemble(int elements, const int *dof, double e[4][4], int n, double *m);

#endif
