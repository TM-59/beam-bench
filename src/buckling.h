/* Euler buckling of columns by Hermite beam finite elements. */
#ifndef BUCKLING_H
#define BUCKLING_H

#include "beam.h"

/* The lowest modes buckling loads, in ascending order, of a column of the given length and flexural
 * rigidity ei under an axial end load, with the end conditions of BeamEnd and equal elements:
 * load[j] in N, and, unless shape is NULL, the nodal deflections of mode j at
 * shape[j * (elements + 1) + i], scaled so that the largest is 1. Returns 0, or -1 when
 * length <= 0, ei <= 0, elements < 2, there are more modes than free degrees of freedom or the
 * supports allow a rigid-body motion. */
int column_buckling(double length, double ei, BeamEnd left, BeamEnd right, int elements, int modes,
                    double *load, double *shape);

#endif
