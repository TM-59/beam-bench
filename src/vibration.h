/* Natural frequencies of beams by Hermite beam finite elements. */
#ifndef VIBRATION_H
#define VIBRATION_H

#include "beam.h"

/* The lowest modes natural frequencies omega[j] (rad/s), in ascending order, of a uniform beam of
 * the given length, flexural rigidity ei and mass per length rho_a, with the end conditions of
 * BeamEnd and equal elements; a rigid-body motion that the supports allow is a mode with a
 * frequency of zero. Unless shape is NULL, shape[j * (elements + 1) + i] are the nodal deflections of
 * mode j, scaled so that the largest is 1. Returns 0, or -1 when length, ei or rho_a is not
 * positive, elements < 2 or there are more modes than free degrees of freedom. */
int beam_frequencies(double length, double ei, double rho_a, BeamEnd left, BeamEnd right,
                     int elements, int modes, double *omega, double *shape);

#endif
