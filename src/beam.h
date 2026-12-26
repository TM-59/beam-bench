/* Euler-Bernoulli beam deflection by finite differences. */
#ifndef BEAM_H
#define BEAM_H

/* How an end of the beam is held. */
typedef enum {
    BEAM_CLAMPED = 0, /* w = 0 and w' = 0 */
    BEAM_PINNED = 1,  /* w = 0 and w'' = 0 */
    BEAM_FREE = 2     /* w'' = 0 and the shear force equals the point load at that end */
} BeamEnd;

typedef struct {
    double length;      /* L > 0, m */
    double ei;          /* flexural rigidity EI > 0, N m^2 */
    BeamEnd left;       /* support at x = 0 */
    BeamEnd right;      /* support at x = L */
    double q;           /* uniform load along +w, N/m */
    double load;        /* point load P along +w, N */
    double load_at;     /* where P acts, 0 <= a <= L; it is applied at the nearest node */
} Beam;

/* The deflection w[i] = w(x_i) at the n + 1 nodes x_i = i L / n of EI w'''' = q with the end
 * conditions of the supports, by the five-point stencil. Returns 0, or -1 when n < 4, L <= 0,
 * EI <= 0, the point load lies outside [0, L], the supports allow a rigid-body motion, or a pivot
 * vanishes. */
int beam_deflection(const Beam *beam, int n, double *w);

#endif
