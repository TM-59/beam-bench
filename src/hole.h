/* Stress around a circular hole in a plate under tension, in plane stress. */
#ifndef HOLE_H
#define HOLE_H

typedef struct {
    double a;     /* hole radius, m */
    double outer; /* radius of the plate, outer > a, m */
    double sigma; /* remote tension along x, Pa */
    double nu;    /* Poisson's ratio, 0 <= nu < 0.5 */
    int nr;       /* elements from the hole to the outer edge, in geometric progression, >= 1 */
    int ntheta;   /* elements over the quarter 0 <= theta <= 90 degrees, >= 1 */
} HolePlate;

/* The stresses at the point (r, theta), theta from the direction of the tension, in Pa. */
typedef struct {
    double r, theta;
    double rr, tt, rt;
} HoleStress;

/* The closed form of Kirsch for a hole of radius a in an infinite plate, at r >= a. */
HoleStress kirsch_stress(double a, double sigma, double r, double theta);

/* The plane-stress finite-element solution for the round plate, with biquadratic elements on a
 * quarter of it: the stresses at the (2 nr + 1) (2 ntheta + 1) nodes, out[i * (2 ntheta + 1) + j]
 * at the radius outer^(i / 2 nr) a^(1 - i / 2 nr) and the angle j / (2 ntheta) of 90 degrees,
 * averaged over the elements that share the node. Returns 0, or -1 on bad input. */
int hole_plate_stress(const HolePlate *plate, HoleStress *out);

#endif
