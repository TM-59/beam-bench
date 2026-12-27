/* Stress around a circular hole in a plate under tension (S08 and S09 of
 * docs/theory/04-stress-concentration.md). */
#include "hole.h"

HoleStress kirsch_stress(double a, double sigma, double r, double theta)
{
    (void)a, (void)sigma;
    return (HoleStress){r, theta, 0, 0, 0}; /* not implemented yet */
}

int hole_plate_stress(const HolePlate *plate, HoleStress *out)
{
    (void)plate, (void)out;
    return -1; /* not implemented yet */
}
