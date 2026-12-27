/* Fatigue life from S-N curves, linear damage accumulation and rainflow counting (S10-S12 of
 * docs/theory/05-fatigue.md). */
#include "fatigue.h"

#include <math.h>

/* None of these is implemented yet. */
double basquin_life(const SNCurve *curve, double amplitude)
{
    (void)curve, (void)amplitude;
    return NAN;
}

double miner_damage(const SNCurve *curve, const LoadBlock *blocks, int count)
{
    (void)curve, (void)blocks, (void)count;
    return NAN;
}

long long cycles_to_failure(const SNCurve *curve, const LoadBlock *blocks, int count,
                            long long most)
{
    (void)curve, (void)blocks, (void)count, (void)most;
    return -1;
}

int rainflow(const double *stress, int count, LoadBlock *blocks, int max)
{
    (void)stress, (void)count, (void)blocks, (void)max;
    return -1;
}
