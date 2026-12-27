/* Fatigue life from S-N curves, linear damage accumulation and rainflow counting. */
#ifndef FATIGUE_H
#define FATIGUE_H

/* Basquin's law S = strength (2 N)^exponent for the stress amplitude S and N cycles to failure. */
typedef struct {
    double strength; /* fatigue strength coefficient, > 0, Pa */
    double exponent; /* fatigue strength exponent, < 0 */
    double limit;    /* amplitudes up to this one do no damage; 0 for none, Pa */
} SNCurve;

typedef struct {
    double amplitude; /* stress amplitude, half the range, Pa */
    double cycles;    /* how many; rainflow counting also gives half cycles */
} LoadBlock;

/* The cycles to failure at a constant stress amplitude: INFINITY up to the fatigue limit, NaN for a
 * bad curve or an amplitude <= 0. */
double basquin_life(const SNCurve *curve, double amplitude);

/* Miner's damage sum of n_i / N_i over the blocks; NaN when some life is NaN. */
double miner_damage(const SNCurve *curve, const LoadBlock *blocks, int count);

/* Repeat the blocks, in order and rounded to whole cycles, and add 1 / N_i for every single cycle
 * until the damage reaches 1. Returns the number of cycles applied, or -1 on bad input or when
 * most cycles do not break the part. */
long long cycles_to_failure(const SNCurve *curve, const LoadBlock *blocks, int count,
                            long long most);

/* Rainflow counting (ASTM E1049) of a stress history: one block per closed cycle (cycles = 1) or
 * half cycle (0.5), in the order they are counted. Stores at most max of them and returns how many
 * there are, or -1 on bad input. */
int rainflow(const double *stress, int count, LoadBlock *blocks, int max);

#endif
