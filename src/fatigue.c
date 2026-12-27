/* Fatigue life from S-N curves, linear damage accumulation and rainflow counting (S10-S12 of
 * docs/theory/05-fatigue.md). */
#include "fatigue.h"

#include <math.h>
#include <stdlib.h>

double basquin_life(const SNCurve *curve, double amplitude)
{
    if (!(curve->strength > 0) || !(curve->exponent < 0) || !(curve->limit >= 0) ||
        !(amplitude > 0)) {
        return NAN;
    }
    if (amplitude <= curve->limit) {
        return INFINITY;
    }
    return 0.5 * pow(amplitude / curve->strength, 1 / curve->exponent);
}

double miner_damage(const SNCurve *curve, const LoadBlock *blocks, int count)
{
    double sum = 0;
    for (int i = 0; i < count; i++) {
        sum += blocks[i].cycles / basquin_life(curve, blocks[i].amplitude);
    }
    return sum;
}

long long cycles_to_failure(const SNCurve *curve, const LoadBlock *blocks, int count,
                            long long most)
{
    double program = miner_damage(curve, blocks, count);
    if (count < 1 || !(program > 0)) { /* bad input, or no block does damage */
        return -1;
    }
    double damage = 0, lost = 0; /* compensated sum of millions of small terms */
    long long applied = 0;
    while (applied < most) {
        long long before = applied;
        for (int i = 0; i < count; i++) {
            double step = 1 / basquin_life(curve, blocks[i].amplitude);
            long long n = llround(blocks[i].cycles);
            for (long long k = 0; k < n && applied < most; k++) {
                double add = step - lost, sum = damage + add;
                lost = (sum - damage) - add;
                damage = sum;
                applied++;
                if (damage >= 1) {
                    return applied;
                }
            }
        }
        if (applied == before) { /* every block rounds to no cycle */
            return -1;
        }
    }
    return -1;
}

/* Count one range between two stresses. */
static int store(double from, double to, double cycles, LoadBlock *blocks, int max, int stored)
{
    if (stored < max) {
        blocks[stored] = (LoadBlock){fabs(to - from) / 2, cycles};
    }
    return stored + 1;
}

int rainflow(const double *stress, int count, LoadBlock *blocks, int max)
{
    if (count < 2 || max < 0) {
        return -1;
    }
    double *s = malloc((size_t)count * sizeof *s); /* the peaks and valleys not yet counted */
    if (!s) {
        return -1;
    }
    int depth = 0, stored = 0;
    for (int i = 0; i < count; i++) {
        if (!isfinite(stress[i])) {
            free(s);
            return -1;
        }
        /* Keep the first and the last sample and those where the direction changes. */
        if (i > 0 && stress[i] == stress[i - 1]) {
            continue;
        }
        int next = i + 1;
        while (next < count && stress[next] == stress[i]) {
            next++;
        }
        if (i > 0 && next < count && (stress[i] > stress[i - 1]) == (stress[next] > stress[i])) {
            continue;
        }
        s[depth++] = stress[i];
        while (depth >= 3) {
            double x = fabs(s[depth - 1] - s[depth - 2]), y = fabs(s[depth - 2] - s[depth - 3]);
            if (x < y) {
                break;
            }
            if (depth == 3) { /* y contains the start of the history */
                stored = store(s[0], s[1], 0.5, blocks, max, stored);
                s[0] = s[1];
                s[1] = s[2];
                depth = 2;
            } else {
                stored = store(s[depth - 3], s[depth - 2], 1, blocks, max, stored);
                s[depth - 3] = s[depth - 1];
                depth -= 2;
            }
        }
    }
    for (int i = 0; i + 1 < depth; i++) {
        stored = store(s[i], s[i + 1], 0.5, blocks, max, stored);
    }
    free(s);
    return stored;
}
