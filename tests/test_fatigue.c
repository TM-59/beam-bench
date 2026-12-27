/* Fatigue lives against the closed forms and rainflow counting against the example of ASTM E1049
 * (S10-S12 of docs/theory/05-fatigue.md). The closed forms are written out here, independently of
 * src/fatigue.c. */
#include "../src/fatigue.h"
#include "check.h"

#include <math.h>

static const double MPA = 1e6;
/* strength 1000 MPa and exponent -0.1: N = (1000 MPa / S)^10 / 2 */
static const SNCurve CURVE = {1000e6, -0.1, 0};

enum { MAX = 4096 };

static double life(double mpa)
{
    double q = 1000 / mpa, q2 = q * q, q4 = q2 * q2;
    return q4 * q4 * q2 / 2;
}

/* S10: the counted cycles to failure at a constant amplitude, the closed form and the slope. */
static void test_constant_amplitude(void)
{
    static const double mpa[4] = {400, 300, 250, 200};
    double err = 0, off = 0;
    int compared = 0;
    for (int i = 0; i < 4; i++) {
        LoadBlock b = {mpa[i] * MPA, 1000};
        double n = basquin_life(&CURVE, b.amplitude);
        long long counted = cycles_to_failure(&CURVE, &b, 1, 100000000);
        printf("  %3.0f MPa: N = %.4f, failure in cycle %lld\n", mpa[i], n, counted);
        err = worse(err, fabs(n / life(mpa[i]) - 1));
        off = worse(off, fabs((double)counted - ceil(life(mpa[i]))));
        compared += counted > 0;
    }
    CHECK_LE(err, 1e-12);
    CHECK_LE(off, 1);
    CHECK_REL(basquin_life(&CURVE, 200 * MPA) / basquin_life(&CURVE, 400 * MPA), 1024, 1e-12);
    CHECK(compared == 4);
}

/* The cycle in which repeated blocks bring Miner's sum to 1, from the closed form: whole programs
 * first, then block by block. */
static double miner_cycle(const LoadBlock *b, int count)
{
    double sum = 0, cycles = 0, programs, left;
    for (int i = 0; i < count; i++) {
        sum += b[i].cycles / life(b[i].amplitude / MPA);
        cycles += b[i].cycles;
    }
    programs = floor(1 / sum);
    left = 1 - programs * sum;
    double at = programs * cycles;
    for (int i = 0; i < count; i++) {
        double n = life(b[i].amplitude / MPA);
        if (b[i].cycles / n >= left) {
            return at + ceil(left * n);
        }
        left -= b[i].cycles / n;
        at += b[i].cycles;
    }
    return NAN;
}

/* S11: block loading, counted cycle by cycle, in all six orders of three blocks. */
static void test_block_loading(void)
{
    static const LoadBlock blocks[3] = {{400e6, 100}, {300e6, 1000}, {250e6, 5000}};
    static const int orders[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    double damage = 100 / life(400) + 1000 / life(300) + 5000 / life(250), total = 6100;
    double off = 0, spread = 0, err = 0;
    int compared = 0;
    for (int k = 0; k < 6; k++) {
        LoadBlock b[3];
        for (int i = 0; i < 3; i++) {
            b[i] = blocks[orders[k][i]];
        }
        long long counted = cycles_to_failure(&CURVE, b, 3, 100000000);
        printf("  order %d%d%d: failure in cycle %lld (closed form %.0f)\n", orders[k][0], orders[k][1],
               orders[k][2], counted, miner_cycle(b, 3));
        off = worse(off, fabs((double)counted - miner_cycle(b, 3)));
        spread = worse(spread, fabs((double)counted - total / damage));
        err = worse(err, fabs(miner_damage(&CURVE, b, 3) / damage - 1));
        compared += counted > 0;
    }
    CHECK_LE(off, 1);        /* the cycle itself */
    CHECK_LE(spread, total); /* sum n_i / sum (n_i / N_i), within one program */
    CHECK_LE(err, 1e-12);
    CHECK(compared == 6);
}

/* S11: the constant amplitude that does the damage of the program in as many cycles. */
static void test_equivalent_amplitude(void)
{
    static const LoadBlock b[3] = {{400e6, 100}, {300e6, 1000}, {250e6, 5000}};
    double mean = (100 * pow(400, 10) + 1000 * pow(300, 10) + 5000 * pow(250, 10)) / 6100;
    LoadBlock same = {pow(mean, 0.1) * MPA, 6100};
    CHECK_REL(miner_damage(&CURVE, &same, 1), miner_damage(&CURVE, b, 3), 1e-12);
}

/* S12: the example of ASTM E1049-85, figure 6: half cycles of ranges 3, 4, 6, 8, 8 and 9 and one
 * full cycle of range 4. */
static void test_rainflow_example(void)
{
    static const double stress[9] = {-2, 1, -3, 5, -1, 3, -4, 4, -2};
    static const double range[5] = {3, 4, 6, 8, 9}, want[5] = {0.5, 1.5, 0.5, 1, 0.5};
    LoadBlock b[MAX];
    int n = rainflow(stress, 9, b, MAX), known = 0;
    double got[5] = {0}, total = 0;
    for (int i = 0; i < n; i++) {
        total += b[i].cycles;
        for (int k = 0; k < 5; k++) {
            if (b[i].amplitude == range[k] / 2) {
                got[k] += b[i].cycles;
                known++;
            }
        }
    }
    for (int k = 0; k < 5; k++) {
        printf("  range %.0f: %.1f cycles (standard %.1f)\n", range[k], got[k], want[k]);
        CHECK(got[k] == want[k]);
    }
    CHECK(n == 7 && known == n && total == 4);
}

/* S12: counting a sampled history of three blocks of sine waves gives Miner's sum of the blocks. */
static void test_rainflow_blocks(void)
{
    enum { PER = 40, CYCLES = 60 };
    static double stress[3 * CYCLES * PER + 1];
    static const double mpa[3] = {400, 300, 250};
    LoadBlock b[MAX];
    int k = 0;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < CYCLES * PER; j++) {
            stress[k++] = mpa[i] * MPA * sin(2 * 3.14159265358979323846 * (j % PER) / PER);
        }
    }
    stress[k++] = 0;
    int n = rainflow(stress, k, b, MAX);
    double damage = n > 0 && n <= MAX ? miner_damage(&CURVE, b, n) : NAN;
    double sum = 60 / life(400) + 60 / life(300) + 60 / life(250);
    printf("  %d blocks counted, damage %.9f against %.9f\n", n, damage, sum);
    /* The start, the end and the two changes of amplitude cost at most one large cycle each. */
    CHECK_LE(fabs(damage - sum), 4 / life(400));
    CHECK_LE(damage, 1);
}

/* S10: the fatigue limit, and bad input. */
static void test_fatigue_limit_and_refusals(void)
{
    SNCurve limited = CURVE, bad = CURVE;
    limited.limit = 260e6;
    LoadBlock low = {250e6, 1000}, both[2] = {{400e6, 1}, {250e6, 1000}};
    CHECK(isinf(basquin_life(&limited, 250e6)));
    CHECK(cycles_to_failure(&limited, &low, 1, 100000) == -1);
    double want = ceil(life(400));
    long long counted = cycles_to_failure(&limited, both, 2, 100000000);
    /* only every 1001st cycle does damage */
    CHECK(fabs((double)counted - ((want - 1) * 1001 + 1)) <= 1001);
    bad.exponent = 0.1;
    CHECK(isnan(basquin_life(&bad, 400e6)));
    CHECK(isnan(basquin_life(&CURVE, 0)) && !isnan(basquin_life(&CURVE, 400e6)));
    CHECK(cycles_to_failure(&bad, &low, 1, 1000) == -1);
    CHECK(rainflow(&want, 1, both, 2) == -1);
}

int main(void)
{
    RUN(test_constant_amplitude);
    RUN(test_block_loading);
    RUN(test_equivalent_amplitude);
    RUN(test_rainflow_example);
    RUN(test_rainflow_blocks);
    RUN(test_fatigue_limit_and_refusals);
    CHECK_DONE();
}
