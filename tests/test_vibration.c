/* Natural frequencies and mode shapes of beams against the roots of the frequency equations (S13
 * and S14 of docs/theory/06-beam-vibration.md), which are solved here, independently of
 * src/vibration.c. */
#include "../src/vibration.h"
#include "check.h"

#include <math.h>

static const double L = 2.0;       /* m */
static const double EI = 2.0e5;    /* N m^2 */
static const double RHO_A = 9.42;  /* kg/m: 1200 mm^2 of steel */

enum { ENDS = 4, MODES = 3, N = 20 };

typedef struct {
    const char *name;
    BeamEnd left, right;
} Support;

static const Support supports[ENDS] = {{"clamped-free", BEAM_CLAMPED, BEAM_FREE},
                                       {"pinned-pinned", BEAM_PINNED, BEAM_PINNED},
                                       {"clamped-clamped", BEAM_CLAMPED, BEAM_CLAMPED},
                                       {"clamped-pinned", BEAM_CLAMPED, BEAM_PINNED}};

/* The frequency equations, divided by cosh x so that they stay bounded. */
static double equation(int k, double x)
{
    switch (k) {
    case 0:
        return cos(x) + 1 / cosh(x); /* cos x cosh x = -1 */
    case 1:
        return sin(x);
    case 2:
        return cos(x) - 1 / cosh(x); /* cos x cosh x = 1 */
    default:
        return sin(x) - cos(x) * tanh(x); /* tan x = tanh x */
    }
}

/* beta_n L for n = 1, 2, ...: the n-th root above x = 0.5, by bisection between sign changes. */
static double beta(int k, int n)
{
    double a = 0.5;
    for (;;) {
        double b = a + 0.01;
        if ((equation(k, a) > 0) != (equation(k, b) > 0) && --n == 0) {
            for (int i = 0; i < 100; i++) {
                double mid = 0.5 * (a + b);
                if ((equation(k, mid) > 0) == (equation(k, a) > 0)) {
                    a = mid;
                } else {
                    b = mid;
                }
            }
            return 0.5 * (a + b);
        }
        a = b;
    }
}

static double frequency(double beta_l)
{
    return beta_l * beta_l * sqrt(EI / (RHO_A * L * L * L * L));
}

/* S13: the three lowest frequencies of the four beams; the cantilever with 1.8751, 4.6941, 7.8548. */
static void test_natural_frequencies(void)
{
    static const double cantilever[MODES] = {1.8751, 4.6941, 7.8548};
    int compared = 0;
    for (int k = 0; k < ENDS; k++) {
        double w[MODES] = {NAN, NAN, NAN}, m[MODES] = {NAN, NAN, NAN};
        const Support *s = &supports[k];
        compared += beam_frequencies(L, EI, RHO_A, s->left, s->right, N, MODES, w, NULL) == 0;
        compared += beam_frequencies(L, EI, RHO_A, s->right, s->left, N, MODES, m, NULL) == 0;
        printf("  %s\n", s->name);
        for (int n = 0; n < MODES; n++) {
            CHECK_REL(w[n], frequency(beta(k, n + 1)), 5e-3);
            CHECK_REL(m[n], w[n], 1e-8);
            if (k == 0) {
                CHECK_REL(w[n], frequency(cantilever[n]), 5e-3);
            }
        }
    }
    CHECK(compared == 2 * ENDS);
}

/* S13: the three lowest shapes of the cantilever, scaled to 1 at the tip. */
static void test_cantilever_shapes(void)
{
    double w[MODES], shape[MODES * (N + 1)];
    for (int i = 0; i < MODES * (N + 1); i++) {
        shape[i] = NAN;
    }
    int rc = beam_frequencies(L, EI, RHO_A, BEAM_CLAMPED, BEAM_FREE, N, MODES, w, shape);
    for (int n = 0; n < MODES; n++) {
        double b = beta(0, n + 1), r = (cosh(b) + cos(b)) / (sinh(b) + sin(b)), err = 0;
        double tip = cosh(b) - cos(b) - r * (sinh(b) - sin(b));
        const double *v = &shape[n * (N + 1)];
        for (int i = 0; i <= N; i++) {
            double x = b * i / N;
            double want = (cosh(x) - cos(x) - r * (sinh(x) - sin(x))) / tip;
            err = worse(err, fabs(v[i] / v[N] - want));
        }
        printf("  mode %d\n", n + 1);
        CHECK_LE(err, 1e-3);
    }
    CHECK(rc == 0);
}

/* S14: the lowest computed frequency is an upper bound and its error falls as h^4. */
static void test_vibration_convergence(void)
{
    int compared = 0;
    for (int k = 0; k < ENDS; k++) {
        double e[3], exact = frequency(beta(k, 1));
        int rc = 0;
        for (int j = 0; j < 3; j++) {
            double w = NAN;
            rc |= beam_frequencies(L, EI, RHO_A, supports[k].left, supports[k].right, 4 << j, 1, &w,
                                   NULL);
            e[j] = w / exact - 1;
        }
        double order = log2(e[1] / e[2]);
        printf("  %-16s e4 %.3e  e8 %.3e  e16 %.3e  order %.3f\n", supports[k].name, e[0], e[1],
               e[2], order);
        CHECK(e[0] > e[1] && e[1] > e[2] && e[2] > 0);
        CHECK(order >= 3.8 && order <= 4.2);
        compared += rc == 0;
    }
    CHECK(compared == ENDS);
}

/* S13: a free-free beam has two rigid motions and then the frequencies of the clamped beam; a
 * pinned-free beam has one. */
static void test_rigid_body_modes(void)
{
    double w[5] = {NAN, NAN, NAN, NAN, NAN}, p[2] = {NAN, NAN};
    int rc = beam_frequencies(L, EI, RHO_A, BEAM_FREE, BEAM_FREE, N, 5, w, NULL);
    CHECK_LE(w[0] / frequency(beta(2, 1)), 1e-2);
    CHECK_LE(w[1] / frequency(beta(2, 1)), 1e-2);
    for (int n = 0; n < 3; n++) {
        CHECK_REL(w[n + 2], frequency(beta(2, n + 1)), 5e-3);
    }
    rc |= beam_frequencies(L, EI, RHO_A, BEAM_PINNED, BEAM_FREE, N, 2, p, NULL);
    CHECK_LE(p[0] / frequency(beta(3, 1)), 1e-2);
    CHECK_REL(p[1], frequency(beta(3, 1)), 5e-3); /* tan x = tanh x here too */
    CHECK(rc == 0);
}

static void test_vibration_refusals(void)
{
    double w[2 * N];
    int solved = beam_frequencies(L, EI, RHO_A, BEAM_CLAMPED, BEAM_FREE, 4, 8, w, NULL) == 0;
    int refused = beam_frequencies(L, EI, RHO_A, BEAM_CLAMPED, BEAM_FREE, 4, 9, w, NULL) == -1;
    refused += beam_frequencies(0, EI, RHO_A, BEAM_CLAMPED, BEAM_FREE, 4, 1, w, NULL) == -1;
    refused += beam_frequencies(L, 0, RHO_A, BEAM_CLAMPED, BEAM_FREE, 4, 1, w, NULL) == -1;
    refused += beam_frequencies(L, EI, 0, BEAM_CLAMPED, BEAM_FREE, 4, 1, w, NULL) == -1;
    refused += beam_frequencies(L, EI, RHO_A, BEAM_CLAMPED, BEAM_FREE, 1, 1, w, NULL) == -1;
    printf("  %d of 5 bad inputs refused\n", refused);
    CHECK(solved);
    CHECK(solved && refused == 5);
}

int main(void)
{
    RUN(test_natural_frequencies);
    RUN(test_cantilever_shapes);
    RUN(test_vibration_convergence);
    RUN(test_rigid_body_modes);
    RUN(test_vibration_refusals);
    CHECK_DONE();
}
