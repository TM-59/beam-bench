/* Euler-Bernoulli beam deflection against the closed forms of the engineering tables (S01-S03 of
 * docs/theory/01-beam-deflection.md). The closed forms are written out here, independently of
 * src/beam.c. */
#include "../src/beam.h"
#include "check.h"

#include <math.h>

static const double L = 2.0;    /* m */
static const double EI = 2.0e5; /* N m^2: E = 200 GPa, I = 1e-6 m^4 */
static const double P = 1000.0; /* N */
static const double Q = 500.0;  /* N/m */

enum { NMAX = 160 };

/* The larger of m and d, and NaN when either is NaN (fmax would drop it and let a NaN pass). */
static double worse(double m, double d)
{
    return (isnan(m) || isnan(d)) ? NAN : (d <= m ? m : d);
}

/* worse keeps a NaN held in either argument, so an error seeded with NaN for a refused call stays
 * NaN after finite values are folded in. */
static void test_worse_keeps_nan(void)
{
    CHECK(isnan(worse(NAN, 1.0)));
    CHECK(isnan(worse(1.0, NAN)));
    CHECK(worse(1.0, 2.0) == 2.0);
    CHECK(worse(2.0, 1.0) == 2.0);
}

static double cantilever_tip_load(double x)
{
    return P * x * x * (3 * L - x) / (6 * EI);
}

static double cantilever_uniform(double x)
{
    return Q * x * x * (6 * L * L - 4 * L * x + x * x) / (24 * EI);
}

static double pinned_uniform(double x)
{
    return Q * x * (L * L * L - 2 * L * x * x + x * x * x) / (24 * EI);
}

static double pinned_midspan_load(double x)
{
    double s = x <= L / 2 ? x : L - x;
    return P * s * (3 * L * L - 4 * s * s) / (48 * EI);
}

static double clamped_uniform(double x)
{
    return Q * x * x * (L - x) * (L - x) / (24 * EI);
}

typedef struct {
    const char *name;
    Beam beam;
    double (*exact)(double x);
    double peak; /* the largest deflection, from the tables */
} Case;

static Case cases[5];

static void make_cases(void)
{
    const Beam base = {L, EI, BEAM_CLAMPED, BEAM_FREE, 0, 0, 0};
    for (int k = 0; k < 5; k++) {
        cases[k].beam = base;
    }
    cases[0].name = "cantilever, tip load";
    cases[0].beam.load = P;
    cases[0].beam.load_at = L;
    cases[0].exact = cantilever_tip_load;
    cases[0].peak = P * L * L * L / (3 * EI);

    cases[1].name = "cantilever, uniform load";
    cases[1].beam.q = Q;
    cases[1].exact = cantilever_uniform;
    cases[1].peak = Q * L * L * L * L / (8 * EI);

    cases[2].name = "pinned-pinned, uniform load";
    cases[2].beam.left = cases[2].beam.right = BEAM_PINNED;
    cases[2].beam.q = Q;
    cases[2].exact = pinned_uniform;
    cases[2].peak = 5 * Q * L * L * L * L / (384 * EI);

    cases[3].name = "pinned-pinned, midspan load";
    cases[3].beam.left = cases[3].beam.right = BEAM_PINNED;
    cases[3].beam.load = P;
    cases[3].beam.load_at = L / 2;
    cases[3].exact = pinned_midspan_load;
    cases[3].peak = P * L * L * L / (48 * EI);

    cases[4].name = "clamped-clamped, uniform load";
    cases[4].beam.right = BEAM_CLAMPED;
    cases[4].beam.q = Q;
    cases[4].exact = clamped_uniform;
    cases[4].peak = Q * L * L * L * L / (384 * EI);
}

/* Solve with w pre-filled with NaN, so that a refusal or an unwritten node cannot pass. */
static int solve(const Beam *b, int n, double *w)
{
    for (int i = 0; i <= n; i++) {
        w[i] = NAN;
    }
    return beam_deflection(b, n, w);
}

/* The curve error of case c with n intervals; *finite counts the finite nodes. */
static double curve_error(const Case *c, int n, int *finite)
{
    double w[NMAX + 1];
    int rc = solve(&c->beam, n, w);
    double err = rc == 0 ? 0 : NAN;
    *finite = 0;
    for (int i = 0; i <= n; i++) {
        double x = L * i / n;
        *finite += isfinite(w[i]) != 0;
        err = worse(err, fabs(w[i] - c->exact(x)) / c->peak);
    }
    return err;
}

/* S01: tip deflection, curve and mirror image of the cantilever. */
static void test_cantilever(void)
{
    const int n = 100;
    double w[NMAX + 1], m[NMAX + 1];
    for (int k = 0; k < 2; k++) {
        const Case *c = &cases[k];
        int finite;
        printf("  %s\n", c->name);
        solve(&c->beam, n, w);
        CHECK_REL(w[n], c->peak, 1e-3);
        CHECK_LE(curve_error(c, n, &finite), 1e-3);
        CHECK(finite == n + 1);

        Beam mirror = c->beam;
        mirror.left = BEAM_FREE;
        mirror.right = BEAM_CLAMPED;
        mirror.load_at = L - c->beam.load_at;
        solve(&mirror, n, m);
        double diff = 0;
        for (int i = 0; i <= n; i++) {
            diff = worse(diff, fabs(m[i] - w[n - i]) / c->peak);
        }
        CHECK_LE(diff, 1e-8);
    }
}

/* S02: midspan deflection and curve of the beams pinned or clamped at both ends. */
static void test_supported_beams(void)
{
    const int n = 100;
    double w[NMAX + 1];
    for (int k = 2; k < 5; k++) {
        const Case *c = &cases[k];
        int finite;
        printf("  %s\n", c->name);
        solve(&c->beam, n, w);
        CHECK_REL(w[n / 2], c->peak, 1e-3);
        CHECK_LE(curve_error(c, n, &finite), 1e-3);
        CHECK(finite == n + 1);
    }
}

/* S03: the curve error falls with every doubling and its observed order tends to 2. */
static void test_second_order_convergence(void)
{
    static const int ns[] = {20, 40, 80, 160};
    int compared = 0;
    for (int k = 0; k < 5; k++) {
        const Case *c = &cases[k];
        double e[4];
        int all = 1;
        for (int j = 0; j < 4; j++) {
            int finite;
            e[j] = curve_error(c, ns[j], &finite);
            all = all && finite == ns[j] + 1;
        }
        double p = log2(e[2] / e[3]);
        printf("  %-30s e20 %.3e  e40 %.3e  e80 %.3e  e160 %.3e  order %.3f\n", c->name, e[0], e[1],
               e[2], e[3], p);
        CHECK(e[1] < e[0] && e[2] < e[1] && e[3] < e[2]);
        CHECK(p >= 1.9 && p <= 2.1);
        compared += all;
    }
    CHECK(compared == 5);
}

/* S03: the held beams are solved, the mechanisms and bad input refused. */
static void test_rejects_mechanisms(void)
{
    const int n = 40;
    double w[NMAX + 1];
    static const BeamEnd held[4][2] = {{BEAM_CLAMPED, BEAM_FREE},
                                       {BEAM_PINNED, BEAM_PINNED},
                                       {BEAM_CLAMPED, BEAM_PINNED},
                                       {BEAM_CLAMPED, BEAM_CLAMPED}};
    static const BeamEnd loose[3][2] = {
        {BEAM_PINNED, BEAM_FREE}, {BEAM_FREE, BEAM_PINNED}, {BEAM_FREE, BEAM_FREE}};
    const Beam base = {L, EI, BEAM_CLAMPED, BEAM_FREE, Q, P, L / 2};
    int solved = 0, refused = 0;
    for (int k = 0; k < 4; k++) {
        Beam b = base;
        b.left = held[k][0];
        b.right = held[k][1];
        int ok = solve(&b, n, w) == 0;
        for (int i = 0; i <= n; i++) {
            ok = ok && isfinite(w[i]);
        }
        solved += ok;
    }
    for (int k = 0; k < 3; k++) {
        Beam b = base;
        b.left = loose[k][0];
        b.right = loose[k][1];
        refused += solve(&b, n, w) == -1;
    }
    Beam b = base;
    refused += solve(&b, 3, w) == -1;
    b.length = 0;
    refused += solve(&b, n, w) == -1;
    b = base;
    b.ei = 0;
    refused += solve(&b, n, w) == -1;
    b = base;
    b.load_at = 1.5 * L;
    refused += solve(&b, n, w) == -1;
    printf("  %d of 4 held beams solved, %d of 7 mechanisms and bad inputs refused\n", solved,
           refused);
    CHECK(solved == 4);
    /* Refusing everything is not a model, so the refusals count only with the held beams solved. */
    CHECK(refused == 7 && solved == 4);
}

int main(void)
{
    make_cases();
    RUN(test_cantilever);
    RUN(test_supported_beams);
    RUN(test_second_order_convergence);
    RUN(test_rejects_mechanisms);
    RUN(test_worse_keeps_nan);
    CHECK_DONE();
}
