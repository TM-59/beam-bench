/* Buckling loads and shapes of columns against the Euler formula (S04 and S05 of
 * docs/theory/02-column-buckling.md). The roots of the characteristic equations are computed here,
 * independently of src/buckling.c. */
#include "../src/buckling.h"
#include "check.h"

#include <math.h>

static const double PI = 3.14159265358979323846;
static const double L = 2.0;    /* m */
static const double EI = 2.0e5; /* N m^2 */

enum { ENDS = 4, MODES = 3, NMAX = 32 };

typedef struct {
    const char *name;
    BeamEnd left, right;
    double kl[MODES]; /* k L of the lowest modes, P = EI k^2 */
} Column;

/* The root of tan x = x in (m pi, m pi + pi / 2), as sin x - x cos x = 0 by bisection. */
static double tan_root(int m)
{
    double lo = m * PI, hi = m * PI + PI / 2;
    double flo = sin(lo) - lo * cos(lo);
    for (int i = 0; i < 200; i++) {
        double mid = 0.5 * (lo + hi), f = sin(mid) - mid * cos(mid);
        if ((f > 0) == (flo > 0)) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

static void columns(Column *c)
{
    c[0] = (Column){"pinned-pinned", BEAM_PINNED, BEAM_PINNED, {PI, 2 * PI, 3 * PI}};
    c[1] = (Column){"clamped-free", BEAM_CLAMPED, BEAM_FREE, {PI / 2, 3 * PI / 2, 5 * PI / 2}};
    /* cos kL = 1 (symmetric) or tan(kL / 2) = kL / 2 (antisymmetric) */
    c[2] = (Column){"clamped-clamped", BEAM_CLAMPED, BEAM_CLAMPED,
                    {2 * PI, 2 * tan_root(1), 4 * PI}};
    c[3] = (Column){"clamped-pinned", BEAM_CLAMPED, BEAM_PINNED,
                    {tan_root(1), tan_root(2), tan_root(3)}};
}

/* The lowest buckling shape at s = x / L, scaled so that its largest value is 1 later on. */
static double exact_shape(int column, double s)
{
    double z = tan_root(1);
    switch (column) {
    case 0:
        return sin(PI * s);
    case 1:
        return 1 - cos(PI * s / 2);
    case 2:
        return (1 - cos(2 * PI * s)) / 2;
    default:
        return sin(z * s) - z * s + z * (1 - cos(z * s));
    }
}

/* S04: the lowest load is pi^2 EI / (K L)^2 with K = 1, 2, 0.5 and 0.6992. */
static void test_euler_loads(void)
{
    static const double k_table[ENDS] = {1, 2, 0.5, 0.6992};
    Column c[ENDS];
    columns(c);
    int compared = 0;
    for (int i = 0; i < ENDS; i++) {
        double p[MODES] = {NAN, NAN, NAN}, m = NAN;
        printf("  %s\n", c[i].name);
        int rc = column_buckling(L, EI, c[i].left, c[i].right, 20, MODES, p, NULL);
        double kl = k_table[i] * L;
        CHECK_REL(p[0], PI * PI * EI / (kl * kl), 5e-3);
        for (int j = 0; j < MODES; j++) {
            CHECK_REL(p[j], EI * pow(c[i].kl[j] / L, 2), 5e-3);
        }
        int mirrored = column_buckling(L, EI, c[i].right, c[i].left, 20, 1, &m, NULL);
        CHECK_REL(m, p[0], 1e-9);
        compared += rc == 0 && mirrored == 0;
    }
    CHECK(compared == ENDS);
}

/* S04: the lowest shape against the closed form, both scaled to a largest value of 1. */
static void test_buckling_shapes(void)
{
    enum { N = 20 };
    Column c[ENDS];
    columns(c);
    int compared = 0;
    for (int i = 0; i < ENDS; i++) {
        double p, w[N + 1], top = 0, err = 0;
        for (int k = 0; k <= N; k++) {
            w[k] = NAN;
        }
        compared += column_buckling(L, EI, c[i].left, c[i].right, N, 1, &p, w) == 0;
        for (int k = 0; k <= N; k++) {
            top = worse(top, exact_shape(i, (double)k / N));
        }
        for (int k = 0; k <= N; k++) {
            err = worse(err, fabs(w[k] - exact_shape(i, (double)k / N) / top));
        }
        printf("  %s\n", c[i].name);
        CHECK_LE(err, 1e-3);
    }
    CHECK(compared == ENDS);
}

/* S05: the computed load is an upper bound and its error falls as h^4. */
static void test_buckling_convergence(void)
{
    Column c[ENDS];
    columns(c);
    int compared = 0;
    for (int i = 0; i < ENDS; i++) {
        double exact = EI * pow(c[i].kl[0] / L, 2), e[3];
        int rc = 0;
        for (int j = 0; j < 3; j++) {
            double p = NAN;
            rc |= column_buckling(L, EI, c[i].left, c[i].right, 4 << j, 1, &p, NULL);
            e[j] = p / exact - 1;
        }
        double order = log2(e[1] / e[2]);
        printf("  %-16s e4 %.3e  e8 %.3e  e16 %.3e  order %.3f\n", c[i].name, e[0], e[1], e[2],
               order);
        CHECK(e[0] > e[1] && e[1] > e[2] && e[2] > 0);
        CHECK(order >= 3.8 && order <= 4.2);
        compared += rc == 0;
    }
    CHECK(compared == ENDS);
}

/* S04: mechanisms and bad input are refused, the held columns are not. */
static void test_buckling_refusals(void)
{
    double p[NMAX];
    int solved = column_buckling(L, EI, BEAM_CLAMPED, BEAM_FREE, 4, 1, p, NULL) == 0;
    int refused = 0;
    refused += column_buckling(L, EI, BEAM_PINNED, BEAM_FREE, 4, 1, p, NULL) == -1;
    refused += column_buckling(L, EI, BEAM_FREE, BEAM_PINNED, 4, 1, p, NULL) == -1;
    refused += column_buckling(L, EI, BEAM_FREE, BEAM_FREE, 4, 1, p, NULL) == -1;
    refused += column_buckling(0, EI, BEAM_PINNED, BEAM_PINNED, 4, 1, p, NULL) == -1;
    refused += column_buckling(L, -EI, BEAM_PINNED, BEAM_PINNED, 4, 1, p, NULL) == -1;
    refused += column_buckling(L, EI, BEAM_PINNED, BEAM_PINNED, 1, 1, p, NULL) == -1;
    refused += column_buckling(L, EI, BEAM_PINNED, BEAM_PINNED, 4, 9, p, NULL) == -1;
    printf("  %d of 7 mechanisms and bad inputs refused\n", refused);
    CHECK(solved);
    CHECK(solved && refused == 7);
}

int main(void)
{
    RUN(test_euler_loads);
    RUN(test_buckling_shapes);
    RUN(test_buckling_convergence);
    RUN(test_buckling_refusals);
    CHECK_DONE();
}
