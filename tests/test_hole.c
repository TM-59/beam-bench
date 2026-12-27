/* The plane-stress solution around a hole against Kirsch's closed form and against the exact
 * solution of a round plate of finite radius (S08 and S09 of docs/theory/04-stress-concentration.md).
 * Both references are written out here, independently of src/hole.c. */
#include "../src/hole.h"
#include "../src/linalg.h"
#include "check.h"

#include <math.h>

static const double PI = 3.14159265358979323846;
static const double A = 0.01, SIGMA = 1e8; /* a hole of 20 mm under 100 MPa */

enum { NR = 24, NT = 12, NODES = (2 * NR + 1) * (2 * NT + 1), MOST = 129 * 65 };

static HoleStress out[MOST];

static int solve(double outer, double nu, int nr, int nt)
{
    for (int i = 0; i < MOST; i++) {
        out[i] = (HoleStress){NAN, NAN, NAN, NAN, NAN};
    }
    HolePlate p = {A, outer, SIGMA, nu, nr, nt};
    return hole_plate_stress(&p, out);
}

/* Kirsch's stresses over sigma: radial, hoop and shear. */
static void kirsch(double r, double t, double s[3])
{
    double q = A * A / (r * r), c = cos(2 * t);
    s[0] = (1 - q) / 2 + (1 - 4 * q + 3 * q * q) / 2 * c;
    s[1] = (1 + q) / 2 - (1 + 3 * q * q) / 2 * c;
    s[2] = -(1 + 2 * q - 3 * q * q) / 2 * sin(2 * t);
}

static double difference(const HoleStress *h, double sigma)
{
    double s[3];
    kirsch(h->r, h->theta, s);
    double d = fabs(h->rr / sigma - s[0]);
    d = worse(d, fabs(h->tt / sigma - s[1]));
    return worse(d, fabs(h->rt / sigma - s[2]));
}

/* S08: the peak 3 sigma, the compression -sigma and the field up to 5 a, for three Poisson's
 * ratios. */
static void test_kirsch_peak(void)
{
    static const double nus[3] = {0, 0.3, 0.45};
    int compared = 0;
    for (int k = 0; k < 3; k++) {
        int solved = solve(40 * A, nus[k], NR, NT) == 0;
        double err = 0;
        int nodes = 0;
        printf("  nu = %.2f\n", nus[k]);
        CHECK_REL(out[2 * NT].tt / SIGMA, 3, 2e-2);
        CHECK_LE(fabs(out[0].tt / SIGMA + 1), 0.06);
        for (int i = 0; i < NODES; i++) {
            if (!(out[i].r > 5.0001 * A)) {
                err = worse(err, difference(&out[i], SIGMA));
                nodes++;
            }
        }
        CHECK_LE(err, 0.06); /* 2 % of 3 sigma */
        compared += solved && nodes > 20 * (2 * NT + 1) - 1;
    }
    CHECK(compared == 3);
}

/* S08: the closed form in src/hole.c is the one written out above. */
static void test_kirsch_closed_form(void)
{
    double err = 0;
    for (int i = 0; i <= 20; i++) {
        for (int j = 0; j <= 20; j++) {
            HoleStress h = kirsch_stress(A, SIGMA, A * (1 + 0.3 * i), j * PI / 20);
            err = worse(err, difference(&h, SIGMA));
        }
    }
    CHECK_LE(err, 1e-14);
}

/* The peak hoop stress over sigma of a round plate of radius outer = q a whose edge carries the
 * tractions of a uniform tension: Lame's solution plus the cos 2 theta part, whose stress function
 * (A r^2 + B r^4 + C / r^2 + D) cos 2 theta meets the four conditions on the two edges. */
static double finite_peak(double q)
{
    double m[16], c[4] = {0, 0, 0.5, -0.5};
    const double radii[2] = {1, q};
    for (int e = 0; e < 2; e++) {
        double r2 = radii[e] * radii[e], r4 = r2 * r2;
        const double rr[4] = {-2, 0, -6 / r4, -4 / r2}, rt[4] = {2, 6 * r2, -6 / r4, -2 / r2};
        for (int j = 0; j < 4; j++) {
            m[(2 * e) * 4 + j] = rr[j];
            m[(2 * e + 1) * 4 + j] = rt[j];
        }
    }
    if (solve_linear(m, c, 4) != 0) {
        return NAN;
    }
    return q * q / (q * q - 1) - (2 * c[0] + 12 * c[1] + 6 * c[2]);
}

/* S09: the peak in a round plate of finite radius, falling to 3 sigma as the plate grows. */
static void test_hole_outer_radius(void)
{
    static const double ratios[5] = {3, 5, 10, 20, 40};
    double before = INFINITY;
    int compared = 0;
    for (int k = 0; k < 5; k++) {
        double want = finite_peak(ratios[k]);
        int solved = solve(ratios[k] * A, 0.3, NR, NT) == 0;
        double peak = out[2 * NT].tt / SIGMA;
        printf("  outer radius %.0f a\n", ratios[k]);
        CHECK_REL(peak, want, 2e-2);
        CHECK(peak < before && want > 3);
        before = peak;
        compared += solved;
    }
    CHECK(compared == 5);
}

/* S09: the error of the peak falls as h^2 once the mesh resolves the edge. On the coarsest meshes it
 * changes sign, so it need not fall there; those two are printed and not judged. */
static void test_hole_convergence(void)
{
    double e[6], want = finite_peak(10);
    int compared = 0;
    for (int k = 0; k < 6; k++) {
        int nt = 1 << k; /* 1, 2, 4, ..., 32 by twice as many in the radial direction */
        compared += solve(10 * A, 0.3, 2 * nt, nt) == 0;
        e[k] = fabs(out[2 * nt].tt / SIGMA / want - 1);
    }
    double order = log2(e[4] / e[5]);
    printf("  relative error of the peak: %.3e, %.3e, %.3e, %.3e, %.3e, %.3e; order %.3f\n", e[0],
           e[1], e[2], e[3], e[4], e[5], order);
    CHECK(e[3] < e[2] && e[4] < e[3] && e[5] < e[4]);
    CHECK_LE(e[3], 1e-2);
    CHECK(order >= 1.8);
    CHECK(compared == 6);
}

static void test_hole_refusals(void)
{
    int solved = solve(10 * A, 0.3, 4, 2) == 0;
    int refused = solve(A, 0.3, 4, 2) == -1;
    refused += solve(10 * A, 0.5, 4, 2) == -1;
    refused += solve(10 * A, -0.1, 4, 2) == -1;
    refused += solve(10 * A, 0.3, 0, 2) == -1;
    refused += solve(10 * A, 0.3, 4, 0) == -1;
    printf("  %d of 5 bad inputs refused\n", refused);
    CHECK(solved);
    CHECK(solved && refused == 5);
}

int main(void)
{
    RUN(test_kirsch_peak);
    RUN(test_kirsch_closed_form);
    RUN(test_hole_outer_radius);
    RUN(test_hole_convergence);
    RUN(test_hole_refusals);
    CHECK_DONE();
}
