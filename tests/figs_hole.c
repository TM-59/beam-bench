/* Figures of docs/theory/04-stress-concentration.md. */
#include "../src/hole.h"
#include "../src/linalg.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>

enum { NR = 24, NT = 12, NODES = (2 * NR + 1) * (2 * NT + 1), FINE = 180, RATIOS = 6 };

static const double PI = 3.14159265358979323846;
static HoleStress out[NODES];

static int solve(double outer)
{
    HolePlate p = {1, outer, 1, 0.3, NR, NT};
    return hole_plate_stress(&p, out);
}

static int edge(void)
{
    static double fx[FINE + 1], fy[FINE + 1], dx[2 * NT + 1], dy[2 * NT + 1];
    for (int i = 0; i <= FINE; i++) {
        fx[i] = 90.0 * i / FINE;
        fy[i] = kirsch_stress(1, 1, 1, fx[i] * PI / 180).tt;
    }
    for (int j = 0; j <= 2 * NT; j++) {
        dx[j] = out[j].theta * 180 / PI;
        dy[j] = out[j].tt;
    }
    fprintf(values, "| hole-edge.svg | outer radius 40 a, 24 x 12 elements, nu = 0.3 | peak %.6f sigma at "
                    "90 degrees, %.6f sigma at 0 |\n",
            dy[2 * NT], dy[0]);
    Series s[2] = {{"Kirsch, 1 - 2 cos 2 theta", fx, fy, FINE + 1, "#1f77b4", SVG_LINE},
                   {"finite elements", dx, dy, 2 * NT + 1, "#d62728", SVG_DOTS}};
    Chart c = {"Hoop stress along the edge of the hole", "theta from the tension (degrees)",
               "hoop stress / sigma", 0, 90, -1.5, 3.5, NULL, 0, 5};
    return svg_plot(fig_path("hole-edge.svg"), &c, s, 2);
}

static int section(void)
{
    static double fx[FINE + 1], fy[2][FINE + 1], dx[2 * NR + 1], dy[2][2 * NR + 1];
    int near = 0;
    for (int i = 0; i <= FINE; i++) {
        fx[i] = 1 + 5.0 * i / FINE;
        fy[0][i] = kirsch_stress(1, 1, fx[i], PI / 2).tt;
        fy[1][i] = kirsch_stress(1, 1, fx[i], 0).tt;
    }
    for (int i = 0; i <= 2 * NR && out[i * (2 * NT + 1)].r <= 6; i++, near++) {
        dx[i] = out[i * (2 * NT + 1)].r;
        dy[0][i] = out[i * (2 * NT + 1) + 2 * NT].tt;
        dy[1][i] = out[i * (2 * NT + 1)].tt;
    }
    fprintf(values, "| hole-section.svg | Kirsch at r = 5 a | %.6f sigma across the tension, %.6f sigma "
                    "along it |\n",
            kirsch_stress(1, 1, 5, PI / 2).tt, kirsch_stress(1, 1, 5, 0).tt);
    Series s[4] = {{"across the tension, Kirsch", fx, fy[0], FINE + 1, "#1f77b4", SVG_LINE},
                   {"  finite elements", dx, dy[0], near, "#1f77b4", SVG_DOTS},
                   {"along the tension, Kirsch", fx, fy[1], FINE + 1, "#ff7f0e", SVG_LINE},
                   {"  finite elements", dx, dy[1], near, "#ff7f0e", SVG_DOTS}};
    Chart c = {"Hoop stress on the axes through the hole", "r / a", "hoop stress / sigma", 1, 6, -1.5,
               3.5, NULL, 0, 5};
    return svg_plot(fig_path("hole-section.svg"), &c, s, 4);
}

/* The exact peak of S09 for the outer radius q a. */
static double finite_peak(double q)
{
    double c[4] = {0, 0, 0.5, -0.5}, q2 = q * q, q4 = q2 * q2;
    double m[16] = {-2, 0, -6,      -4,      2, 6,      -6,      -2,
                    -2, 0, -6 / q4, -4 / q2, 2, 6 * q2, -6 / q4, -2 / q2};
    if (solve_linear(m, c, 4) != 0) {
        return NAN;
    }
    return q2 / (q2 - 1) - (2 * c[0] + 12 * c[1] + 6 * c[2]);
}

static int outer(void)
{
    static const double ratios[RATIOS] = {3, 4, 5, 10, 20, 40};
    static double fx[FINE + 1], fy[FINE + 1], dx[RATIOS], dy[RATIOS], kx[2], ky[2] = {3, 3};
    for (int i = 0; i <= FINE; i++) {
        double q = 2.8 * pow(45 / 2.8, (double)i / FINE);
        fx[i] = log10(q);
        fy[i] = finite_peak(q);
    }
    kx[0] = fx[0];
    kx[1] = fx[FINE];
    for (int i = 0; i < RATIOS; i++) {
        if (solve(ratios[i]) != 0) {
            return -1;
        }
        dx[i] = log10(ratios[i]);
        dy[i] = out[2 * NT].tt;
        fprintf(values, "| hole-outer.svg | outer radius %.0f a | peak %.6f sigma (exact %.6f sigma) |\n",
                ratios[i], dy[i], finite_peak(ratios[i]));
    }
    Series s[3] = {{"round plate, exact", fx, fy, FINE + 1, "#1f77b4", SVG_LINE},
                   {"finite elements", dx, dy, RATIOS, "#d62728", SVG_DOTS},
                   {"infinite plate, 3 sigma", kx, ky, 2, "#888888", SVG_LINE}};
    Chart c = {"Peak stress against the outer radius", "log10 (outer radius / a)", "peak / sigma",
               kx[0], kx[1], 2.8, 4.6, NULL, 0, 6};
    return svg_plot(fig_path("hole-outer.svg"), &c, s, 3);
}

int figs_hole(void)
{
    return solve(40) | edge() | section() | outer();
}
