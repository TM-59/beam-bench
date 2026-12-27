/* Figures of docs/theory/02-column-buckling.md. */
#include "../src/buckling.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>

enum { ENDS = 4, NE = 20, NFINE = 200, LENGTHS = 6, MESHES = 4 };

static const double PI = 3.14159265358979323846, EI = 2.0e5;
static const double Z = 4.493409457909064; /* the smallest positive root of tan x = x */

static const char *names[ENDS] = {"pinned-pinned", "clamped-free", "clamped-clamped",
                                  "clamped-pinned"};
static const BeamEnd ends[ENDS][2] = {{BEAM_PINNED, BEAM_PINNED},
                                      {BEAM_CLAMPED, BEAM_FREE},
                                      {BEAM_CLAMPED, BEAM_CLAMPED},
                                      {BEAM_CLAMPED, BEAM_PINNED}};
static const char *colors[ENDS] = {"#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"};

static double lowest_kl(int i)
{
    const double kl[ENDS] = {PI, PI / 2, 2 * PI, Z};
    return kl[i];
}

static double shape_at(int i, double s)
{
    double k = lowest_kl(i);
    return i == 0 ? sin(k * s)
           : i < 3 ? 1 - cos(k * s)
                   : sin(k * s) - k * s + k * (1 - cos(k * s));
}

static int shapes(void)
{
    static double fx[NFINE + 1], fy[ENDS][NFINE + 1], dx[NE + 1], dy[ENDS][NE + 1];
    Series s[2 * ENDS];
    for (int i = 0; i < ENDS; i++) {
        double top = 0, p;
        for (int k = 0; k <= NFINE; k++) {
            fx[k] = (double)k / NFINE;
            fy[i][k] = shape_at(i, fx[k]);
            top = fy[i][k] > top ? fy[i][k] : top;
        }
        for (int k = 0; k <= NFINE; k++) {
            fy[i][k] /= top;
        }
        if (column_buckling(1, EI, ends[i][0], ends[i][1], NE, 1, &p, dy[i]) != 0) {
            return -1;
        }
        s[2 * i] = (Series){names[i], fx, fy[i], NFINE + 1, colors[i], SVG_LINE};
        s[2 * i + 1] = (Series){"  20 elements", dx, dy[i], NE + 1, colors[i], SVG_DOTS};
    }
    for (int k = 0; k <= NE; k++) {
        dx[k] = (double)k / NE;
    }
    Chart c = {"Lowest buckling shapes", "x / L", "w / largest w", 0, 1, 0, 1.1, NULL, 0, 5};
    return svg_plot(fig_path("buckling-shapes.svg"), &c, s, 2 * ENDS);
}

static int loads(void)
{
    static const double lengths[LENGTHS] = {1, 1.5, 2, 3, 4, 6};
    static double lx[LENGTHS], ly[ENDS][LENGTHS], ex[2], ey[ENDS][2];
    Series s[2 * ENDS];
    for (int i = 0; i < ENDS; i++) {
        for (int j = 0; j < LENGTHS; j++) {
            double p, euler = EI * pow(lowest_kl(i) / lengths[j], 2);
            if (column_buckling(lengths[j], EI, ends[i][0], ends[i][1], NE, 1, &p, NULL) != 0) {
                return -1;
            }
            lx[j] = log10(lengths[j]);
            ly[i][j] = log10(p);
            if (lengths[j] == 2) {
                fprintf(values, "| buckling-loads.svg | %s, L = 2 m, 20 elements | %.3f kN (Euler "
                                "%.3f kN), relative difference %.2e |\n",
                        names[i], p / 1e3, euler / 1e3, p / euler - 1);
            }
        }
        for (int j = 0; j < 2; j++) {
            double length = j ? 7 : 0.9;
            ex[j] = log10(length);
            ey[i][j] = log10(EI * pow(lowest_kl(i) / length, 2));
        }
        s[2 * i] = (Series){names[i], ex, ey[i], 2, colors[i], SVG_LINE};
        s[2 * i + 1] = (Series){"  20 elements", lx, ly[i], LENGTHS, colors[i], SVG_DOTS};
    }
    Chart c = {"Buckling load against the length", "log10 L (m)", "log10 P (N)", 0, 0, 0, 0, NULL, 0,
               5};
    return svg_plot(fig_path("buckling-loads.svg"), &c, s, 2 * ENDS);
}

static int convergence(void)
{
    static double lx[MESHES], ly[ENDS][MESHES], rx[2], ry[2];
    Series s[ENDS + 1];
    for (int i = 0; i < ENDS; i++) {
        double e[MESHES], exact = EI * pow(lowest_kl(i), 2);
        for (int j = 0; j < MESHES; j++) {
            double p;
            if (column_buckling(1, EI, ends[i][0], ends[i][1], 2 << j, 1, &p, NULL) != 0) {
                return -1;
            }
            e[j] = p / exact - 1;
            lx[j] = log10(2 << j);
            ly[i][j] = log10(e[j]);
        }
        fprintf(values, "| buckling-convergence.svg | %s | relative error with 2, 4, 8, 16 elements: "
                        "%.3e, %.3e, %.3e, %.3e; order 8 to 16: %.3f |\n",
                names[i], e[0], e[1], e[2], e[3], log2(e[2] / e[3]));
        s[i] = (Series){names[i], lx, ly[i], MESHES, colors[i], SVG_LINE_DOTS};
    }
    rx[0] = lx[0];
    rx[1] = lx[MESHES - 1];
    ry[0] = 0;
    ry[1] = -4 * (rx[1] - rx[0]);
    s[ENDS] = (Series){"slope -4", rx, ry, 2, "#888888", SVG_LINE};
    Chart c = {"Error of the buckling load", "log10 n", "log10 (P_h / P_cr - 1)", 0, 0, 0, 0, NULL, 0,
               5};
    return svg_plot(fig_path("buckling-convergence.svg"), &c, s, ENDS + 1);
}

int figs_buckling(void)
{
    return shapes() | loads() | convergence();
}
