/* Figures of docs/theory/06-beam-vibration.md. */
#include "../src/svg.h"
#include "../src/vibration.h"
#include "figs.h"

#include <math.h>

enum { ENDS = 4, MODES = 3, NE = 20, FINE = 200, MESHES = 4 };

static const char *names[ENDS] = {"clamped-free", "pinned-pinned", "clamped-clamped",
                                  "clamped-pinned"};
static const BeamEnd ends[ENDS][2] = {{BEAM_CLAMPED, BEAM_FREE},
                                      {BEAM_PINNED, BEAM_PINNED},
                                      {BEAM_CLAMPED, BEAM_CLAMPED},
                                      {BEAM_CLAMPED, BEAM_PINNED}};
static const double roots[ENDS][MODES] = {
    {1.875104068711961, 4.694091132974175, 7.854757438237613},
    {3.141592653589793, 6.283185307179586, 9.424777960769379},
    {4.730040744862704, 7.853204624095838, 10.995607838001671},
    {3.926602312047919, 7.068582745628732, 10.210176122813031}};
static const char *colors[ENDS] = {"#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"};

static double cantilever(double b, double x)
{
    double r = (cosh(b) + cos(b)) / (sinh(b) + sin(b));
    return cosh(x) - cos(x) - r * (sinh(x) - sin(x));
}

static int modes(void)
{
    static const char *mode[MODES] = {"mode 1", "mode 2", "mode 3"};
    static double fx[FINE + 1], fy[MODES][FINE + 1], dx[NE + 1], shape[MODES * (NE + 1)];
    double w[MODES];
    Series s[2 * MODES];
    if (beam_frequencies(1, 1, 1, BEAM_CLAMPED, BEAM_FREE, NE, MODES, w, shape) != 0) {
        return -1;
    }
    for (int n = 0; n < MODES; n++) {
        double b = roots[0][n], *v = &shape[n * (NE + 1)], tip = v[NE];
        for (int i = 0; i <= FINE; i++) {
            fx[i] = (double)i / FINE;
            fy[n][i] = cantilever(b, b * fx[i]) / cantilever(b, b);
        }
        for (int i = 0; i <= NE; i++) {
            dx[i] = (double)i / NE;
            v[i] /= tip;
        }
        s[2 * n] = (Series){mode[n], fx, fy[n], FINE + 1, colors[n], SVG_LINE};
        s[2 * n + 1] = (Series){"  20 elements", dx, v, NE + 1, colors[n], SVG_DOTS};
    }
    Chart c = {"Mode shapes of a cantilever", "x / L", "w / w at the tip", 0, 1, -1.2, 1.2, NULL, 0, 0};
    return svg_plot(fig_path("vibration-modes.svg"), &c, s, 2 * MODES);
}

static int convergence(void)
{
    static double lx[MESHES], ly[ENDS][MESHES], rx[2], ry[2];
    Series s[ENDS + 1];
    for (int i = 0; i < ENDS; i++) {
        double w[MODES], e[MESHES];
        if (beam_frequencies(1, 1, 1, ends[i][0], ends[i][1], NE, MODES, w, NULL) != 0) {
            return -1;
        }
        fprintf(values, "| vibration-modes.svg | %s, 20 elements | beta L = %.6f, %.6f, %.6f (roots "
                        "%.6f, %.6f, %.6f) |\n",
                names[i], sqrt(w[0]), sqrt(w[1]), sqrt(w[2]), roots[i][0], roots[i][1], roots[i][2]);
        for (int j = 0; j < MESHES; j++) {
            if (beam_frequencies(1, 1, 1, ends[i][0], ends[i][1], 2 << j, 1, w, NULL) != 0) {
                return -1;
            }
            e[j] = w[0] / (roots[i][0] * roots[i][0]) - 1;
            lx[j] = log10(2 << j);
            ly[i][j] = log10(e[j]);
        }
        fprintf(values, "| vibration-convergence.svg | %s | relative error with 2, 4, 8, 16 elements: "
                        "%.3e, %.3e, %.3e, %.3e; order 8 to 16: %.3f |\n",
                names[i], e[0], e[1], e[2], e[3], log2(e[2] / e[3]));
        s[i] = (Series){names[i], lx, ly[i], MESHES, colors[i], SVG_LINE_DOTS};
    }
    rx[0] = lx[0];
    rx[1] = lx[MESHES - 1];
    ry[0] = 0;
    ry[1] = -4 * (rx[1] - rx[0]);
    s[ENDS] = (Series){"slope -4", rx, ry, 2, "#888888", SVG_LINE};
    Chart c = {"Error of the lowest frequency", "log10 n", "log10 (w_h / w_1 - 1)", 0, 0, 0, 0, NULL, 0,
               5};
    return svg_plot(fig_path("vibration-convergence.svg"), &c, s, ENDS + 1);
}

int figs_vibration(void)
{
    return modes() | convergence();
}
