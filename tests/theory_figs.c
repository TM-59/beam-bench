/* Regenerates the figures of docs/theory and the measured values quoted there:
 *   ./theory_figs docs/theory/figures
 * Every deflection is computed by the models in src/; nothing is drawn by hand. */
#include "../src/beam.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static char dir[512];
FILE *values;

static const double L = 2.0, EI = 2.0e5, P = 1000.0, Q = 500.0;

enum { NFIG = 20, NFINE = 200, NMAX = 320 };

const char *fig_path(const char *name)
{
    static char buf[600];
    snprintf(buf, sizeof buf, "%s/%s", dir, name);
    return buf;
}

static double tip_load(double x)
{
    return P * x * x * (3 * L - x) / (6 * EI);
}

static double cantilever_q(double x)
{
    return Q * x * x * (6 * L * L - 4 * L * x + x * x) / (24 * EI);
}

static double pinned_q(double x)
{
    return Q * x * (L * L * L - 2 * L * x * x + x * x * x) / (24 * EI);
}

static double pinned_p(double x)
{
    double s = x <= L / 2 ? x : L - x;
    return P * s * (3 * L * L - 4 * s * s) / (48 * EI);
}

static double clamped_q(double x)
{
    return Q * x * x * (L - x) * (L - x) / (24 * EI);
}

typedef struct {
    const char *name;  /* legend and table text */
    BeamEnd left, right;
    double q, load, load_at;
    double (*exact)(double x);
    double peak_at; /* where the largest deflection is */
    const char *color;
} Case;

static const Case cases[5] = {
    {"cantilever, tip load", BEAM_CLAMPED, BEAM_FREE, 0, P, L, tip_load, L, "#1f77b4"},
    {"cantilever, uniform", BEAM_CLAMPED, BEAM_FREE, Q, 0, 0, cantilever_q, L, "#ff7f0e"},
    {"pinned, uniform", BEAM_PINNED, BEAM_PINNED, Q, 0, 0, pinned_q, L / 2, "#2ca02c"},
    {"pinned, midspan load", BEAM_PINNED, BEAM_PINNED, 0, P, L / 2, pinned_p, L / 2, "#d62728"},
    {"clamped, uniform", BEAM_CLAMPED, BEAM_CLAMPED, Q, 0, 0, clamped_q, L / 2, "#9467bd"},
};

static int solve(const Case *c, int n, double *w)
{
    Beam b = {L, EI, c->left, c->right, c->q, c->load, c->load_at};
    return beam_deflection(&b, n, w);
}

/* The largest nodal error with n intervals over the largest closed-form deflection. */
static double curve_error(const Case *c, int n)
{
    static double w[NMAX + 1];
    if (solve(c, n, w) != 0) {
        return NAN;
    }
    double err = 0, peak = c->exact(c->peak_at);
    for (int i = 0; i <= n; i++) {
        double d = fabs(w[i] - c->exact(L * i / n)) / peak;
        err = d <= err ? err : d;
    }
    return err;
}

/* S01 and S02: closed-form curves (lines) and finite differences with 20 intervals (dots), drawn
 * downwards in millimetres. */
static int curves(const char *file, const char *title, int first, int count)
{
    static double fx[5][NFINE + 1], fy[5][NFINE + 1], dx[5][NFIG + 1], dy[5][NFIG + 1];
    static char names[10][64];
    Series s[10];
    double low = 0;
    for (int k = 0; k < count; k++) {
        const Case *c = &cases[first + k];
        double w[NFIG + 1];
        if (solve(c, NFIG, w) != 0) {
            return -1;
        }
        for (int i = 0; i <= NFINE; i++) {
            fx[k][i] = L * i / NFINE;
            fy[k][i] = -1e3 * c->exact(fx[k][i]);
            low = fy[k][i] < low ? fy[k][i] : low;
        }
        for (int i = 0; i <= NFIG; i++) {
            dx[k][i] = L * i / NFIG;
            dy[k][i] = -1e3 * w[i];
        }
        snprintf(names[2 * k], sizeof names[0], "%s", c->name);
        snprintf(names[2 * k + 1], sizeof names[0], "  n = %d", NFIG);
        s[2 * k] = (Series){names[2 * k], fx[k], fy[k], NFINE + 1, c->color, SVG_LINE};
        s[2 * k + 1] = (Series){names[2 * k + 1], dx[k], dy[k], NFIG + 1, c->color, SVG_DOTS};

        double peak = c->exact(c->peak_at);
        int i = (int)lround(c->peak_at / L * 100);
        double w100[101];
        if (solve(c, 100, w100) != 0) {
            return -1;
        }
        fprintf(values, "| %s | %s, x = %.1f m, n = 100 | %.6f mm (closed form %.6f mm), relative "
                        "difference %.2e |\n",
                file, c->name, c->peak_at, 1e3 * w100[i], 1e3 * peak, fabs(w100[i] - peak) / peak);
    }
    Chart ch = {title, "x (m)", "deflection (mm), drawn downwards", 0, L, 1.1 * low, -0.9 * low,
                NULL, 0, 5};
    return svg_plot(fig_path(file), &ch, s, 2 * count);
}

/* S01: the mirror image, free at x = 0 and clamped at x = L. */
static int mirror(void)
{
    double worst = 0;
    for (int k = 0; k < 2; k++) {
        Case m = cases[k];
        m.left = BEAM_FREE;
        m.right = BEAM_CLAMPED;
        m.load_at = L - m.load_at;
        double a[101], b[101];
        if (solve(&cases[k], 100, a) != 0 || solve(&m, 100, b) != 0) {
            return -1;
        }
        for (int i = 0; i <= 100; i++) {
            double d = fabs(b[i] - a[100 - i]) / cases[k].exact(L);
            worst = d <= worst ? worst : d;
        }
    }
    fprintf(values, "| cantilever.svg | free-clamped against clamped-free read backwards, n = 100 | "
                    "largest difference %.1e of the tip deflection |\n",
            worst);
    return 0;
}

/* S03: log10 of the curve error against log10 n for the five beams. */
static int convergence(void)
{
    enum { K = 6 };
    static const int ns[K] = {10, 20, 40, 80, 160, 320};
    static double lx[K], ly[5][K], ref[2], refx[2];
    static char names[6][64];
    Series s[6];
    for (int k = 0; k < 5; k++) {
        double e[K];
        for (int j = 0; j < K; j++) {
            e[j] = curve_error(&cases[k], ns[j]);
            lx[j] = log10(ns[j]);
            ly[k][j] = log10(e[j]);
        }
        fprintf(values, "| convergence.svg | %s | e_n for n = 10..320: %.3e, %.3e, %.3e, %.3e, "
                        "%.3e, %.3e; order 80 to 160: %.3f, 160 to 320: %.3f |\n",
                cases[k].name, e[0], e[1], e[2], e[3], e[4], e[5], log2(e[3] / e[4]),
                log2(e[4] / e[5]));
        snprintf(names[k], sizeof names[0], "%s", cases[k].name);
        s[k] = (Series){names[k], lx, ly[k], K, cases[k].color, SVG_LINE_DOTS};
    }
    refx[0] = lx[0];
    refx[1] = lx[K - 1];
    ref[0] = ly[4][0] + 0.5;
    ref[1] = ref[0] - 2 * (refx[1] - refx[0]);
    snprintf(names[5], sizeof names[0], "slope -2");
    s[5] = (Series){names[5], refx, ref, 2, "#888888", SVG_LINE};
    /* Room above the lines for the legend. */
    double lo = ref[1];
    for (int k = 0; k < 5; k++) {
        for (int j = 0; j < K; j++) {
            lo = ly[k][j] < lo ? ly[k][j] : lo;
        }
    }
    Chart ch = {"Largest error against the number of intervals", "log10 n", "log10 e_n", lx[0] - 0.1,
                lx[K - 1] + 0.1, lo - 0.3, ref[0] + 1.1, NULL, 0, 5};
    return svg_plot(fig_path("convergence.svg"), &ch, s, 6);
}

int main(int argc, char **argv)
{
    if (argc != 2 || strlen(argv[1]) >= sizeof dir) {
        fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
        return 2;
    }
    strcpy(dir, argv[1]);
    values = fopen(fig_path("values.md"), "w");
    if (!values) {
        perror("values.md");
        return 1;
    }
    fprintf(values, "# Measured values\n\nWritten by `make theory-figs` (tests/theory_figs.c); "
                    "do not edit by hand.\n\nL = 2 m, EI = 2e5 N m^2, P = 1 kN, q = 500 N/m. e_n is "
                    "the largest nodal error over the largest closed-form deflection.\n\n"
                    "| Figure | Point | Value |\n|---|---|---|\n");
    int bad = curves("cantilever.svg", "Cantilever deflection", 0, 2) | mirror() |
              curves("supported.svg", "Beams supported at both ends", 2, 3) | convergence() |
              figs_buckling() | figs_truss() | figs_hole() | figs_fatigue() |
              figs_vibration();
    if (fclose(values) != 0 || bad) {
        fprintf(stderr, "theory_figs: could not write every figure\n");
        return 1;
    }
    return 0;
}
