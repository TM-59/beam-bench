/* Figures of docs/theory/05-fatigue.md. */
#include "../src/fatigue.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>

enum { LIVES = 7, POINTS = 200 };

static const SNCurve CURVE = {1000e6, -0.1, 0};

static int sn_curve(void)
{
    static const double mpa[LIVES] = {600, 500, 400, 350, 300, 250, 200};
    static double lx[2], ly[2], dx[LIVES], dy[LIVES];
    const double ends[2] = {700e6, 180e6};
    for (int i = 0; i < 2; i++) {
        lx[i] = log10(basquin_life(&CURVE, ends[i]));
        ly[i] = log10(ends[i] / 1e6);
    }
    for (int i = 0; i < LIVES; i++) {
        LoadBlock b = {mpa[i] * 1e6, 1};
        long long n = cycles_to_failure(&CURVE, &b, 1, 100000000);
        if (n < 0) {
            return -1;
        }
        dx[i] = log10((double)n);
        dy[i] = log10(mpa[i]);
        fprintf(values, "| fatigue-sn.svg | %.0f MPa | N = %.4f, failure in cycle %lld |\n", mpa[i],
                basquin_life(&CURVE, b.amplitude), n);
    }
    Series s[2] = {{"Basquin's law", lx, ly, 2, "#1f77b4", SVG_LINE},
                   {"counted cycle of failure", dx, dy, LIVES, "#d62728", SVG_DOTS}};
    Chart c = {"S-N curve, strength 1000 MPa, exponent -0.1", "log10 N", "log10 S (MPa)", 0, 0, 0, 0,
               NULL, 0, 5};
    return svg_plot(fig_path("fatigue-sn.svg"), &c, s, 2);
}

/* The sum of Miner after each block of the repeated program, up to the failure. */
static int damage_path(const LoadBlock *b, double *x, double *y, long long failure)
{
    int n = 1;
    double cycles = 0, sum = 0;
    x[0] = y[0] = 0;
    while (n < POINTS) {
        const LoadBlock *now = &b[(n - 1) % 3];
        double step = 1 / basquin_life(&CURVE, now->amplitude), left = (double)failure - cycles;
        double k = now->cycles < left ? now->cycles : left;
        x[n] = (cycles += k) / 1e3;
        y[n++] = sum += k * step;
        if (k == left) {
            return n;
        }
    }
    return -1;
}

static int damage(void)
{
    static const LoadBlock high[3] = {{400e6, 100}, {300e6, 1000}, {250e6, 5000}};
    static const LoadBlock low[3] = {{250e6, 5000}, {300e6, 1000}, {400e6, 100}};
    static double x[2][POINTS], y[2][POINTS], one[2] = {1, 1}, ends[2] = {0, 150};
    long long f[2] = {cycles_to_failure(&CURVE, high, 3, 100000000),
                      cycles_to_failure(&CURVE, low, 3, 100000000)};
    int n0 = damage_path(high, x[0], y[0], f[0]), n1 = damage_path(low, x[1], y[1], f[1]);
    if (f[0] < 0 || f[1] < 0 || n0 < 0 || n1 < 0) {
        return -1;
    }
    double program = miner_damage(&CURVE, high, 3);
    fprintf(values, "| fatigue-damage.svg | 100 x 400 MPa, 1000 x 300 MPa, 5000 x 250 MPa | damage "
                    "%.6f per program, 6100 / damage = %.0f cycles; failure in cycle %lld with the "
                    "largest first, %lld with the smallest first |\n",
            program, 6100 / program, f[0], f[1]);
    Series s[3] = {{"largest amplitude first", x[0], y[0], n0, "#d62728", SVG_LINE},
                   {"smallest amplitude first", x[1], y[1], n1, "#1f77b4", SVG_LINE},
                   {"failure", ends, one, 2, "#888888", SVG_LINE}};
    Chart c = {"Damage of a repeated block program", "cycles applied (thousands)", "Miner's sum", 0,
               150, 0, 1.1, NULL, 0, 5};
    return svg_plot(fig_path("fatigue-damage.svg"), &c, s, 3);
}

static int history(void)
{
    static const double x[9] = {0, 1, 2, 3, 4, 5, 6, 7, 8};
    static const double stress[9] = {-2, 1, -3, 5, -1, 3, -4, 4, -2};
    LoadBlock b[9];
    int n = rainflow(stress, 9, b, 9);
    fprintf(values, "| fatigue-rainflow.svg | ASTM E1049 example, in the order of counting |");
    for (int i = 0; i < n; i++) {
        fprintf(values, "%s range %.0f: %.1f", i ? "," : "", 2 * b[i].amplitude, b[i].cycles);
    }
    fprintf(values, " |\n");
    Series s[2] = {{"stress history", x, stress, 9, "#1f77b4", SVG_LINE},
                   {"the full cycle, range 4", x + 4, stress + 4, 2, "#d62728", SVG_DOTS}};
    Chart c = {"The rainflow example of ASTM E1049", "peak or valley", "stress", 0, 8, -6, 6, NULL, 0,
               4};
    return n == 7 ? svg_plot(fig_path("fatigue-rainflow.svg"), &c, s, 2) : -1;
}

int figs_fatigue(void)
{
    return sn_curve() | damage() | history();
}
