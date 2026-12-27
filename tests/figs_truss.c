/* Figures of docs/theory/03-truss.md. */
#include "../src/svg.h"
#include "../src/truss.h"
#include "figs.h"

#include <math.h>
#include <stddef.h>

enum { N = 6, NODES = 2 * N + 1, MEMBERS = 4 * N - 1, ANGLES = 15, FINE = 150 };

static const double D = 3, H = 2.5, P = 1e4;

/* The Warren truss of S06: bottom joints 0..N, then the top joints. */
static void warren(TrussNode *node, TrussMember *member)
{
    int m = 0;
    for (int i = 0; i <= N; i++) {
        node[i] = (TrussNode){i * D, 0, i == 0, i == 0 || i == N, 0, i > 0 && i < N ? -P : 0};
    }
    for (int i = 0; i < N; i++) {
        node[N + 1 + i] = (TrussNode){(i + 0.5) * D, H, 0, 0, 0, 0};
        member[m++] = (TrussMember){i, i + 1, 2e8};
        member[m++] = (TrussMember){i, N + 1 + i, 2e8};
        member[m++] = (TrussMember){N + 1 + i, i + 1, 2e8};
        if (i < N - 1) {
            member[m++] = (TrussMember){N + 1 + i, N + 2 + i, 2e8};
        }
    }
}

/* The bending moment of the simply supported beam with P at every inner bottom joint. */
static double moment(double x)
{
    double m = P * (N - 1) / 2 * x;
    for (int j = 1; j < N; j++) {
        m -= x > j * D ? P * (x - j * D) : 0;
    }
    return m;
}

static int warren_figures(void)
{
    static double x[2 * MEMBERS][2], y[2 * MEMBERS][2];
    TrussNode node[NODES];
    TrussMember member[MEMBERS];
    Series s[2 * MEMBERS];
    double u[2 * NODES], f[MEMBERS];
    const double scale = 100;
    warren(node, member);
    if (truss_solve(node, NODES, member, MEMBERS, u, f, NULL) != 0) {
        return -1;
    }
    int tension = 0, compression = 0;
    for (int m = 0; m < MEMBERS; m++) {
        for (int e = 0; e < 2; e++) {
            int j = e ? member[m].b : member[m].a;
            x[MEMBERS + m][e] = node[j].x;
            y[MEMBERS + m][e] = node[j].y;
            x[m][e] = node[j].x + scale * u[2 * j];
            y[m][e] = node[j].y + scale * u[2 * j + 1];
        }
        const char *name = NULL;
        if (f[m] > 1 && !tension++) {
            name = "tension";
        } else if (f[m] < -1 && !compression++) {
            name = "compression";
        }
        s[m] = (Series){m ? NULL : "deflected shape, 100 times", x[m], y[m], 2, "#aaaaaa", SVG_LINE};
        s[MEMBERS + m] = (Series){name, x[MEMBERS + m], y[MEMBERS + m], 2,
                                  f[m] > 1    ? "#1f77b4"
                                  : f[m] < -1 ? "#d62728"
                                              : "#222222",
                                  SVG_LINE_DOTS};
    }
    double sag = -u[2 * (N / 2) + 1];
    fprintf(values, "| truss-shape.svg | Warren truss, 6 panels, EA = 2e8 N | %d members in tension, %d "
                    "in compression, midspan deflection %.6f mm |\n",
            tension, compression, 1e3 * sag);
    Chart c = {"Warren truss with 10 kN on each inner bottom joint", "x (m)", "y (m)", -0.5,
               N * D + 0.5, -2, 3, NULL, 0, 0};
    int rc = svg_plot(fig_path("truss-shape.svg"), &c, s, 2 * MEMBERS);

    static double fx[FINE + 1], fy[FINE + 1], bx[N], by[N], tx[N - 1], ty[N - 1];
    for (int i = 0; i <= FINE; i++) {
        fx[i] = N * D * i / FINE;
        fy[i] = moment(fx[i]) / H / 1e3;
    }
    double worst = 0;
    for (int i = 0; i < N; i++) { /* the bottom chord takes moments about the top joint */
        bx[i] = (i + 0.5) * D;
        by[i] = f[4 * i] / 1e3;
        worst = fmax(worst, fabs(by[i] - moment(bx[i]) / H / 1e3));
        if (i < N - 1) {
            tx[i] = (i + 1) * D;
            ty[i] = -f[4 * i + 3] / 1e3;
            worst = fmax(worst, fabs(ty[i] - moment(tx[i]) / H / 1e3));
        }
    }
    fprintf(values, "| truss-forces.svg | the same truss | largest bottom chord force %.6f kN, largest "
                    "top chord force %.6f kN, M / h at midspan %.6f kN; largest difference %.1e kN |\n",
            by[N / 2], -ty[N / 2 - 1], moment(N * D / 2) / H / 1e3, worst);
    Series g[3] = {{"M(x) / h", fx, fy, FINE + 1, "#888888", SVG_LINE},
                   {"bottom chord, tension", bx, by, N, "#1f77b4", SVG_DOTS},
                   {"top chord, compression", tx, ty, N - 1, "#d62728", SVG_DOTS}};
    Chart cf = {"Chord forces and the bending moment", "x (m)", "force (kN)", 0, N * D, 0, 60, NULL,
                0, 6};
    return rc | svg_plot(fig_path("truss-forces.svg"), &cf, g, 3);
}

static int three_bar(void)
{
    static double fx[FINE + 1], fy[2][FINE + 1], dx[ANGLES], dy[2][ANGLES];
    for (int i = 0; i <= FINE; i++) {
        double c = cos((fx[i] = 85.0 * i / FINE) * 3.14159265358979323846 / 180);
        fy[0][i] = 1 / (1 + 2 * c * c * c);
        fy[1][i] = fy[0][i] * c * c;
    }
    for (int i = 0; i < ANGLES; i++) {
        double t = tan((dx[i] = 5.0 * (i + 1)) * 3.14159265358979323846 / 180), u[8], f[3];
        TrussNode node[4] = {{-t, 1, 1, 1, 0, 0}, {0, 1, 1, 1, 0, 0}, {t, 1, 1, 1, 0, 0},
                             {0, 0, 0, 0, 0, -1}};
        TrussMember member[3] = {{0, 3, 1e3}, {1, 3, 1e3}, {2, 3, 1e3}};
        if (truss_solve(node, 4, member, 3, u, f, NULL) != 0) {
            return -1;
        }
        dy[0][i] = f[1];
        dy[1][i] = f[0];
        if (dx[i] == 45) {
            fprintf(values, "| truss-three-bar.svg | 45 degrees | vertical %.9f P, inclined %.9f P |\n",
                    f[1], f[0]);
        }
    }
    Series s[4] = {{"vertical member", fx, fy[0], FINE + 1, "#1f77b4", SVG_LINE},
                   {"  truss_solve", dx, dy[0], ANGLES, "#1f77b4", SVG_DOTS},
                   {"inclined members", fx, fy[1], FINE + 1, "#ff7f0e", SVG_LINE},
                   {"  truss_solve", dx, dy[1], ANGLES, "#ff7f0e", SVG_DOTS}};
    Chart c = {"Three-bar truss", "angle to the vertical (degrees)", "force / P", 0, 85, 0, 1.05, NULL,
               0, 5};
    return svg_plot(fig_path("truss-three-bar.svg"), &c, s, 4);
}

int figs_truss(void)
{
    return warren_figures() | three_bar();
}
