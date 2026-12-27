/* Stress around a circular hole in a plate under tension (S08 and S09 of
 * docs/theory/04-stress-concentration.md). */
#include "hole.h"

#include <math.h>
#include <stdlib.h>

static const double HALF_PI = 1.57079632679489661923;

HoleStress kirsch_stress(double a, double sigma, double r, double theta)
{
    double q = a * a / (r * r), c = cos(2 * theta), s = sin(2 * theta);
    HoleStress h = {r, theta, 0, 0, 0};
    h.rr = sigma / 2 * ((1 - q) + (1 - 4 * q + 3 * q * q) * c);
    h.tt = sigma / 2 * ((1 + q) - (1 + 3 * q * q) * c);
    h.rt = -sigma / 2 * (1 + 2 * q - 3 * q * q) * s;
    return h;
}

/* The quarter plate: lines of nodes at constant radius, numbered outwards, m nodes on each. */
typedef struct {
    int lines, m;
    double *x, *y;
} Mesh;

/* The quadratic Lagrange polynomials on -1, 0, 1 and their derivatives. */
static void lagrange(double s, double n[3], double d[3])
{
    n[0] = s * (s - 1) / 2;
    n[1] = 1 - s * s;
    n[2] = s * (s + 1) / 2;
    d[0] = s - 0.5;
    d[1] = -2 * s;
    d[2] = s + 0.5;
}

static int node_of(const Mesh *g, int er, int et, int k)
{
    return (2 * er + k / 3) * g->m + 2 * et + k % 3;
}

/* The derivatives dn[k] = (dN_k/dx, dN_k/dy) of the nine shape functions of element (er, et) at the
 * local point (s, t), s outwards and t along the angle. Returns the Jacobian determinant. */
static double gradients(const Mesh *g, int er, int et, double s, double t, double dn[9][2])
{
    double ns[3], ds[3], nt[3], dt[3], xs = 0, xt = 0, ys = 0, yt = 0;
    lagrange(s, ns, ds);
    lagrange(t, nt, dt);
    for (int k = 0; k < 9; k++) {
        int n = node_of(g, er, et, k);
        double as = ds[k / 3] * nt[k % 3], at = ns[k / 3] * dt[k % 3];
        xs += as * g->x[n];
        ys += as * g->y[n];
        xt += at * g->x[n];
        yt += at * g->y[n];
    }
    double det = xs * yt - xt * ys;
    for (int k = 0; k < 9; k++) {
        double as = ds[k / 3] * nt[k % 3], at = ns[k / 3] * dt[k % 3];
        dn[k][0] = (as * yt - at * ys) / det;
        dn[k][1] = (at * xs - as * xt) / det;
    }
    return det;
}

/* Stress (xx, yy, xy) over E / (1 - nu^2) from the strain (exx, eyy, 2 exy) in plane stress. */
static void elastic(double nu, const double e[3], double s[3])
{
    s[0] = e[0] + nu * e[1];
    s[1] = nu * e[0] + e[1];
    s[2] = (1 - nu) / 2 * e[2];
}

/* The symmetric band matrix keeps a[row][col - row + band] for row - band <= col <= row. */
static double *entry(double *a, int band, int row, int col)
{
    return &a[(size_t)row * (size_t)(band + 1) + (size_t)(col - row + band)];
}

static const double GAUSS_X[3] = {-0.77459666924148337704, 0, 0.77459666924148337704};
static const double GAUSS_W[3] = {5.0 / 9, 8.0 / 9, 5.0 / 9};

static void add_element(const Mesh *g, int er, int et, double nu, const char *held, int band,
                        double *a)
{
    for (int q = 0; q < 9; q++) {
        double dn[9][2];
        double det = gradients(g, er, et, GAUSS_X[q / 3], GAUSS_X[q % 3], dn);
        double w = det * GAUSS_W[q / 3] * GAUSS_W[q % 3];
        for (int j = 0; j < 18; j++) {
            /* The strain of a unit displacement of degree of freedom j, and its stress. */
            const double e[3] = {j % 2 ? 0 : dn[j / 2][0], j % 2 ? dn[j / 2][1] : 0,
                                 j % 2 ? dn[j / 2][0] : dn[j / 2][1]};
            double s[3];
            elastic(nu, e, s);
            int col = 2 * node_of(g, er, et, j / 2) + j % 2;
            for (int i = 0; i < 18; i++) {
                int row = 2 * node_of(g, er, et, i / 2) + i % 2;
                if (row >= col && !held[row] && !held[col]) {
                    double f = i % 2 ? dn[i / 2][1] * s[1] + dn[i / 2][0] * s[2]
                                     : dn[i / 2][0] * s[0] + dn[i / 2][1] * s[2];
                    *entry(a, band, row, col) += w * f;
                }
            }
        }
    }
}

/* The nodal forces of the traction (cos theta, 0) on the outer edge. */
static void add_traction(const Mesh *g, int er, int et, double *p)
{
    for (int q = 0; q < 3; q++) {
        double n[3], d[3], x = 0, y = 0, dx = 0, dy = 0;
        lagrange(GAUSS_X[q], n, d);
        for (int k = 0; k < 3; k++) {
            int node = node_of(g, er, et, 6 + k);
            x += n[k] * g->x[node];
            y += n[k] * g->y[node];
            dx += d[k] * g->x[node];
            dy += d[k] * g->y[node];
        }
        double w = GAUSS_W[q] * hypot(dx, dy) * x / hypot(x, y);
        for (int k = 0; k < 3; k++) {
            p[2 * node_of(g, er, et, 6 + k)] += w * n[k];
        }
    }
}

/* Solve a x = p for the band matrix a = l l^T; x replaces p. Returns -1 when a is not positive
 * definite. */
static int band_solve(double *a, double *p, int n, int band)
{
    for (int i = 0; i < n; i++) {
        int first = i > band ? i - band : 0;
        for (int j = first; j <= i; j++) {
            double s = *entry(a, band, i, j);
            for (int k = j > band ? (j - band > first ? j - band : first) : first; k < j; k++) {
                s -= *entry(a, band, i, k) * *entry(a, band, j, k);
            }
            if (j < i) {
                *entry(a, band, i, j) = s / *entry(a, band, j, j);
            } else if (s > 0) {
                *entry(a, band, i, i) = sqrt(s);
            } else {
                return -1;
            }
        }
        for (int k = first; k < i; k++) {
            p[i] -= *entry(a, band, i, k) * p[k];
        }
        p[i] /= *entry(a, band, i, i);
    }
    for (int i = n - 1; i >= 0; i--) {
        p[i] /= *entry(a, band, i, i);
        for (int k = i > band ? i - band : 0; k < i; k++) {
            p[k] -= *entry(a, band, i, k) * p[i];
        }
    }
    return 0;
}

/* The polar stresses at the nodes from the displacements u, averaged over the elements around. */
static void nodal_stress(const Mesh *g, const HolePlate *plate, const double *u, HoleStress *out)
{
    for (int er = 0; er < plate->nr; er++) {
        for (int et = 0; et < plate->ntheta; et++) {
            for (int k = 0; k < 9; k++) {
                double dn[9][2], e[3] = {0, 0, 0}, s[3];
                gradients(g, er, et, k / 3 - 1, k % 3 - 1, dn);
                for (int j = 0; j < 9; j++) {
                    const double *v = &u[2 * node_of(g, er, et, j)];
                    e[0] += dn[j][0] * v[0];
                    e[1] += dn[j][1] * v[1];
                    e[2] += dn[j][1] * v[0] + dn[j][0] * v[1];
                }
                elastic(plate->nu, e, s);
                int line = 2 * er + k / 3, at = 2 * et + k % 3;
                int shared = (line % 2 == 0 && line > 0 && line < g->lines - 1 ? 2 : 1) *
                             (at % 2 == 0 && at > 0 && at < g->m - 1 ? 2 : 1);
                HoleStress *h = &out[line * g->m + at];
                double c = cos(h->theta), n = sin(h->theta), f = plate->sigma / shared;
                h->rr += f * (s[0] * c * c + s[1] * n * n + 2 * s[2] * c * n);
                h->tt += f * (s[0] * n * n + s[1] * c * c - 2 * s[2] * c * n);
                h->rt += f * ((s[1] - s[0]) * c * n + s[2] * (c * c - n * n));
            }
        }
    }
}

int hole_plate_stress(const HolePlate *plate, HoleStress *out)
{
    if (!(plate->a > 0) || !(plate->outer > plate->a) || !isfinite(plate->outer) ||
        !isfinite(plate->sigma) || !(plate->nu >= 0) || !(plate->nu < 0.5) || plate->nr < 1 ||
        plate->ntheta < 1) {
        return -1;
    }
    Mesh g = {2 * plate->nr + 1, 2 * plate->ntheta + 1, NULL, NULL};
    int nodes = g.lines * g.m, n = 2 * nodes, band = 4 * g.m + 5;
    g.x = malloc((size_t)nodes * sizeof *g.x);
    g.y = malloc((size_t)nodes * sizeof *g.y);
    char *held = calloc((size_t)n, 1);
    double *a = calloc((size_t)n * (size_t)(band + 1), sizeof *a);
    double *p = calloc((size_t)n, sizeof *p);
    int rc = -1;
    if (g.x && g.y && held && a && p) {
        for (int i = 0; i < nodes; i++) { /* lengths in units of a */
            int line = i / g.m, at = i % g.m;
            double r = pow(plate->outer / plate->a, (double)line / (g.lines - 1));
            double theta = HALF_PI * at / (g.m - 1);
            g.x[i] = at == g.m - 1 ? 0 : r * cos(theta);
            g.y[i] = r * sin(theta);
            held[2 * i] = at == g.m - 1; /* u_x = 0 on x = 0, u_y = 0 on y = 0, by symmetry */
            held[2 * i + 1] = at == 0;
            out[i] = (HoleStress){plate->a * r, theta, 0, 0, 0};
        }
        for (int er = 0; er < plate->nr; er++) {
            for (int et = 0; et < plate->ntheta; et++) {
                add_element(&g, er, et, plate->nu, held, band, a);
            }
        }
        for (int et = 0; et < plate->ntheta; et++) {
            add_traction(&g, plate->nr - 1, et, p);
        }
        for (int i = 0; i < n; i++) {
            if (held[i]) {
                *entry(a, band, i, i) = 1;
                p[i] = 0;
            }
        }
        rc = band_solve(a, p, n, band);
        if (rc == 0) {
            nodal_stress(&g, plate, p, out);
        }
    }
    free(g.x);
    free(g.y);
    free(held);
    free(a);
    free(p);
    return rc;
}
