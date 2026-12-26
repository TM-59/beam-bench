/* Euler-Bernoulli beam deflection by finite differences of EI w'''' = q (S01-S03 of
 * docs/theory/01-beam-deflection.md). */
#include "beam.h"

#include <math.h>
#include <stdlib.h>

/* The linear system A w = b for the nodes 0..n, with the points outside the beam (ghost nodes
 * -2, -1, n + 1, n + 2) replaced by the boundary conditions. */
typedef struct {
    int n;
    double *a; /* (n + 1) x (n + 1), row-major */
    double *b;
    BeamEnd left, right;
    double ghost_left;  /* the constant term of w_-2 from the free-end condition at x = 0 */
    double ghost_right; /* the constant term of w_n+2 from the free-end condition at x = L */
} System;

/* Add c * w_j to row i, expanding a ghost node into the nodes it stands for. */
static void put(System *s, int i, int j, double c)
{
    int n = s->n;
    if (j >= 0 && j <= n) {
        s->a[(size_t)i * (size_t)(n + 1) + (size_t)j] += c;
    } else if (j == -1) {
        if (s->left == BEAM_CLAMPED) { /* w'(0) = 0: w_-1 = w_1 */
            put(s, i, 1, c);
        } else { /* w''(0) = 0: w_-1 = 2 w_0 - w_1 */
            put(s, i, 0, 2 * c);
            put(s, i, 1, -c);
        }
    } else if (j == n + 1) {
        if (s->right == BEAM_CLAMPED) { /* w'(L) = 0 */
            put(s, i, n - 1, c);
        } else { /* w''(L) = 0 */
            put(s, i, n, 2 * c);
            put(s, i, n - 1, -c);
        }
    } else if (j == -2) {
        /* Free end at x = 0: (w_2 - 2 w_1 + 2 w_-1 - w_-2) / (2 h^3) = P / EI. */
        put(s, i, 2, c);
        put(s, i, 1, -2 * c);
        put(s, i, -1, 2 * c);
        s->b[i] -= c * s->ghost_left;
    } else { /* j == n + 2, free end at x = L: (w_n+2 - 2 w_n+1 + 2 w_n-1 - w_n-2) / (2 h^3) = -P/EI */
        put(s, i, n + 1, 2 * c);
        put(s, i, n - 1, -2 * c);
        put(s, i, n - 2, c);
        s->b[i] -= c * s->ghost_right;
    }
}

/* Gaussian elimination with partial pivoting; the solution replaces b. Returns -1 on a zero pivot. */
static int gauss(double *a, double *b, int m)
{
    double scale = 0;
    for (int k = 0; k < m * m; k++) {
        scale = fabs(a[k]) > scale ? fabs(a[k]) : scale;
    }
    for (int k = 0; k < m; k++) {
        int p = k;
        for (int r = k + 1; r < m; r++) {
            if (fabs(a[r * m + k]) > fabs(a[p * m + k])) {
                p = r;
            }
        }
        if (!(fabs(a[p * m + k]) > 1e-13 * scale)) {
            return -1;
        }
        if (p != k) {
            for (int c = 0; c < m; c++) {
                double t = a[k * m + c];
                a[k * m + c] = a[p * m + c];
                a[p * m + c] = t;
            }
            double t = b[k];
            b[k] = b[p];
            b[p] = t;
        }
        for (int r = k + 1; r < m; r++) {
            double f = a[r * m + k] / a[k * m + k];
            if (f != 0) {
                for (int c = k; c < m; c++) {
                    a[r * m + c] -= f * a[k * m + c];
                }
                b[r] -= f * b[k];
            }
        }
    }
    for (int k = m - 1; k >= 0; k--) {
        double sum = b[k];
        for (int c = k + 1; c < m; c++) {
            sum -= a[k * m + c] * b[c];
        }
        b[k] = sum / a[k * m + k];
    }
    return 0;
}

/* Whether the supports remove both rigid-body motions w = a + b x. */
static int held(BeamEnd left, BeamEnd right)
{
    return left == BEAM_CLAMPED || right == BEAM_CLAMPED ||
           (left == BEAM_PINNED && right == BEAM_PINNED);
}

int beam_deflection(const Beam *beam, int n, double *w)
{
    if (n < 4 || !(beam->length > 0) || !(beam->ei > 0) || !(beam->load_at >= 0) ||
        !(beam->load_at <= beam->length) || !isfinite(beam->q) || !isfinite(beam->load) ||
        beam->left < BEAM_CLAMPED || beam->left > BEAM_FREE || beam->right < BEAM_CLAMPED ||
        beam->right > BEAM_FREE || !held(beam->left, beam->right)) {
        return -1;
    }
    int m = n + 1;
    double h = beam->length / n;
    double h4 = h * h * h * h / beam->ei;
    int k = (int)lround(beam->load_at / h);
    System s = {n, calloc((size_t)m * (size_t)m, sizeof(double)), calloc((size_t)m, sizeof(double)),
                beam->left, beam->right, 0, 0};
    if (!s.a || !s.b) {
        free(s.a);
        free(s.b);
        return -1;
    }
    /* A point load at a free end enters its shear condition; at a held end the support takes it. */
    if (k == 0 && beam->left == BEAM_FREE) {
        s.ghost_left = -2 * h * h * h * beam->load / beam->ei;
    }
    if (k == n && beam->right == BEAM_FREE) {
        s.ghost_right = -2 * h * h * h * beam->load / beam->ei;
    }
    static const double stencil[5] = {1, -4, 6, -4, 1};
    for (int i = 0; i <= n; i++) {
        if ((i == 0 && beam->left != BEAM_FREE) || (i == n && beam->right != BEAM_FREE)) {
            put(&s, i, i, 1); /* w_i = 0 at a clamp or a pin */
            continue;
        }
        for (int d = -2; d <= 2; d++) {
            put(&s, i, i + d, stencil[d + 2]);
        }
        s.b[i] += beam->q * h4;
        if (i == k && i > 0 && i < n) {
            s.b[i] += beam->load / h * h4;
        }
    }
    int rc = gauss(s.a, s.b, m);
    if (rc == 0) {
        for (int i = 0; i <= n; i++) {
            w[i] = s.b[i];
        }
    }
    free(s.a);
    free(s.b);
    return rc;
}
