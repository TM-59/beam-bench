/* Dense linear algebra for the models. */
#include "linalg.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

int solve_linear(double *a, double *b, int m)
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

/* b = l l^T in place, l in the lower triangle. */
static int cholesky(double *b, int n)
{
    for (int j = 0; j < n; j++) {
        double d = b[j * n + j], top = d;
        for (int k = 0; k < j; k++) {
            d -= b[j * n + k] * b[j * n + k];
        }
        if (!(d > 1e-14 * top)) {
            return -1;
        }
        b[j * n + j] = sqrt(d);
        for (int i = j + 1; i < n; i++) {
            double s = b[i * n + j];
            for (int k = 0; k < j; k++) {
                s -= b[i * n + k] * b[j * n + k];
            }
            b[i * n + j] = s / b[j * n + j];
        }
    }
    return 0;
}

/* a <- l^-1 a l^-T for the lower-triangular l. */
static void reduce(double *a, const double *l, int n)
{
    for (int side = 0; side < 2; side++) {
        for (int c = 0; c < n; c++) {
            for (int i = 0; i < n; i++) {
                double s = a[i * n + c];
                for (int k = 0; k < i; k++) {
                    s -= l[i * n + k] * a[k * n + c];
                }
                a[i * n + c] = s / l[i * n + i];
            }
        }
        for (int i = 0; i < n; i++) { /* transpose, so that the second pass acts from the right */
            for (int j = 0; j < i; j++) {
                double t = a[i * n + j];
                a[i * n + j] = a[j * n + i];
                a[j * n + i] = t;
            }
        }
    }
}

/* Diagonalise the symmetric a by cyclic Jacobi rotations, collecting them in the columns of v. */
static int jacobi(double *a, double *v, int n)
{
    memset(v, 0, (size_t)n * (size_t)n * sizeof *v);
    for (int i = 0; i < n; i++) {
        v[i * n + i] = 1;
    }
    for (int sweep = 0; sweep < 60; sweep++) {
        int rotations = 0;
        for (int p = 0; p < n; p++) {
            for (int q = p + 1; q < n; q++) {
                double apq = a[p * n + q], app = a[p * n + p], aqq = a[q * n + q];
                if (!(fabs(apq) > 1e-17 * sqrt(fabs(app)) * sqrt(fabs(aqq)))) {
                    continue;
                }
                rotations++;
                double theta = (aqq - app) / (2 * apq);
                double t = (theta >= 0 ? 1 : -1) / (fabs(theta) + sqrt(theta * theta + 1));
                double c = 1 / sqrt(t * t + 1), s = t * c;
                for (int k = 0; k < n; k++) {
                    double akp = a[k * n + p], akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for (int k = 0; k < n; k++) {
                    double apk = a[p * n + k], aqk = a[q * n + k];
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                    double vkp = v[k * n + p], vkq = v[k * n + q];
                    v[k * n + p] = c * vkp - s * vkq;
                    v[k * n + q] = s * vkp + c * vkq;
                }
                a[p * n + q] = a[q * n + p] = 0;
            }
        }
        if (rotations == 0) {
            return 0;
        }
    }
    return -1;
}

int symmetric_eigen(double *a, double *b, int n, double *lambda, double *x)
{
    if (n < 1 || cholesky(b, n) != 0) {
        return -1;
    }
    double *v = malloc((size_t)n * (size_t)n * sizeof *v);
    if (!v) {
        return -1;
    }
    reduce(a, b, n);
    int rc = jacobi(a, v, n);
    for (int j = 0; j < n && rc == 0; j++) { /* selection sort of the eigenpairs */
        int low = j;
        for (int k = j + 1; k < n; k++) {
            low = a[k * n + k] < a[low * n + low] ? k : low;
        }
        lambda[j] = a[low * n + low];
        a[low * n + low] = a[j * n + j];
        for (int i = 0; i < n; i++) {
            double t = v[i * n + low];
            v[i * n + low] = v[i * n + j];
            v[i * n + j] = t;
        }
        for (int i = n - 1; i >= 0 && x; i--) { /* x = l^-T v */
            double s = v[i * n + j];
            for (int k = i + 1; k < n; k++) {
                s -= b[k * n + i] * x[k * n + j];
            }
            x[i * n + j] = s / b[i * n + i];
        }
    }
    free(v);
    return rc;
}
