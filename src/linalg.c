/* Dense linear algebra for the models. */
#include "linalg.h"

#include <math.h>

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
