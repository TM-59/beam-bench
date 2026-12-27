/* Beam finite elements with cubic Hermite shape functions (S05 of docs/theory/02-column-buckling.md and
 * S14 of docs/theory/06-beam-vibration.md). */
#include "hermite.h"

#include <math.h>

void hermite_element(double h, double k[4][4], double g[4][4])
{
    const double ks[4][4] = {{12, 6 * h, -12, 6 * h},
                             {6 * h, 4 * h * h, -6 * h, 2 * h * h},
                             {-12, -6 * h, 12, -6 * h},
                             {6 * h, 2 * h * h, -6 * h, 4 * h * h}};
    const double gs[4][4] = {{36, 3 * h, -36, 3 * h},
                             {3 * h, 4 * h * h, -3 * h, -h * h},
                             {-36, -3 * h, 36, -3 * h},
                             {3 * h, -h * h, -3 * h, 4 * h * h}};
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            k[i][j] = ks[i][j] / (h * h * h);
            g[i][j] = gs[i][j] / (30 * h);
        }
    }
}

int hermite_dofs(int elements, BeamEnd left, BeamEnd right, int *dof)
{
    int n = 0;
    for (int i = 0; i <= elements; i++) {
        BeamEnd end = i == 0 ? left : i == elements ? right : BEAM_FREE;
        dof[2 * i] = end == BEAM_FREE ? n++ : -1;
        dof[2 * i + 1] = end == BEAM_CLAMPED ? -1 : n++;
    }
    return n;
}

void hermite_assemble(int elements, const int *dof, double e[4][4], int n, double *m)
{
    for (int el = 0; el < elements; el++) {
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                int r = dof[2 * el + i], c = dof[2 * el + j];
                if (r >= 0 && c >= 0) {
                    m[r * n + c] += e[i][j];
                }
            }
        }
    }
}

void hermite_mass(double h, double m[4][4])
{
    const double ms[4][4] = {{156, 22 * h, 54, -13 * h},
                             {22 * h, 4 * h * h, 13 * h, -3 * h * h},
                             {54, 13 * h, 156, -22 * h},
                             {-13 * h, -3 * h * h, -22 * h, 4 * h * h}};
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            m[i][j] = ms[i][j] * h / 420;
        }
    }
}

void hermite_shape(const double *x, int n, int j, const int *dof, int elements, double *shape)
{
    double top = 0;
    for (int i = 0; i <= elements; i++) {
        shape[i] = dof[2 * i] >= 0 ? x[dof[2 * i] * n + j] : 0;
        top = fabs(shape[i]) > fabs(top) ? shape[i] : top;
    }
    for (int i = 0; i <= elements; i++) {
        shape[i] /= top;
    }
}
