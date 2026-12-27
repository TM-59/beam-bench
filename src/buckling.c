/* Euler buckling of columns by Hermite beam finite elements (S04 and S05 of
 * docs/theory/02-column-buckling.md). */
#include "buckling.h"
#include "hermite.h"
#include "linalg.h"

#include <math.h>
#include <stdlib.h>

int column_buckling(double length, double ei, BeamEnd left, BeamEnd right, int elements, int modes,
                    double *load, double *shape)
{
    int clamped = left == BEAM_CLAMPED || right == BEAM_CLAMPED;
    int pinned = left == BEAM_PINNED && right == BEAM_PINNED;
    if (!(length > 0) || !isfinite(length) || !(ei > 0) || !isfinite(ei) || elements < 2 ||
        modes < 1 || !(clamped || pinned)) {
        return -1;
    }
    size_t most = 2 * (size_t)(elements + 1);
    int *dof = malloc(most * sizeof *dof);
    double *k = calloc(most * most, sizeof *k), *g = calloc(most * most, sizeof *g);
    double *x = malloc(most * most * sizeof *x), *mu = malloc(most * sizeof *mu);
    int rc = -1;
    if (dof && k && g && x && mu) {
        double ke[4][4], ge[4][4]; /* on the unit length; the load scales as EI / L^2 */
        hermite_element(1.0 / elements, ke, ge);
        int n = hermite_dofs(elements, left, right, dof);
        hermite_assemble(elements, dof, ke, n, k);
        hermite_assemble(elements, dof, ge, n, g);
        /* G v = mu K v: the largest mu belongs to the lowest load. */
        rc = modes <= n ? symmetric_eigen(g, k, n, mu, x) : -1;
        for (int j = 0; j < modes && rc == 0; j++) {
            load[j] = ei / (length * length) / mu[n - 1 - j];
            if (shape) {
                hermite_shape(x, n, n - 1 - j, dof, elements, shape + j * (elements + 1));
            }
        }
    }
    free(dof);
    free(k);
    free(g);
    free(x);
    free(mu);
    return rc;
}
