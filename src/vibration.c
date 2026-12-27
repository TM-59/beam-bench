/* Natural frequencies of beams by Hermite beam finite elements (S13 and S14 of
 * docs/theory/06-beam-vibration.md). */
#include "vibration.h"
#include "hermite.h"
#include "linalg.h"

#include <math.h>
#include <stdlib.h>

int beam_frequencies(double length, double ei, double rho_a, BeamEnd left, BeamEnd right,
                     int elements, int modes, double *omega, double *shape)
{
    if (!(length > 0) || !isfinite(length) || !(ei > 0) || !isfinite(ei) || !(rho_a > 0) ||
        !isfinite(rho_a) || elements < 2 || modes < 1) {
        return -1;
    }
    size_t most = 2 * (size_t)(elements + 1);
    int *dof = malloc(most * sizeof *dof);
    double *k = calloc(most * most, sizeof *k), *m = calloc(most * most, sizeof *m);
    double *x = malloc(most * most * sizeof *x), *lambda = malloc(most * sizeof *lambda);
    int rc = -1;
    if (dof && k && m && x && lambda) {
        double ke[4][4], ge[4][4], me[4][4]; /* on the unit length; lambda = (beta L)^4 */
        hermite_element(1.0 / elements, ke, ge);
        hermite_mass(1.0 / elements, me);
        int n = hermite_dofs(elements, left, right, dof);
        hermite_assemble(elements, dof, ke, n, k);
        hermite_assemble(elements, dof, me, n, m);
        rc = modes <= n ? symmetric_eigen(k, m, n, lambda, x) : -1;
        double unit = sqrt(ei / rho_a) / (length * length);
        for (int j = 0; j < modes && rc == 0; j++) {
            omega[j] = lambda[j] > 0 ? unit * sqrt(lambda[j]) : 0; /* rounding of a rigid motion */
            if (shape) {
                hermite_shape(x, n, j, dof, elements, shape + j * (elements + 1));
            }
        }
    }
    free(dof);
    free(k);
    free(m);
    free(x);
    free(lambda);
    return rc;
}
