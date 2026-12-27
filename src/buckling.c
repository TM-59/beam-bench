/* Euler buckling of columns by Hermite beam finite elements (S04 and S05 of
 * docs/theory/02-column-buckling.md). */
#include "buckling.h"

int column_buckling(double length, double ei, BeamEnd left, BeamEnd right, int elements, int modes,
                    double *load, double *shape)
{
    (void)length, (void)ei, (void)left, (void)right;
    (void)elements, (void)modes, (void)load, (void)shape;
    return -1; /* not implemented yet */
}
