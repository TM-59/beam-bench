/* Natural frequencies of beams by Hermite beam finite elements (S13 and S14 of
 * docs/theory/06-beam-vibration.md). */
#include "vibration.h"

int beam_frequencies(double length, double ei, double rho_a, BeamEnd left, BeamEnd right,
                     int elements, int modes, double *omega, double *shape)
{
    (void)length, (void)ei, (void)rho_a, (void)left, (void)right;
    (void)elements, (void)modes, (void)omega, (void)shape;
    return -1; /* not implemented yet */
}
