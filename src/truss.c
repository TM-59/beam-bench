/* Pin-jointed plane trusses by the direct stiffness method (S06 and S07 of
 * docs/theory/03-truss.md). */
#include "truss.h"

int truss_solve(const TrussNode *nodes, int nnodes, const TrussMember *members, int nmembers,
                double *u, double *force, double *reaction)
{
    (void)nodes, (void)nnodes, (void)members, (void)nmembers;
    (void)u, (void)force, (void)reaction;
    return -1; /* not implemented yet */
}
