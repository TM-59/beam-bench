/* Pin-jointed plane trusses by the direct stiffness method (S06 and S07 of
 * docs/theory/03-truss.md). */
#include "truss.h"
#include "linalg.h"

#include <math.h>
#include <stdlib.h>

/* The unit vector from joint a to joint b of a member, and its length. */
static double direction(const TrussNode *nodes, const TrussMember *m, double e[2])
{
    double dx = nodes[m->b].x - nodes[m->a].x, dy = nodes[m->b].y - nodes[m->a].y;
    double length = hypot(dx, dy);
    e[0] = dx / length;
    e[1] = dy / length;
    return length;
}

static int valid(const TrussNode *nodes, int nnodes, const TrussMember *members, int nmembers)
{
    for (int m = 0; m < nmembers; m++) {
        const TrussMember *t = &members[m];
        if (t->a < 0 || t->a >= nnodes || t->b < 0 || t->b >= nnodes || t->a == t->b ||
            !(t->ea > 0) || !isfinite(t->ea)) {
            return 0;
        }
        double e[2], length = direction(nodes, t, e);
        if (!(length > 0) || !isfinite(length)) {
            return 0;
        }
    }
    return nnodes > 1 && nmembers > 0;
}

/* Add the stiffness of one member to the n x n matrix k of the free displacements. */
static void add_member(const TrussMember *m, const double e[2], double length, const int *dof, int n,
                       double *k)
{
    const int at[4] = {dof[2 * m->a], dof[2 * m->a + 1], dof[2 * m->b], dof[2 * m->b + 1]};
    const double g[4] = {-e[0], -e[1], e[0], e[1]}; /* the elongation per unit displacement */
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            if (at[i] >= 0 && at[j] >= 0) {
                k[at[i] * n + at[j]] += m->ea / length * g[i] * g[j];
            }
        }
    }
}

int truss_solve(const TrussNode *nodes, int nnodes, const TrussMember *members, int nmembers,
                double *u, double *force, double *reaction)
{
    if (!valid(nodes, nnodes, members, nmembers)) {
        return -1;
    }
    size_t all = 2 * (size_t)nnodes;
    int *dof = malloc(all * sizeof *dof), n = 0;
    double *k = calloc(all * all, sizeof *k), *p = calloc(all, sizeof *p), e[2];
    int rc = -1;
    if (dof && k && p) {
        for (int i = 0; i < nnodes; i++) {
            const TrussNode *q = &nodes[i];
            for (int axis = 0; axis < 2; axis++) {
                int held = axis ? q->fixed_y : q->fixed_x;
                dof[2 * i + axis] = held ? -1 : n;
                if (!held) {
                    p[n++] = axis ? q->load_y : q->load_x;
                }
            }
        }
        for (int m = 0; m < nmembers; m++) {
            double length = direction(nodes, &members[m], e);
            add_member(&members[m], e, length, dof, n, k);
        }
        rc = n > 0 ? solve_linear(k, p, n) : -1;
    }
    if (rc == 0) {
        for (size_t i = 0; i < all; i++) {
            u[i] = dof[i] >= 0 ? p[dof[i]] : 0;
            if (reaction) { /* what the members do not balance of the load at a held joint */
                double load = i % 2 ? nodes[i / 2].load_y : nodes[i / 2].load_x;
                reaction[i] = dof[i] >= 0 ? 0 : -load;
            }
        }
        for (int m = 0; m < nmembers; m++) {
            int a = members[m].a, b = members[m].b;
            double length = direction(nodes, &members[m], e);
            force[m] = members[m].ea / length *
                       (e[0] * (u[2 * b] - u[2 * a]) + e[1] * (u[2 * b + 1] - u[2 * a + 1]));
            for (int axis = 0; axis < 2 && reaction; axis++) {
                reaction[2 * a + axis] -= dof[2 * a + axis] < 0 ? force[m] * e[axis] : 0;
                reaction[2 * b + axis] += dof[2 * b + axis] < 0 ? force[m] * e[axis] : 0;
            }
        }
    }
    free(dof);
    free(k);
    free(p);
    return rc;
}
