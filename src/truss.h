/* Pin-jointed plane trusses by the direct stiffness method. */
#ifndef TRUSS_H
#define TRUSS_H

typedef struct {
    double x, y;           /* position, m */
    int fixed_x, fixed_y;  /* non-zero when a support holds the displacement along the axis */
    double load_x, load_y; /* load on the joint, N */
} TrussNode;

typedef struct {
    int a, b;  /* the joints at the ends */
    double ea; /* axial rigidity EA > 0, N */
} TrussMember;

/* Solve the truss: the joint displacements u[2 i], u[2 i + 1] (m), the member forces force[m]
 * (N, tension positive) and, unless reaction is NULL, the support reactions reaction[2 i],
 * reaction[2 i + 1] (N, zero where the joint is free). Returns 0, or -1 when a member joins a joint
 * to itself, to a coincident joint or to one that does not exist, EA <= 0, nothing is free to move
 * or the truss is a mechanism. */
int truss_solve(const TrussNode *nodes, int nnodes, const TrussMember *members, int nmembers,
                double *u, double *force, double *reaction);

#endif
