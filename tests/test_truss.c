/* The direct stiffness method against the method of joints, the method of sections and the
 * three-bar truss (S06 and S07 of docs/theory/03-truss.md). The reference forces are computed here,
 * from equilibrium alone. */
#include "../src/truss.h"
#include "check.h"

#include <math.h>

enum { NODES = 24, MEMBERS = 48 };

static TrussNode node[NODES];
static TrussMember member[MEMBERS];
static double u[2 * NODES], force[MEMBERS], reaction[2 * NODES], want[MEMBERS];

/* A small linear congruential generator, so that every run draws the same trusses. */
static unsigned long long state;
static double uniform(double lo, double hi)
{
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return lo + (hi - lo) * (double)(state >> 11) / 9007199254740992.0;
}

static int solve(int nodes, int members)
{
    for (int i = 0; i < 2 * NODES; i++) {
        u[i] = reaction[i] = NAN;
    }
    for (int m = 0; m < MEMBERS; m++) {
        force[m] = NAN;
    }
    return truss_solve(node, nodes, member, members, u, force, reaction);
}

/* The largest |force - want| over the largest |want|. */
static double force_error(int members)
{
    double err = 0, top = 0;
    for (int m = 0; m < members; m++) {
        err = worse(err, fabs(force[m] - want[m]));
        top = fmax(top, fabs(want[m]));
    }
    return err / top;
}

/* The largest component of the sum of member forces, loads and reactions at a joint. */
static double joint_residual(int nodes, int members)
{
    double r[2 * NODES] = {0}, top = 0;
    for (int m = 0; m < members; m++) {
        const TrussNode *a = &node[member[m].a], *b = &node[member[m].b];
        double dx = b->x - a->x, dy = b->y - a->y, l = hypot(dx, dy);
        r[2 * member[m].a] += force[m] * dx / l;
        r[2 * member[m].a + 1] += force[m] * dy / l;
        r[2 * member[m].b] -= force[m] * dx / l;
        r[2 * member[m].b + 1] -= force[m] * dy / l;
    }
    for (int i = 0; i < nodes; i++) {
        top = worse(top, fabs(r[2 * i] + node[i].load_x + reaction[2 * i]));
        top = worse(top, fabs(r[2 * i + 1] + node[i].load_y + reaction[2 * i + 1]));
    }
    return top;
}

/* The method of joints: at every free joint with one or two unknown member forces, solve the two
 * equations of equilibrium, until all forces are known. Returns 0 when it gets stuck. */
static int method_of_joints(int nodes, int members)
{
    int known[MEMBERS] = {0}, left = members;
    for (int progress = 1; progress && left > 0;) {
        progress = 0;
        for (int i = 0; i < nodes; i++) {
            if (node[i].fixed_x || node[i].fixed_y) {
                continue;
            }
            int open[2], n = 0;
            double ex[2], ey[2], sx = node[i].load_x, sy = node[i].load_y;
            for (int m = 0; m < members; m++) {
                if (member[m].a != i && member[m].b != i) {
                    continue;
                }
                const TrussNode *o = &node[member[m].a == i ? member[m].b : member[m].a];
                double dx = o->x - node[i].x, dy = o->y - node[i].y, l = hypot(dx, dy);
                if (known[m]) {
                    sx += want[m] * dx / l;
                    sy += want[m] * dy / l;
                } else if (n < 2) {
                    open[n] = m;
                    ex[n] = dx / l;
                    ey[n] = dy / l;
                    n++;
                } else {
                    n = 3;
                    break;
                }
            }
            if (n != 2) {
                continue;
            }
            double det = ex[0] * ey[1] - ex[1] * ey[0];
            want[open[0]] = (-sx * ey[1] + sy * ex[1]) / det;
            want[open[1]] = (-sy * ex[0] + sx * ey[0]) / det;
            known[open[0]] = known[open[1]] = 1;
            left -= 2;
            progress = 1;
        }
    }
    return left == 0;
}

/* S06: 200 cantilever trusses of 3 to 11 triangles with random joints, rigidities and loads. */
static void test_method_of_joints(void)
{
    double err = 0, residual = 0;
    int compared = 0;
    state = 1;
    for (int c = 0; c < 200; c++) {
        int free_joints = 3 + c % 9, nodes = 2 + free_joints, members = 0;
        for (int i = 0; i < nodes; i++) {
            node[i] = (TrussNode){0.5 * i + uniform(-0.1, 0.1), i % 2 + uniform(-0.1, 0.1),
                                  i < 2, i < 2, 0, 0};
            if (i >= 2) {
                node[i].load_x = uniform(-1000, 1000);
                node[i].load_y = uniform(-1000, 1000);
                member[members++] = (TrussMember){i - 2, i, uniform(1e6, 1e8)};
                member[members++] = (TrussMember){i - 1, i, uniform(1e6, 1e8)};
            }
        }
        int joints = method_of_joints(nodes, members);
        compared += solve(nodes, members) == 0 && joints;
        err = worse(err, force_error(members));
        residual = worse(residual, joint_residual(nodes, members) / 1000);
    }
    printf("  %d of 200 trusses compared\n", compared);
    CHECK_LE(err, 1e-10);
    CHECK_LE(residual, 1e-10);
    CHECK(compared == 200);
}

/* A Warren truss of n panels of length d and height h on two supports, with the load p down on each
 * inner bottom joint. Bottom joints 0..n, then top joints; want[] from the method of sections. */
static int warren(int n, double d, double h, double p, int *members)
{
    double r = p * (n - 1) / 2, slope = hypot(d / 2, h) / h;
    int m = 0;
    for (int i = 0; i <= n; i++) {
        node[i] = (TrussNode){i * d, 0, i == 0, i == 0 || i == n, 0, i > 0 && i < n ? -p : 0};
    }
    for (int i = 0; i < n; i++) {
        node[n + 1 + i] = (TrussNode){(i + 0.5) * d, h, 0, 0, 0, 0};
        double shear = r - i * p, before = p * d * i; /* i loads left of the cut in panel i */
        /* Bending moments of the simply supported beam at the top joint and at the next bottom one. */
        double mid = r * (i + 0.5) * d - before * (i / 2.0);
        double next = r * (i + 1) * d - before * (i + 1) / 2;
        want[m] = mid / h;
        member[m++] = (TrussMember){i, i + 1, 2e7};
        want[m] = -shear * slope;
        member[m++] = (TrussMember){i, n + 1 + i, 1e7};
        want[m] = shear * slope;
        member[m++] = (TrussMember){n + 1 + i, i + 1, 5e6};
        if (i < n - 1) {
            want[m] = -next / h;
            member[m++] = (TrussMember){n + 1 + i, n + 2 + i, 3e7};
        }
    }
    *members = m;
    return 2 * n + 1;
}

/* S06: the Warren truss against the method of sections, and Clapeyron's theorem. */
static void test_method_of_sections(void)
{
    double err = 0, err_r = 0, err_w = 0;
    int compared = 0;
    for (int n = 2; n <= 10; n++) {
        const double d = 3, h = 2.5, p = 1e4;
        int members, nodes = warren(n, d, h, p, &members);
        compared += solve(nodes, members) == 0;
        err = worse(err, force_error(members));
        err_r = worse(err_r, fabs(reaction[1] / (p * (n - 1) / 2) - 1));
        err_r = worse(err_r, fabs(reaction[2 * n + 1] / (p * (n - 1) / 2) - 1));
        double work = 0, energy = 0;
        for (int i = 0; i < nodes; i++) {
            work += node[i].load_x * u[2 * i] + node[i].load_y * u[2 * i + 1];
        }
        for (int m = 0; m < members; m++) {
            const TrussNode *a = &node[member[m].a], *b = &node[member[m].b];
            energy += want[m] * want[m] * hypot(b->x - a->x, b->y - a->y) / member[m].ea;
        }
        err_w = worse(err_w, fabs(work / energy - 1));
    }
    printf("  %d of 9 trusses compared\n", compared);
    CHECK_LE(err, 1e-10);
    CHECK_LE(err_r, 1e-10);
    CHECK_LE(err_w, 1e-10);
    CHECK(compared == 9);
}

/* S07: the symmetric three-bar truss, one redundant member. */
static void test_three_bar_truss(void)
{
    const double p = 5e3, h = 1.5, ea = 2e7;
    double err_f = 0, err_u = 0;
    int compared = 0;
    for (int deg = 15; deg <= 75; deg += 15) {
        double t = deg * 3.14159265358979323846 / 180, c = cos(t);
        node[0] = (TrussNode){-h * tan(t), h, 1, 1, 0, 0};
        node[1] = (TrussNode){0, h, 1, 1, 0, 0};
        node[2] = (TrussNode){h * tan(t), h, 1, 1, 0, 0};
        node[3] = (TrussNode){0, 0, 0, 0, 0, -p};
        for (int m = 0; m < 3; m++) {
            member[m] = (TrussMember){m, 3, ea};
        }
        want[1] = p / (1 + 2 * c * c * c);
        want[0] = want[2] = want[1] * c * c;
        compared += solve(4, 3) == 0;
        err_f = worse(err_f, force_error(3));
        err_u = worse(err_u, fabs(u[7] / (-want[1] * h / ea) - 1));
    }
    printf("  %d of 5 angles compared\n", compared);
    CHECK_LE(err_f, 1e-10);
    CHECK_LE(err_u, 1e-10);
    CHECK(compared == 5);
}

/* S07: a square without a diagonal is a mechanism; with one it is a truss. */
static void test_truss_refusals(void)
{
    static const double xy[4][2] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    for (int i = 0; i < 4; i++) {
        node[i] = (TrussNode){xy[i][0], xy[i][1], i == 0, i < 2, i == 3 ? 100 : 0, 0};
        member[i] = (TrussMember){i, (i + 1) % 4, 1e7};
    }
    member[4] = (TrussMember){0, 2, 1e7};
    int solved = solve(4, 5) == 0;
    int refused = solve(4, 4) == -1;
    member[4].ea = 0;
    refused += solve(4, 5) == -1;
    member[4] = (TrussMember){2, 2, 1e7};
    refused += solve(4, 5) == -1;
    member[4] = (TrussMember){0, 4, 1e7};
    refused += solve(4, 5) == -1;
    member[4] = (TrussMember){0, 2, 1e7};
    node[2].x = node[1].x;
    node[2].y = node[1].y;
    refused += solve(4, 5) == -1;
    printf("  %d of 5 mechanisms and bad inputs refused\n", refused);
    CHECK(solved);
    CHECK(solved && refused == 5);
}

int main(void)
{
    RUN(test_method_of_joints);
    RUN(test_method_of_sections);
    RUN(test_three_bar_truss);
    RUN(test_truss_refusals);
    CHECK_DONE();
}
