# 3. Pin-jointed trusses by the direct stiffness method

A roof truss or a lattice bridge carries its load by the tension and compression of straight members that meet at joints. When there are just enough members, equilibrium of the joints alone gives every force; with more members than that, the forces depend on how stiff each member is. The direct stiffness method treats both cases the same way, as a finite-element model whose elements are the members, and finds the joint displacements first. The model is compared with the method of joints and the method of sections, which know nothing of stiffness. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S06 — Statically determinate trusses: the stiffness method gives the forces of the method of joints

**Statement.** A member between the joints $a$ and $b$, of length $\ell$, direction $\mathbf{e} = (\mathbf{x}_b - \mathbf{x}_a) / \ell$ and axial rigidity $EA$, carries the force (tension positive)

$$F = \frac{EA}{\ell}\, \mathbf{e} \cdot (\mathbf{u}_b - \mathbf{u}_a),$$

and every free joint is in equilibrium, $\sum_m F_m \mathbf{e}_m + \mathbf{p} = 0$, with $\mathbf{e}_m$ pointing away from the joint. If the truss is rigid and has as many members and support reactions as equations of equilibrium, $m + r = 2j$, the forces follow from equilibrium alone and do not depend on $EA$. For a Warren truss of $n$ panels of length $d$ and height $h$ on two supports, the method of sections gives them in terms of the bending moment $M$ and the shear force $V$ of a simply supported beam with the same loads:

$$F_\text{bottom} = \frac{M(x_\text{top joint})}{h}, \qquad F_\text{top} = -\frac{M(x_\text{bottom joint})}{h}, \qquad F_\text{diagonal} = \pm \frac{V}{\sin \theta}.$$

The work of the loads is twice the strain energy (Clapeyron): $\sum_i \mathbf{p}_i \cdot \mathbf{u}_i = \sum_m F_m^2 \ell_m / (EA)_m$.

![A Warren truss, its deflected shape and the sign of the member forces](figures/truss-shape.svg)

*Figure: a Warren truss of 6 panels ($d = 3$ m, $h = 2.5$ m) with 10 kN on each inner bottom joint, solved by `truss_solve`: members in tension (blue) and in compression (red), and the deflected shape in grey with the displacements magnified 100 times.*

![Chord forces of the Warren truss against the bending moment](figures/truss-forces.svg)

*Figure: the chord forces of the same truss from `truss_solve` (dots, each at the joint about which its section takes moments) on the bending moment $M(x) / h$ of the simply supported beam (line).*

**Assumptions and where they break.** The joints are frictionless pins, the loads act at the joints and the members are straight, so each member carries an axial force only; welded or gusseted joints add secondary bending. The displacements are small against the member lengths and equilibrium is written for the undeformed shape. A compressed member must also stay below its buckling load of S04, which this model does not check.

**Derivation outline.** Summing the member forces at the free joints gives $\mathbf{K}\mathbf{u} = \mathbf{p}$, each member adding $(EA / \ell)\,\mathbf{e}\mathbf{e}^T$ to the diagonal blocks of its joints and subtracting it from the off-diagonal ones. The solution satisfies equilibrium at every free joint, and in a determinate truss only one set of member forces does, so it must be that of the method of joints. Cutting a panel of the Warren truss and taking moments about the joint where the two other cut members meet gives each chord force; vertical equilibrium of the part left of the cut gives the diagonals. See McGuire, Gallagher and Ziemian, *Matrix Structural Analysis*, chapters 2 and 3, and Hibbeler, *Structural Analysis*, chapter 3.

**Code.** `truss_solve` in `src/truss.c` assembles $\mathbf{K}$ over the free displacements, solves it with `solve_linear` from `src/linalg.c`, and computes the member forces from the displacements and the reactions from the member forces.

**Check.** `test_method_of_joints`: 200 cantilever trusses of 3 to 11 triangles with random joint positions, rigidities between $10^6$ and $10^8$ N and random loads; every member force equals that of the method of joints within $1 \times 10^{-10}$ of the largest force of the truss, and every joint is in equilibrium within $1 \times 10^{-10}$ of the load scale of 1 kN. `test_method_of_sections`: Warren trusses of 2 to 10 panels; the member forces, both reactions and the work of the loads agree with the formulas above within $1 \times 10^{-10}$. Measured: member forces within $5.3 \times 10^{-13}$ of the method of joints and $2.2 \times 10^{-14}$ of the method of sections. In the truss of the figure 12 members are in tension and 11 in compression, and the largest chord force is 54 kN $= M / h$ at midspan.

## S07 — One member too many: the three-bar truss, and mechanisms

**Statement.** Three members of equal $EA$ hang from a ceiling and meet at a joint a height $h$ below it, one vertical and two at the angle $\theta$ to it. Under a load $P$ downwards on the joint

$$F_\text{vertical} = \frac{P}{1 + 2\cos^3\theta}, \qquad F_\text{inclined} = \frac{P \cos^2\theta}{1 + 2\cos^3\theta}, \qquad \delta = \frac{F_\text{vertical}\, h}{EA}.$$

A truss has a unique solution if and only if no joint can move without changing the length of a member; otherwise it is a mechanism and $\mathbf{K}$ is singular. A square of four members is a mechanism, and one diagonal makes it a truss.

![Forces of the three-bar truss against the angle](figures/truss-three-bar.svg)

*Figure: the member forces of the three-bar truss divided by $P$, from the closed form (lines) and from `truss_solve` (dots).*

**Assumptions and where they break.** Those of S06. The truss is free of initial stress: in a redundant truss a member cut slightly too long, or a change of temperature, causes forces without any load. A truss that is only infinitesimally movable (two collinear members with a load across them) also has a singular $\mathbf{K}$ and is refused, although it would carry load after a finite deflection.

**Derivation outline.** Vertical equilibrium is $F_v + 2F_i\cos\theta = P$. The joint moves down by $\delta$; the vertical member lengthens by $\delta$ and the inclined ones, of length $h / \cos\theta$, by $\delta\cos\theta$, so $F_i = F_v\cos^2\theta$. The two equations give the forces. $\mathbf{u}^T\mathbf{K}\mathbf{u} = \sum_m (EA / \ell)_m\, (\mathbf{e}_m \cdot \Delta\mathbf{u}_m)^2$ is zero exactly when no member changes its length. See Timoshenko, *Strength of Materials*, part I, chapter 1.

**Code.** `truss_solve` in `src/truss.c`; it returns $-1$ when `solve_linear` meets a vanishing pivot.

**Check.** `test_three_bar_truss`: for $\theta = 15°, 30°, 45°, 60°, 75°$ the three forces are within $1 \times 10^{-10}$ of the largest one and the deflection is within $1 \times 10^{-10}$ of $\delta$ (relative). `test_truss_refusals`: the square with a diagonal is solved, the square without one is refused, and so are $EA = 0$, a member from a joint to itself, a member to a missing joint and two coincident joints. Measured: forces within $2.5 \times 10^{-16}$ and the deflection within $2.2 \times 10^{-16}$ of the closed form; at 45° the vertical member carries $0.585786\,P$ and each inclined one $0.292893\,P$.
