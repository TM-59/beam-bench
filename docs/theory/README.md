# Theory handbook

Why the models are correct, from the repository alone: every law and formula the code relies on, each stated in Markdown **with a figure**, its assumptions, a derivation outline or a reference, the place in the code that implements it, and the test that checks it numerically within a stated tolerance.

- Conventions: SI units; $x$ runs along the beam from $0$ to $L$; the deflection $w(x)$, the uniform load $q$ and the point load $P$ are positive in the same direction (along the load); $EI$ is the flexural rigidity, constant along the beam; a grid of $n$ intervals has the nodes $x_i = i h$, $h = L / n$, $i = 0, \dots, n$.
- The reference curves are the closed forms of the engineering tables, written out in the tests independently of `src/beam.c`.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Euler–Bernoulli beam deflection](01-beam-deflection.md) — the cantilever, beams supported at both ends, the discrete problem and its order of accuracy
2. [Euler buckling of columns](02-column-buckling.md) — the buckling load for four pairs of ends, the finite-element load as an upper bound
3. [Pin-jointed trusses](03-truss.md) — the direct stiffness method against the method of joints and the method of sections, the three-bar truss, mechanisms
4. [Stress concentration around a hole](04-stress-concentration.md) — Kirsch's stresses with the peak of three times the remote tension, the peak in a round plate of finite radius
5. [Fatigue life](05-fatigue.md) — S–N curves, Miner's rule for block loading, rainflow counting
6. [Natural frequencies of a beam](06-beam-vibration.md) — the frequencies and mode shapes for four pairs of ends, rigid-body modes, the finite-element frequency as an upper bound

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 cantilever: PL^3/(3EI), qL^4/(8EI)"] --> S03["S03 unique exactly when the supports hold; error falls as h^2"]
    S02["S02 pinned and clamped at both ends: 5qL^4/(384EI), PL^3/(48EI), qL^4/(384EI)"] --> S03
    S04["S04 buckling load pi^2 EI / (KL)^2"] --> S05["S05 finite-element load: upper bound, error falls as h^4"]
    S01 --> S04
    S06["S06 determinate truss: forces from equilibrium alone"] --> S07["S07 redundant truss: forces follow the stiffness; mechanisms"]
    S08["S08 Kirsch: hoop stress sigma (1 - 2 cos 2 theta), peak 3 sigma"] --> S09["S09 finite plate: higher peak, falls to 3 sigma as (a/R)^2"]
    S10["S10 Basquin: S = sigma_f (2N)^b"] --> S11["S11 Miner: failure when the sum of n/N is 1"]
    S12["S12 rainflow counting of an irregular history"] --> S11
    S13["S13 natural frequencies (beta L)^2 sqrt(EI / (rho A L^4))"] --> S14["S14 finite-element frequency: upper bound, error falls as h^4"]
    S01 --> S13
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | A cantilever clamped at $x = 0$ satisfies $EI\,w'''' = q$ with $w(0) = w'(0) = 0$, $w''(L) = 0$, $EI\,w'''(L) = -P$; its tip deflects by $PL^3 / (3EI)$ under a tip load and $qL^4 / (8EI)$ under a uniform load, and clamping the other end gives the mirror image | [1](01-beam-deflection.md) | `figures/cantilever.svg` | `src/beam.c#beam_deflection` | `tests/test_beam.c#test_cantilever` |
| S02 | Pinned at both ends, the midspan deflection is $5qL^4 / (384EI)$ under a uniform load and $PL^3 / (48EI)$ under a midspan point load; clamped at both ends it is $qL^4 / (384EI)$ | [1](01-beam-deflection.md) | `figures/supported.svg` | `src/beam.c#beam_deflection` | `tests/test_beam.c#test_supported_beams` |
| S03 | The finite-difference system has a unique solution exactly when the supports exclude a rigid-body motion, and then its largest error falls as $h^2$ | [1](01-beam-deflection.md) | `figures/convergence.svg` | `src/beam.c#beam_deflection` | `tests/test_beam.c#test_second_order_convergence`, `tests/test_beam.c#test_rejects_mechanisms` |
| S04 | A column under the end load $P$ satisfies $EI\,w'''' + P\,w'' = 0$ and buckles at $P_{cr} = \pi^2 EI / (KL)^2$ with $K = 1, 2, 0.5, 0.699156$ for pinned–pinned, clamped–free, clamped–clamped and clamped–pinned ends | [2](02-column-buckling.md) | `figures/buckling-shapes.svg`, `figures/buckling-loads.svg` | `src/buckling.c#column_buckling` | `tests/test_buckling.c#test_euler_loads`, `tests/test_buckling.c#test_buckling_shapes`, `tests/test_buckling.c#test_buckling_refusals` |
| S05 | The buckling load is the minimum of $\int EI\,w''^2 / \int w'^2$, so the finite-element load is an upper bound, and its relative error falls as $h^4$ | [2](02-column-buckling.md) | `figures/buckling-convergence.svg` | `src/buckling.c#column_buckling` | `tests/test_buckling.c#test_buckling_convergence` |
| S06 | In a rigid truss with $m + r = 2j$ the direct stiffness method gives the member forces of the method of joints, whatever the rigidities; in a Warren truss the chords carry $\pm M / h$ and the diagonals $\pm V / \sin\theta$ | [3](03-truss.md) | `figures/truss-shape.svg`, `figures/truss-forces.svg` | `src/truss.c#truss_solve` | `tests/test_truss.c#test_method_of_joints`, `tests/test_truss.c#test_method_of_sections` |
| S07 | The three-bar truss carries $P / (1 + 2\cos^3\theta)$ in the vertical member and $\cos^2\theta$ times that in the inclined ones; a mechanism has a singular stiffness matrix | [3](03-truss.md) | `figures/truss-three-bar.svg` | `src/truss.c#truss_solve` | `tests/test_truss.c#test_three_bar_truss`, `tests/test_truss.c#test_truss_refusals` |
| S08 | Around a hole in an infinite plate under the tension $\sigma$ the hoop stress at the edge is $\sigma(1 - 2\cos 2\theta)$, with the peak $3\sigma$ across the tension and $-\sigma$ along it, whatever the radius and the elastic constants | [4](04-stress-concentration.md) | `figures/hole-edge.svg`, `figures/hole-section.svg` | `src/hole.c#kirsch_stress`, `src/hole.c#hole_plate_stress` | `tests/test_hole.c#test_kirsch_peak`, `tests/test_hole.c#test_kirsch_closed_form` |
| S09 | In a round plate of radius $R$ the peak is higher than $3\sigma$ and tends to it as $(a / R)^2$ | [4](04-stress-concentration.md) | `figures/hole-outer.svg` | `src/hole.c#hole_plate_stress` | `tests/test_hole.c#test_hole_outer_radius`, `tests/test_hole.c#test_hole_convergence`, `tests/test_hole.c#test_hole_refusals` |
| S10 | Basquin's law $S = \sigma_f'(2N)^b$ gives the cycles to failure $N = \tfrac12 (S / \sigma_f')^{1/b}$ at a constant amplitude | [5](05-fatigue.md) | `figures/fatigue-sn.svg` | `src/fatigue.c#basquin_life`, `src/fatigue.c#cycles_to_failure` | `tests/test_fatigue.c#test_constant_amplitude`, `tests/test_fatigue.c#test_fatigue_limit_and_refusals` |
| S11 | Under repeated blocks the part fails when $\sum n_i / N_i = 1$, after $\sum n_i / \sum (n_i / N_i)$ cycles to within one program, whatever the order | [5](05-fatigue.md) | `figures/fatigue-damage.svg` | `src/fatigue.c#miner_damage`, `src/fatigue.c#cycles_to_failure` | `tests/test_fatigue.c#test_block_loading`, `tests/test_fatigue.c#test_equivalent_amplitude` |
| S12 | Rainflow counting splits an irregular history of $r$ peaks and valleys into full and half cycles that add up to $(r - 1) / 2$ | [5](05-fatigue.md) | `figures/fatigue-rainflow.svg` | `src/fatigue.c#rainflow` | `tests/test_fatigue.c#test_rainflow_example`, `tests/test_fatigue.c#test_rainflow_blocks` |
| S13 | A uniform beam vibrates freely at $\omega_n = (\beta_n L)^2\sqrt{EI / (\rho A L^4)}$ with $\beta_n L$ from the frequency equation of its ends, $\beta_1 L = 1.875104$ for the cantilever; motions as a rigid body have $\omega = 0$ | [6](06-beam-vibration.md) | `figures/vibration-modes.svg` | `src/vibration.c#beam_frequencies` | `tests/test_vibration.c#test_natural_frequencies`, `tests/test_vibration.c#test_cantilever_shapes`, `tests/test_vibration.c#test_rigid_body_modes`, `tests/test_vibration.c#test_vibration_refusals` |
| S14 | With a consistent mass matrix the lowest computed frequency is an upper bound and its relative error falls as $h^4$ | [6](06-beam-vibration.md) | `figures/vibration-convergence.svg` | `src/vibration.c#beam_frequencies` | `tests/test_vibration.c#test_vibration_convergence` |

## Checks and tolerances

The test beam has $L = 2$ m and $EI = 2 \times 10^5$ N m² (a steel section with $E = 200$ GPa and $I = 10^{-6}$ m⁴), under $P = 1$ kN or $q = 500$ N/m. A curve error is $\max_i \lvert w_i - w(x_i) \rvert$ over all $n + 1$ nodes, divided by the largest closed-form deflection; a value that is not a number counts as a failure, and every curve comparison needs all $n + 1$ nodes to be finite.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_cantilever` | $n = 100$: the tip deflection against $PL^3 / (3EI)$ and $qL^4 / (8EI)$; the curve error of both on all 101 nodes; the free–clamped beam against the clamped–free beam read backwards | 0.1 %; 0.1 %; $1 \times 10^{-8}$ of the tip deflection (rounding, about $n^4 \varepsilon$) |
| `test_supported_beams` | $n = 100$: the midspan deflection of the pinned–pinned beam under $q$ and under $P$ at midspan and of the clamped–clamped beam under $q$ against $5qL^4 / (384EI)$, $PL^3 / (48EI)$ and $qL^4 / (384EI)$; the curve error of each on all 101 nodes | 0.1 %; 0.1 % |
| `test_second_order_convergence` | the five beams of S01 and S02 at $n = 20, 40, 80, 160$: $e_n$ falls with every doubling; the observed order $\log_2 (e_{80} / e_{160})$; all five beams compared | strictly; $[1.9, 2.1]$; exact |
| `test_rejects_mechanisms` | the clamped–free, pinned–pinned, clamped–pinned and clamped–clamped beams return 0; the pinned–free, free–pinned and free–free beams, $n = 3$, $L = 0$, $EI = 0$ and a point load at $x = 1.5 L$ return $-1$ | exact |
| `test_euler_loads` | $L = 2$ m, $EI = 2 \times 10^5$ N m², 20 elements, four pairs of ends: the lowest load against $\pi^2 EI / (KL)^2$; the three lowest loads against the roots of the characteristic equations; the column with its ends exchanged | 0.5 %; 0.5 %; $1 \times 10^{-9}$ |
| `test_buckling_shapes` | 20 elements, four pairs of ends: the lowest shape on all 21 nodes against the closed form, both scaled to a largest value of 1 | $1 \times 10^{-3}$ |
| `test_buckling_convergence` | four pairs of ends with 4, 8 and 16 elements: the relative error is positive and falls with every doubling; the observed order between 8 and 16 | strictly; $[3.8, 4.2]$ |
| `test_buckling_refusals` | a clamped–free column is solved; pinned–free, free–pinned and free–free columns, $L = 0$, $EI < 0$, one element and more modes than degrees of freedom return $-1$ | exact |
| `test_method_of_joints` | 200 cantilever trusses with random joints, rigidities ($10^6$ to $10^8$ N) and loads: every member force against the method of joints, over the largest force; the balance of every joint over 1 kN; 200 trusses compared | $1 \times 10^{-10}$; $1 \times 10^{-10}$; exact |
| `test_method_of_sections` | Warren trusses of 2 to 10 panels: member forces against $\pm M / h$ and $\pm V / \sin\theta$, the reactions, the work of the loads against $\sum F^2 \ell / EA$; 9 trusses compared | $1 \times 10^{-10}$ each; exact |
| `test_three_bar_truss` | $\theta = 15°, \dots, 75°$: the member forces and the deflection against the closed form; 5 angles compared | $1 \times 10^{-10}$; exact |
| `test_truss_refusals` | a square with a diagonal is solved; the square without one, $EA = 0$, a member from a joint to itself, a missing joint and coincident joints return $-1$ | exact |
| `test_kirsch_peak` | outer radius $40a$, $24 \times 12$ elements, $\nu = 0, 0.3, 0.45$: the peak against $3\sigma$; the stress at $\theta = 0$ against $-\sigma$; the three stresses at every node up to $5a$ against Kirsch | 2 %; $0.06\sigma$; $0.06\sigma$ |
| `test_kirsch_closed_form` | `kirsch_stress` against the formulas written out in the test, 441 points | $1 \times 10^{-14}\sigma$ |
| `test_hole_outer_radius` | $R / a = 3, 5, 10, 20, 40$: the peak against the exact solution of the round plate; it falls as the plate grows; 5 radii compared | 2 %; strictly; exact |
| `test_hole_convergence` | $R = 10a$, meshes $2 \times 1$ to $64 \times 32$: the error of the peak falls from $8 \times 4$ on; the error with $16 \times 8$; the observed order of the last doubling | strictly; 1 %; at least 1.8 |
| `test_hole_refusals` | a valid plate is solved; $R = a$, $\nu = 0.5$, $\nu < 0$ and an empty mesh return $-1$ | exact |
| `test_constant_amplitude` | $\sigma_f' = 1000$ MPa, $b = -0.1$, 400, 300, 250 and 200 MPa: $N$ against $\tfrac12 (1000 / S)^{10}$; the counted cycle of failure against $\lceil N \rceil$; the ratio of the lives at half the amplitude against 1024 | $1 \times 10^{-12}$; 1 cycle; $1 \times 10^{-12}$ |
| `test_block_loading` | 100 × 400 MPa, 1000 × 300 MPa and 5000 × 250 MPa in all six orders: the counted cycle of failure against the closed form block by block, and against $\sum n_i / \sum (n_i / N_i)$; the damage of a program | 1 cycle; 6100 cycles (one program); $1 \times 10^{-12}$ |
| `test_equivalent_amplitude` | the damage of 6100 cycles at $S_{eq}$ against that of the program | $1 \times 10^{-12}$ |
| `test_rainflow_example` | the example of ASTM E1049: the cycles counted at the ranges 3, 4, 6, 8 and 9 | exact |
| `test_rainflow_blocks` | a sampled history of 60 sine waves each at 400, 300 and 250 MPa: the damage of the counted cycles against Miner's sum of the blocks | the damage of 4 cycles at 400 MPa |
| `test_fatigue_limit_and_refusals` | infinite life below the fatigue limit; 1000 harmless cycles between two harmful ones; a positive exponent, a zero amplitude and a history of one point refused | exact; one program; exact |
| `test_natural_frequencies` | $L = 2$ m, $EI = 2 \times 10^5$ N m², $\rho A = 9.42$ kg/m, 20 elements, four pairs of ends: the three lowest frequencies against the roots of the frequency equations, and against 1.8751, 4.6941, 7.8548 for the cantilever; the beam with its ends exchanged | 0.5 %; $1 \times 10^{-8}$ |
| `test_cantilever_shapes` | the three lowest shapes on all 21 nodes against the closed form, scaled to 1 at the tip | $1 \times 10^{-3}$ |
| `test_vibration_convergence` | four pairs of ends with 4, 8 and 16 elements: the relative error of $\omega_1$ is positive and falls with every doubling; the observed order between 8 and 16 | strictly; $[3.8, 4.2]$ |
| `test_rigid_body_modes` | the two rigid motions of a free–free and the one of a pinned–free beam over the lowest elastic frequency; the elastic frequencies against the clamped–clamped and clamped–pinned roots | $1 \times 10^{-2}$; 0.5 % |
| `test_vibration_refusals` | as many modes as degrees of freedom are solved; one more, $L = 0$, $EI = 0$, $\rho A = 0$ and one element return $-1$ | exact |
| `test_worse_keeps_nan` | the helper `worse` that folds the largest error: `worse(NaN, 1)` and `worse(1, NaN)` are NaN, so an error seeded with NaN for a refused call stays NaN; `worse(1, 2)` and `worse(2, 1)` are 2 | exact |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/linalg.c#solve_linear` | Gaussian elimination with partial pivoting; refuses a system whose pivot vanishes |
| `src/hermite.c#hermite_element`, `src/hermite.c#hermite_dofs`, `src/hermite.c#hermite_assemble` | the element matrices, the free degrees of freedom and the assembly of cubic Hermite beam elements |
| `src/linalg.c#symmetric_eigen` | eigenvalues and eigenvectors of $\mathbf{A}\mathbf{x} = \lambda\mathbf{B}\mathbf{x}$ by Cholesky reduction and Jacobi rotations |
| `src/hermite.c#hermite_mass`, `src/hermite.c#hermite_shape` | the consistent mass matrix of the same elements; the scaled nodal deflections of an eigenvector |
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
