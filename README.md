# beam-bench

Mechanics of materials and structures in C11: beam deflection, buckling, trusses, fatigue and vibration, each checked against theory.

Plain C11 with only `libm`. Every law, formula or theorem the code relies on is stated in the theory handbook ([docs/theory](docs/theory/README.md)) with a figure, the function that implements it and the test that checks it numerically.

## Models

### Euler–Bernoulli beam deflection

The deflection $w(x)$ of a slender beam satisfies $EI\,w'''' = q$ with two conditions at each end: a clamp holds $w = w' = 0$, a pin $w = w'' = 0$, a free end $w'' = 0$ and a shear force equal to the end load. `beam_deflection` solves it by the five-point finite-difference stencil on a uniform grid, with ghost nodes for the end conditions, a uniform load and one point load, and refuses supports that let the beam move as a rigid body ([src/beam.c](src/beam.c), theory in [docs/theory/01-beam-deflection.md](docs/theory/01-beam-deflection.md)).

![Cantilever deflection, finite differences against the closed forms](docs/theory/figures/cantilever.svg)

![Largest error against the number of intervals](docs/theory/figures/convergence.svg)

What `make test` compares with theory (measured on the current code; $L = 2$ m, $EI = 2 \times 10^5$ N m², $P = 1$ kN, $q = 500$ N/m, 100 intervals):

| Check | Measured | Theory | Tolerance |
|---|---|---|---|
| Cantilever, tip load: tip deflection | 13.334000 mm (relative $5.0 \times 10^{-5}$) | $PL^3 / (3EI) = 13.333333$ mm | 0.1 % |
| Cantilever, uniform load: tip deflection | 5.000500 mm (relative $1.0 \times 10^{-4}$) | $qL^4 / (8EI) = 5$ mm | 0.1 % |
| Pinned at both ends, uniform load: midspan | 0.520875 mm (relative $8.0 \times 10^{-5}$) | $5qL^4 / (384EI) = 0.520833$ mm | 0.1 % |
| Pinned at both ends, midspan load: midspan | 0.833500 mm (relative $2.0 \times 10^{-4}$) | $PL^3 / (48EI) = 0.833333$ mm | 0.1 % |
| Clamped at both ends, uniform load: midspan | 0.104250 mm (relative $8.0 \times 10^{-4}$) | $qL^4 / (384EI) = 0.104167$ mm | 0.1 % |
| Whole curves on all 101 nodes, five beams | largest error at most 0.08 % of the peak | the closed forms | 0.1 % |
| Observed order of the largest error, 80 to 160 intervals | 2.000 for all five beams | 2 | $[1.9, 2.1]$ |
| Supports | 4 of 4 held beams solved; pinned–free, free–pinned, free–free and 4 bad inputs refused | unique exactly when no rigid-body motion is possible | exact |

### Euler buckling of columns

A slender column under the end load $P$ satisfies $EI\,w'''' + P\,w'' = 0$ and stays straight up to $P_{cr} = \pi^2 EI / (KL)^2$, where the effective length factor $K$ depends only on the ends. `column_buckling` finds the load as an eigenvalue of cubic Hermite beam elements with a geometric stiffness matrix ([src/buckling.c](src/buckling.c), theory in [docs/theory/02-column-buckling.md](docs/theory/02-column-buckling.md)).

![Lowest buckling shapes of the four columns](docs/theory/figures/buckling-shapes.svg)

Measured with 20 elements, $L = 2$ m, $EI = 2 \times 10^5$ N m² (tolerance 0.5 %):

| Ends | $K$ | Measured | $\pi^2 EI / (KL)^2$ | Relative difference |
|---|---|---|---|---|
| Pinned–pinned | 1 | 493.481 kN | 493.480 kN | $8.4 \times 10^{-7}$ |
| Clamped–free | 2 | 123.370 kN | 123.370 kN | $5.3 \times 10^{-8}$ |
| Clamped–clamped | 0.5 | 1973.947 kN | 1973.921 kN | $1.4 \times 10^{-5}$ |
| Clamped–pinned | 0.699156 | 1009.540 kN | 1009.536 kN | $3.5 \times 10^{-6}$ |

The computed load is an upper bound and its error falls as $h^4$: the observed order between 8 and 16 elements is 3.97 to 4.00.

### Pin-jointed trusses

`truss_solve` finds the joint displacements, member forces and support reactions of any plane truss by the direct stiffness method and refuses mechanisms ([src/truss.c](src/truss.c), theory in [docs/theory/03-truss.md](docs/theory/03-truss.md)). In a statically determinate truss the forces must be those of the method of joints, whatever the rigidities; in a redundant one they follow the stiffness of the members.

![A Warren truss, its deflected shape and the sign of the member forces](docs/theory/figures/truss-shape.svg)

| Check | Measured | Tolerance |
|---|---|---|
| 200 random determinate trusses against the method of joints | largest difference $5.3 \times 10^{-13}$ of the largest force | $1 \times 10^{-10}$ |
| Warren trusses of 2 to 10 panels against the method of sections | $2.2 \times 10^{-14}$ | $1 \times 10^{-10}$ |
| Three-bar truss (one redundant member), five angles | $2.5 \times 10^{-16}$ | $1 \times 10^{-10}$ |

### Stress concentration around a hole

At the edge of a round hole in a wide plate under the tension $\sigma$ the hoop stress is $\sigma(1 - 2\cos 2\theta)$: three times the remote stress across the tension, whatever the size of the hole. `hole_plate_stress` finds the stresses with biquadratic finite elements, without using the closed form ([src/hole.c](src/hole.c), theory in [docs/theory/04-stress-concentration.md](docs/theory/04-stress-concentration.md)).

![Hoop stress along the edge of the hole](docs/theory/figures/hole-edge.svg)

| Check ($24 \times 12$ elements, $\nu = 0.3$) | Measured | Theory | Tolerance |
|---|---|---|---|
| Peak, outer radius $40a$ | $3.0137\sigma$ | $3\sigma$ (Kirsch) | 2 % |
| Edge along the tension | $-1.0125\sigma$ | $-\sigma$ | $0.06\sigma$ |
| Peak, outer radius $5a$ | $3.3873\sigma$ | $3.3854\sigma$ (round plate, exact) | 2 % |
| Order of the error of the peak, last doubling | 1.92 | 2 | at least 1.8 |

### Fatigue life

Basquin's law $S = \sigma_f'(2N)^b$ gives the life at one stress amplitude, Miner's rule adds the damage $n_i / N_i$ of blocks of different amplitudes, and rainflow counting (ASTM E1049) finds the cycles of an irregular history ([src/fatigue.c](src/fatigue.c), theory in [docs/theory/05-fatigue.md](docs/theory/05-fatigue.md)). `cycles_to_failure` applies the load cycle by cycle, so the cycle in which the part fails can be compared with the closed form.

![Damage against the applied cycles for two orders of the blocks](docs/theory/figures/fatigue-damage.svg)

| Check ($\sigma_f' = 1000$ MPa, $b = -0.1$) | Measured | Closed form | Tolerance |
|---|---|---|---|
| 400 MPa, constant | fails in cycle 4769 | $N = 4768.37$ | 1 cycle |
| 200 MPa, constant | fails in cycle 4 882 813 | $N = 4\,882\,812.5$ | 1 cycle |
| Three-level block program, six orders | cycles 140 884 to 146 326 | the same cycles, block by block | 1 cycle |
| Rainflow example of ASTM E1049 | 0.5, 1.5, 0.5, 1, 0.5 cycles | the standard | exact |

### Natural frequencies of a beam

A uniform beam with the mass per length $\rho A$ rings at $\omega_n = (\beta_n L)^2 \sqrt{EI / (\rho A L^4)}$, where $\beta_n L$ solves the frequency equation of its ends. `beam_frequencies` finds the frequencies and the mode shapes with Hermite beam elements and a consistent mass matrix, for any pair of clamped, pinned and free ends ([src/vibration.c](src/vibration.c), theory in [docs/theory/06-beam-vibration.md](docs/theory/06-beam-vibration.md)).

![The three lowest shapes of the cantilever](docs/theory/figures/vibration-modes.svg)

Measured with 20 elements (tolerance 0.5 % on $\omega_n$):

| Ends | $\beta_n L$ measured | Roots of the frequency equation |
|---|---|---|
| Clamped–free | 1.875104, 4.694096, 7.854822 | 1.875104, 4.694091, 7.854757 |
| Pinned–pinned | 3.141593, 6.283206, 9.424938 | 3.141593, 6.283185, 9.424778 |
| Clamped–clamped | 4.730046, 7.853269, 10.995954 | 4.730041, 7.853205, 10.995608 |
| Clamped–pinned | 3.926604, 7.068621, 10.210415 | 3.926602, 7.068583, 10.210176 |

## Running

```sh
make               # build the tests and the figure generator
make test          # the models against theory (about a second)
make check         # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## Planned models

Mechanics of materials and structures: Torsion of circular shafts, Mohr's circle and principal stresses, Thin-walled pressure vessels.

## License

MIT, see [LICENSE](LICENSE).
