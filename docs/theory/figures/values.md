# Measured values

Written by `make theory-figs` (tests/theory_figs.c); do not edit by hand.

L = 2 m, EI = 2e5 N m^2, P = 1 kN, q = 500 N/m. e_n is the largest nodal error over the largest closed-form deflection.

| Figure | Point | Value |
|---|---|---|
| cantilever.svg | cantilever, tip load, x = 2.0 m, n = 100 | 13.334000 mm (closed form 13.333333 mm), relative difference 5.00e-05 |
| cantilever.svg | cantilever, uniform, x = 2.0 m, n = 100 | 5.000500 mm (closed form 5.000000 mm), relative difference 1.00e-04 |
| cantilever.svg | free-clamped against clamped-free read backwards, n = 100 | largest difference 3.4e-10 of the tip deflection |
| supported.svg | pinned, uniform, x = 1.0 m, n = 100 | 0.520875 mm (closed form 0.520833 mm), relative difference 8.00e-05 |
| supported.svg | pinned, midspan load, x = 1.0 m, n = 100 | 0.833500 mm (closed form 0.833333 mm), relative difference 2.00e-04 |
| supported.svg | clamped, uniform, x = 1.0 m, n = 100 | 0.104250 mm (closed form 0.104167 mm), relative difference 8.00e-04 |
| convergence.svg | cantilever, tip load | e_n for n = 10..320: 5.000e-03, 1.250e-03, 3.125e-04, 7.812e-05, 1.953e-05, 4.878e-06; order 80 to 160: 2.000, 160 to 320: 2.001 |
| convergence.svg | cantilever, uniform | e_n for n = 10..320: 1.000e-02, 2.500e-03, 6.250e-04, 1.562e-04, 3.906e-05, 9.761e-06; order 80 to 160: 2.000, 160 to 320: 2.001 |
| convergence.svg | pinned, uniform | e_n for n = 10..320: 8.000e-03, 2.000e-03, 5.000e-04, 1.250e-04, 3.125e-05, 7.811e-06; order 80 to 160: 2.000, 160 to 320: 2.000 |
| convergence.svg | pinned, midspan load | e_n for n = 10..320: 2.000e-02, 5.000e-03, 1.250e-03, 3.125e-04, 7.812e-05, 1.953e-05; order 80 to 160: 2.000, 160 to 320: 2.000 |
| convergence.svg | clamped, uniform | e_n for n = 10..320: 8.000e-02, 2.000e-02, 5.000e-03, 1.250e-03, 3.125e-04, 7.812e-05; order 80 to 160: 2.000, 160 to 320: 2.000 |
| buckling-loads.svg | pinned-pinned, L = 2 m, 20 elements | 493.481 kN (Euler 493.480 kN), relative difference 8.44e-07 |
| buckling-loads.svg | clamped-free, L = 2 m, 20 elements | 123.370 kN (Euler 123.370 kN), relative difference 5.28e-08 |
| buckling-loads.svg | clamped-clamped, L = 2 m, 20 elements | 1973.947 kN (Euler 1973.921 kN), relative difference 1.35e-05 |
| buckling-loads.svg | clamped-pinned, L = 2 m, 20 elements | 1009.540 kN (Euler 1009.536 kN), relative difference 3.53e-06 |
| buckling-convergence.svg | pinned-pinned | relative error with 2, 4, 8, 16 elements: 7.522e-03, 5.121e-04, 3.277e-05, 2.060e-06; order 8 to 16: 3.991 |
| buckling-convergence.svg | clamped-free | relative error with 2, 4, 8, 16 elements: 5.121e-04, 3.277e-05, 2.060e-06, 1.290e-07; order 8 to 16: 3.998 |
| buckling-convergence.svg | clamped-clamped | relative error with 2, 4, 8, 16 elements: 1.321e-02, 7.522e-03, 5.121e-04, 3.277e-05; order 8 to 16: 3.966 |
| buckling-convergence.svg | clamped-pinned | relative error with 2, 4, 8, 16 elements: 2.566e-02, 2.055e-03, 1.357e-04, 8.599e-06; order 8 to 16: 3.980 |
| truss-shape.svg | Warren truss, 6 panels, EA = 2e8 N | 12 members in tension, 11 in compression, midspan deflection 8.993271 mm |
| truss-forces.svg | the same truss | largest bottom chord force 51.000000 kN, largest top chord force -54.000000 kN, M / h at midspan 54.000000 kN; largest difference 1.4e-13 kN |
| truss-three-bar.svg | 45 degrees | vertical 0.585786438 P, inclined 0.292893219 P |
| hole-edge.svg | outer radius 40 a, 24 x 12 elements, nu = 0.3 | peak 3.013702 sigma at 90 degrees, -1.012528 sigma at 0 |
| hole-section.svg | Kirsch at r = 5 a | 1.022400 sigma across the tension, 0.017600 sigma along it |
| hole-outer.svg | outer radius 3 a | peak 4.218712 sigma (exact 4.218750 sigma) |
| hole-outer.svg | outer radius 4 a | peak 3.627943 sigma (exact 3.626667 sigma) |
| hole-outer.svg | outer radius 5 a | peak 3.387279 sigma (exact 3.385417 sigma) |
| hole-outer.svg | outer radius 10 a | peak 3.095047 sigma (exact 3.091521 sigma) |
| hole-outer.svg | outer radius 20 a | peak 3.028184 sigma (exact 3.022594 sigma) |
| hole-outer.svg | outer radius 40 a | peak 3.013702 sigma (exact 3.005631 sigma) |
| fatigue-sn.svg | 600 MPa | N = 82.6909, failure in cycle 83 |
| fatigue-sn.svg | 500 MPa | N = 512.0000, failure in cycle 512 |
| fatigue-sn.svg | 400 MPa | N = 4768.3716, failure in cycle 4769 |
| fatigue-sn.svg | 350 MPa | N = 18125.4819, failure in cycle 18126 |
| fatigue-sn.svg | 300 MPa | N = 84675.4390, failure in cycle 84676 |
| fatigue-sn.svg | 250 MPa | N = 524288.0000, failure in cycle 524288 |
| fatigue-sn.svg | 200 MPa | N = 4882812.5000, failure in cycle 4882813 |
| fatigue-damage.svg | 100 x 400 MPa, 1000 x 300 MPa, 5000 x 250 MPa | damage 0.042318 per program, 6100 / damage = 144146 cycles; failure in cycle 140884 with the largest first, 146326 with the smallest first |
| fatigue-rainflow.svg | ASTM E1049 example, in the order of counting | range 3: 0.5, range 4: 0.5, range 4: 1.0, range 8: 0.5, range 9: 0.5, range 8: 0.5, range 6: 0.5 |
