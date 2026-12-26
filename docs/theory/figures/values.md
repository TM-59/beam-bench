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
