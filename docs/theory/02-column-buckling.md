# 2. Euler buckling of columns

A slender column under a growing axial load stays straight until, at a sharply defined load, it bows out sideways. That load does not depend on the strength of the material, only on its stiffness, the length and the way the ends are held, so a strong thin strut can fail far below its yield stress. The model finds the load as the eigenvalue of a finite-element beam with an axial force and compares it with Euler's formula. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S04 — The buckling load P_cr = π²EI/(KL)²

**Statement.** A column of length $L$ and flexural rigidity $EI$ under the compressive end load $P$ has a bent equilibrium state $w \ne 0$ satisfying

$$EI\,w'''' + P\,w'' = 0$$

and its end conditions only for the loads $P_j = EI\,k_j^2$, where $k_j L$ are the positive roots of a characteristic equation. The lowest of them is

$$P_{cr} = \frac{\pi^2 EI}{(KL)^2},$$

with the effective length factor $K$ of the end conditions:

| Ends | Characteristic equation | Lowest $kL$ | $K$ | Shape $w(x)$ |
|---|---|---|---|---|
| pinned–pinned | $\sin kL = 0$ | $\pi$ | 1 | $\sin kx$ |
| clamped–free | $\cos kL = 0$ | $\pi / 2$ | 2 | $1 - \cos kx$ |
| clamped–clamped | $\sin(kL/2)\,\big(\tan(kL/2) - kL/2\big) = 0$ | $2\pi$ | 0.5 | $1 - \cos kx$ |
| clamped–pinned | $\tan kL = kL$ | 4.493409 | 0.699156 | $\sin kx - kx + kL\,(1 - \cos kx)$ |

![Lowest buckling shapes of the four columns](figures/buckling-shapes.svg)

*Figure: the lowest buckling shape for the four pairs of ends, scaled to a largest deflection of 1, from the closed forms (lines) and from `column_buckling` with 20 elements (dots).*

![Buckling load against the length for the four columns](figures/buckling-loads.svg)

*Figure: $\log_{10} P_{cr}$ against $\log_{10} L$ for $EI = 2 \times 10^5$ N m²: Euler's formula (lines) and `column_buckling` with 20 elements (dots). Every line has the slope $-2$.*

**Assumptions and where they break.** The column is straight, slender and linear elastic, the load acts along its axis and keeps its direction. The formula holds while the critical stress $P_{cr} / A$ stays below the proportional limit, that is for a slenderness $KL / r$ above $\pi\sqrt{E / \sigma_p}$ (about 90 to 100 for mild steel); a stockier column yields first, and the tangent-modulus theory or a column code applies. An initial bow or an eccentric load makes the deflection grow from the start, so a real column approaches $P_{cr}$ from below. The eigenvalue gives the load but not the size of the deflection, which the linear theory leaves free.

**Derivation outline.** Equilibrium of a slightly bent element adds the moment of $P$ to the beam equation of S01. Its general solution is $w = A \cos kx + B \sin kx + Cx + D$ with $k^2 = P / EI$. The four end conditions ($w = w' = 0$ at a clamp, $w = w'' = 0$ at a pin, $w'' = 0$ and $EI\,w''' + P\,w' = 0$ at a free end) are homogeneous equations for $A, B, C, D$, and a non-zero solution needs their determinant to vanish, which gives the characteristic equation of the table. See Timoshenko and Gere, *Theory of Elastic Stability*, chapter 2, and Gere and Goodno, *Mechanics of Materials*, chapter 11.

**Code.** `column_buckling` in `src/buckling.c` divides the column into equal elements with the cubic Hermite shape functions, assembles the stiffness matrix $\mathbf{K}$ of $\int EI\,w''^2 dx$ and the geometric matrix $\mathbf{G}$ of $\int w'^2 dx$, removes the held degrees of freedom and solves $\mathbf{G}\mathbf{v} = \mu\,\mathbf{K}\mathbf{v}$; the buckling loads are $1 / \mu$. It refuses the supports that S03 refuses.

**Check.** `test_euler_loads`: with 20 elements, the lowest load of each of the four columns is within 0.5 % of $\pi^2 EI / (KL)^2$ with the tabulated $K$, the three lowest loads are within 0.5 % of $EI\,k_j^2$ with $k_j L$ from the characteristic equations (solved by bisection in the test), and exchanging the ends leaves the load unchanged to $1 \times 10^{-9}$. `test_buckling_shapes`: on all 21 nodes the lowest shape is within $1 \times 10^{-3}$ of the closed form, both scaled to a largest value of 1. `test_buckling_refusals`: the three mechanisms and four kinds of bad input are refused. Measured for $L = 2$ m and $EI = 2 \times 10^5$ N m²: 493.481, 123.370, 1973.947 and 1009.540 kN against 493.480, 123.370, 1973.921 and 1009.536 kN (relative $8.4 \times 10^{-7}$, $5.3 \times 10^{-8}$, $1.4 \times 10^{-5}$ and $3.5 \times 10^{-6}$).

## S05 — The finite-element load is an upper bound whose error falls as h⁴

**Statement.** The buckling load is the minimum of the Rayleigh quotient over all shapes $w$ that satisfy the support conditions on $w$ and $w'$,

$$P_{cr} = \min_{w} \frac{\int_0^L EI\,w''^2\,dx}{\int_0^L w'^2\,dx}.$$

The finite-element load $P_h$ is the minimum of the same quotient over the piecewise cubic shapes on elements of length $h$, so $P_h \ge P_{cr}$, and $P_h / P_{cr} - 1$ falls as $h^4$.

![Relative error of the buckling load against the number of elements](figures/buckling-convergence.svg)

*Figure: $\log_{10}(P_h / P_{cr} - 1)$ against $\log_{10} n$ for $n = 2, 4, 8, 16$ equal elements, with a line of slope $-4$.*

**Assumptions and where they break.** Those of S04 and exact integration of the element matrices. The bound holds for the discrete problem without rounding; once the discretisation error reaches the rounding error of the eigenvalue solver (for many elements) the computed load can fall on either side.

**Derivation outline.** Multiplying the equation of S04 by $w$ and integrating by parts gives the quotient; its stationary values are the buckling loads. The cubic shapes are a subset of the admissible ones, and a minimum over a subset is not smaller. The best cubic approximation of the shape has an error of $O(h^2)$ in $w''$, and at a minimum the quotient is quadratic in that error, hence $O(h^4)$. Strang and Fix, *An Analysis of the Finite Element Method*, chapter 6.

**Code.** `column_buckling` in `src/buckling.c`, as in S04.

**Check.** `test_buckling_convergence`: for each of the four columns the relative error with 4, 8 and 16 elements is positive and falls with every doubling, and the observed order between 8 and 16 elements lies in $[3.8, 4.2]$. Measured orders: 3.991, 3.998, 3.966 and 3.980. With only two elements the clamped–clamped column is still outside the range where the error falls as $h^4$ ($1.3 \times 10^{-2}$ against $7.5 \times 10^{-3}$ with four).
