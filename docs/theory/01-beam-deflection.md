# 1. Euler–Bernoulli beam deflection

A slender beam under a transverse load bends, and how far it bends decides whether a floor feels springy, a shelf sags or a crane jib stays within its clearance. The Euler–Bernoulli theory reduces the beam to one fourth-order equation for the deflection $w(x)$ of its axis, $EI\,w'''' = q$, with two boundary conditions at each end that say how the end is held. The model solves that equation by finite differences on a uniform grid, for any pair of the three common supports (clamped, pinned, free), a uniform load and one point load, and compares the result with the closed forms of the engineering tables. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S01 — The cantilever: tip deflection PL³/(3EI) and qL⁴/(8EI)

**Statement.** A beam of length $L$ and flexural rigidity $EI$, clamped at $x = 0$ and free at $x = L$, satisfies $EI\,w'''' = q$ with

$$w(0) = 0, \qquad w'(0) = 0, \qquad w''(L) = 0, \qquad EI\,w'''(L) = -P,$$

where $P$ is a point load at the free end and $q$ a uniform load, both along $+w$. For a tip load alone and for a uniform load alone

$$w(x) = \frac{P x^2 (3L - x)}{6EI}, \quad w(L) = \frac{P L^3}{3EI}; \qquad w(x) = \frac{q x^2 (6L^2 - 4Lx + x^2)}{24EI}, \quad w(L) = \frac{q L^4}{8EI}.$$

Clamping the other end instead ($x = L$ clamped, $x = 0$ free) gives the mirror image $w(L - x)$.

![Cantilever deflection, finite differences against the closed forms](figures/cantilever.svg)

*Figure: the deflection of a cantilever with $L = 2$ m and $EI = 2 \times 10^5$ N m² under a tip load $P = 1$ kN and under a uniform load $q = 500$ N/m, from the closed forms (lines) and from `beam_deflection` with 20 intervals (dots).*

**Assumptions and where they break.** The beam is slender and the deflection small: plane sections stay plane and normal to the axis, shear deformation is neglected, and the curvature is $w''$ rather than $w'' / (1 + w'^2)^{3/2}$. For a beam whose depth is not small against its length (roughly $L / h < 10$) the Timoshenko theory, which adds shear deformation, gives larger deflections; for deflections comparable to $L$ the linear theory no longer applies. $EI$ is constant along the beam and the material is linear elastic. The clamp is perfectly rigid.

**Derivation outline.** With no distributed load, $EI\,w'''' = 0$ makes $w$ a cubic; the conditions at the clamp remove the constant and linear terms, $w''(L) = 0$ and $EI\,w'''(L) = -P$ fix the other two, giving the first curve. With $q$ alone, $w$ is a quartic whose $x^4$ coefficient is $q / (24EI)$, and the same four conditions (with $P = 0$) give the second. Both are the standard entries of the tables of beam deflections, for example in Gere and Goodno, *Mechanics of Materials*, and in Young and Budynas, *Roark's Formulas for Stress and Strain*, table 8.1. The mirror image follows from substituting $x \to L - x$, which leaves $w''''$ and $w''$ unchanged and reverses the signs of $w'$ and $w'''$.

**Code.** `beam_deflection` in `src/beam.c` writes the five-point stencil $(w_{i-2} - 4w_{i-1} + 6w_i - 4w_{i+1} + w_{i+2}) / h^4 = q / EI$ at every node that is not held at $w = 0$, removes the points outside the beam with the boundary conditions ($w_{-1} = w_1$ at a clamp; $w_{-1} = 2w_0 - w_1$ where $w'' = 0$; the central third difference of $w$ equal to $\mp P / EI$ at a free end) and solves the linear system by Gaussian elimination with partial pivoting.

**Check.** `test_cantilever`: with 100 intervals, the tip deflection under the tip load and under the uniform load is within 0.1 % of $PL^3 / (3EI)$ and $qL^4 / (8EI)$, and on all 101 nodes the computed curve differs from the closed form by at most 0.1 % of the tip deflection. The free–clamped beam gives the reversed curve of the clamped–free beam to $1 \times 10^{-8}$ of the tip deflection: the two systems are mirror images and differ only in the order of the rounding errors, which the condition number of about $n^4$ amplifies to some $n^4 \varepsilon \approx 2 \times 10^{-8}$ at most. Measured: 13.334000 mm against 13.333333 mm and 5.000500 mm against 5.000000 mm at the tip (relative $5.0 \times 10^{-5}$ and $1.0 \times 10^{-4}$), mirror image within $3.4 \times 10^{-10}$.

## S02 — Beams supported at both ends: 5qL⁴/(384EI), PL³/(48EI) and qL⁴/(384EI)

**Statement.** A beam pinned at both ends ($w = w'' = 0$ at $x = 0$ and $x = L$) under a uniform load $q$, and under a point load $P$ at midspan, deflects by

$$w(x) = \frac{q x (L^3 - 2Lx^2 + x^3)}{24EI}, \quad w\!\left(\tfrac{L}{2}\right) = \frac{5 q L^4}{384 EI}; \qquad w(x) = \frac{P x (3L^2 - 4x^2)}{48 EI} \ (x \le \tfrac{L}{2}), \quad w\!\left(\tfrac{L}{2}\right) = \frac{P L^3}{48 EI}.$$

A beam clamped at both ends ($w = w' = 0$ at both ends) under a uniform load deflects by

$$w(x) = \frac{q x^2 (L - x)^2}{24 EI}, \qquad w\!\left(\tfrac{L}{2}\right) = \frac{q L^4}{384 EI},$$

five times less than the pinned beam: clamping the ends is a boundary condition, not a different equation.

![Deflection of beams supported at both ends, finite differences against the closed forms](figures/supported.svg)

*Figure: the deflection of a pinned–pinned beam under $q = 500$ N/m and under $P = 1$ kN at midspan, and of a clamped–clamped beam under $q = 500$ N/m ($L = 2$ m, $EI = 2 \times 10^5$ N m²), from the closed forms (lines) and from `beam_deflection` with 20 intervals (dots).*

**Assumptions and where they break.** Those of S01. A pin carries no moment and lets the end rotate freely; a real support lies between a pin and a clamp, and so does the real deflection, between $qL^4 / (384EI)$ and $5qL^4 / (384EI)$. The point load acts at a single point, so the closed form has a jump in the shear force $-EI\,w'''$ under it; in the model it acts at a grid node.

**Derivation outline.** The pinned beam is statically determinate: the bending moment is $q x (L - x) / 2$, and integrating $EI\,w'' = -q x (L - x) / 2$ twice with $w(0) = w(L) = 0$ gives the first curve. Under the midspan load the moment is $P x / 2$ for $x \le L / 2$; integrating with $w(0) = 0$ and $w'(L/2) = 0$ (symmetry) gives the second. The clamped beam is statically indeterminate: the quartic $w = q x^4 / (24EI) + a x^3 + b x^2 + c x + d$ with $w = w' = 0$ at both ends gives $w = q x^2 (L - x)^2 / (24EI)$. See the same tables as in S01.

**Code.** `beam_deflection` in `src/beam.c`, as in S01, with the row $w_i = 0$ at a held end; a point load at an interior node $k$ enters as the load density $P / h$ at that node.

**Check.** `test_supported_beams`: with 100 intervals, the midspan deflections of the three beams are within 0.1 % of $5qL^4 / (384EI)$, $PL^3 / (48EI)$ and $qL^4 / (384EI)$, and on all 101 nodes of each beam the computed curve differs from the closed form by at most 0.1 % of the midspan deflection. Measured at midspan: 0.520875, 0.833500 and 0.104250 mm against 0.520833, 0.833333 and 0.104167 mm (relative $8.0 \times 10^{-5}$, $2.0 \times 10^{-4}$ and $8.0 \times 10^{-4}$).

## S03 — The discrete beam: a unique solution exactly when the supports hold, and second-order accuracy

**Statement.** The finite-difference system has a unique solution if and only if the supports allow no rigid-body motion $w = a + bx$: at least one end is clamped, or both ends are pinned. The pinned–free, free–pinned and free–free beams are mechanisms and have no unique deflection. When the solution is unique, its largest error on the grid falls as $h^2$: with $e_n = \max_i \lvert w_i - w(x_i) \rvert / \max_x \lvert w(x) \rvert$ for $n$ intervals, the observed order $p = \log_2 (e_n / e_{2n})$ tends to 2.

![Largest error against the number of intervals](figures/convergence.svg)

*Figure: $\log_{10} e_n$ against $\log_{10} n$ for the five beams of S01 and S02, $n = 10, 20, \dots, 320$, with a line of slope $-2$ for reference. The measured errors are $e_n = c\,(h / L)^2$ to four digits, with $c = 0.5, 1, 0.8, 2$ and $8$; at $n = 320$ rounding starts to show (order 2.001 between 160 and 320).*

**Assumptions and where they break.** The order 2 is the order of the central differences in the stencil and in the boundary conditions; it holds for smooth loads and for a point load placed on a node. A point load between two nodes would be moved to the nearest one and the error would fall only as $h$. For large $n$ the condition number of the system grows as $n^4$, so rounding eventually stops the error from falling; the checks stay at $n \le 160$, where the discretisation error is far above the rounding.

**Derivation outline.** Rigid motions satisfy $w'''' = 0$, $w'' = 0$ and $w''' = 0$ everywhere, so they solve the homogeneous problem with free ends; a clamp sets $w = w' = 0$ at one point, which removes both $a$ and $b$, a pin removes one combination, and two pins remove both. The stencil differs from $w''''$ by $h^2 w^{(6)} / 6$, and the central differences in the boundary conditions by $O(h^2)$; for the pinned beam the system factorises into two second-difference problems, $M$ then $w$, each of which is second-order accurate (LeVeque, *Finite Difference Methods for Ordinary and Partial Differential Equations*, chapter 2).

**Code.** `beam_deflection` in `src/beam.c` returns $-1$ for a beam whose supports allow a rigid-body motion, for fewer than 4 intervals, for $L \le 0$ or $EI \le 0$, and for a point load outside $[0, L]$; it also returns $-1$ if a pivot vanishes.

**Check.** `test_second_order_convergence`: for each of the five beams of S01 and S02, $e_n$ falls with every doubling from $n = 20$ to $n = 160$ and the observed order between $n = 80$ and $n = 160$ lies in $[1.9, 2.1]$. `test_rejects_mechanisms`: the four held combinations (clamped–free, pinned–pinned, clamped–pinned, clamped–clamped) are solved, and the three mechanisms and the four kinds of bad input are refused. Measured: order 2.000 for all five beams; 4 of 4 held beams solved and 7 of 7 refusals.
