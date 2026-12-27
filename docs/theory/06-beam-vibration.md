# 6. Natural frequencies of a beam

Strike a beam and it rings at a few definite frequencies. If a machine or the wind excites one of them, the vibration grows until damping or a crack stops it, so the first question of a dynamic design is where these frequencies lie. For a uniform beam they follow from the same stiffness as the static deflection, the mass per length and the ends. The model finds them as eigenvalues of beam finite elements with a consistent mass matrix. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S13 — The frequencies ω_n = (β_nL)² √(EI/(ρAL⁴))

**Statement.** The free vibration $w(x)\cos\omega t$ of a uniform beam with the mass per length $\rho A$ satisfies

$$EI\,w'''' = \rho A\,\omega^2\, w, \qquad \omega_n = (\beta_n L)^2 \sqrt{\frac{EI}{\rho A L^4}},$$

where the numbers $\beta_n L$ are the positive roots of the frequency equation of the ends:

| Ends | Frequency equation | $\beta_1 L$ | $\beta_2 L$ | $\beta_3 L$ |
|---|---|---|---|---|
| clamped–free | $\cos\beta L \cosh\beta L = -1$ | 1.875104 | 4.694091 | 7.854757 |
| pinned–pinned | $\sin\beta L = 0$ | $\pi$ | $2\pi$ | $3\pi$ |
| clamped–clamped | $\cos\beta L \cosh\beta L = 1$ | 4.730041 | 7.853205 | 10.995608 |
| clamped–pinned | $\tan\beta L = \tanh\beta L$ | 3.926602 | 7.068583 | 10.210176 |

The shapes of the cantilever are $w = \cosh\beta x - \cos\beta x - r\,(\sinh\beta x - \sin\beta x)$ with $r = (\cosh\beta L + \cos\beta L) / (\sinh\beta L + \sin\beta L)$. A free–free beam has two rigid motions with $\omega = 0$ and then the frequencies of the clamped–clamped beam; a pinned–free beam has one and then those of the clamped–pinned beam.

![The three lowest shapes of the cantilever](figures/vibration-modes.svg)

*Figure: the three lowest mode shapes of a cantilever, scaled to 1 at the tip, from the closed form (lines) and from `beam_frequencies` with 20 elements (dots). Mode $n$ has $n - 1$ nodes.*

**Assumptions and where they break.** Those of S01: a slender uniform beam and small deflections, with bending energy and the inertia of the translation only. The rotation of the cross-sections and the shear deformation, which Timoshenko's theory adds, lower the frequencies; the effect grows with $(n\,h / L)^2$ for the depth $h$, so high modes and stocky beams need it. There is no damping and no axial force; a compressive force lowers the frequencies, to zero at the buckling load of S04.

**Derivation outline.** Newton's law for an element of the beam gives $\rho A\,\ddot w = -EI\,w''''$; a motion in which all points oscillate in phase leaves the equation above, whose general solution is a combination of $\cos$, $\sin$, $\cosh$ and $\sinh$ of $\beta x$ with $\beta^4 = \rho A\omega^2 / EI$. The four end conditions have a non-zero solution only at the roots of the frequency equation. Clamped–clamped and free–free beams share theirs because $w''$ of a free–free mode satisfies the same equation with clamped ends. See Rao, *Mechanical Vibrations*, chapter 8, and Meirovitch, *Fundamentals of Vibrations*, chapter 8.

**Code.** `beam_frequencies` in `src/vibration.c` assembles the stiffness matrix $\mathbf{K}$ and the consistent mass matrix $\mathbf{M}$ of $\int w^2 dx$ from cubic Hermite elements and solves $\mathbf{K}\mathbf{v} = \lambda\,\mathbf{M}\mathbf{v}$, $\omega = \sqrt\lambda$.

**Check.** `test_natural_frequencies`: for $L = 2$ m, $EI = 2 \times 10^5$ N m², $\rho A = 9.42$ kg/m and 20 elements, the three lowest frequencies of the four beams are within 0.5 % of the formula with the roots found by bisection in the test, those of the cantilever also with the tabulated 1.8751, 4.6941 and 7.8548, and exchanging the ends changes nothing beyond $1 \times 10^{-8}$. `test_cantilever_shapes`: the three shapes are within $1 \times 10^{-3}$ of the closed form at all 21 nodes. `test_rigid_body_modes`: the rigid motions have frequencies below 1 % of the lowest elastic one, and the elastic frequencies of the free–free and pinned–free beams are within 0.5 % of those of the clamped–clamped and clamped–pinned beams. `test_vibration_refusals`: five kinds of bad input are refused. Measured: 128.080, 802.663 and 2247.513 rad/s for the cantilever, within $5.4 \times 10^{-8}$, $2.1 \times 10^{-6}$ and $1.6 \times 10^{-5}$ of the formula; the largest relative difference of all is $6.3 \times 10^{-5}$, for the third clamped–clamped mode.

## S14 — The finite-element frequency is an upper bound whose error falls as h⁴

**Statement.** The lowest frequency is the minimum of Rayleigh's quotient over the shapes that satisfy the support conditions on $w$ and $w'$,

$$\omega_1^2 = \min_w \frac{\int_0^L EI\,w''^2\,dx}{\int_0^L \rho A\,w^2\,dx},$$

so with a consistent mass matrix the computed frequency is never too low, and its relative error falls as $h^4$.

![Relative error of the lowest frequency against the number of elements](figures/vibration-convergence.svg)

*Figure: $\log_{10}(\omega_h / \omega_1 - 1)$ against $\log_{10} n$ for $n = 2, 4, 8, 16$ equal elements, with a line of slope $-4$.*

**Assumptions and where they break.** Those of S13 and exact integration of the element matrices. A lumped mass matrix changes the quotient, and its frequencies can be too low. With many elements the rounding error of the eigenvalue solver takes over.

**Derivation outline.** As in S05, with the kinetic energy in the denominator: the minimum over the piecewise cubic shapes is not smaller than that over all shapes, and the quotient is quadratic in the error of $w''$, which is $O(h^2)$. Strang and Fix, *An Analysis of the Finite Element Method*, chapter 6.

**Code.** `beam_frequencies` in `src/vibration.c`, as in S13.

**Check.** `test_vibration_convergence`: for each of the four beams the relative error of $\omega_1$ with 4, 8 and 16 elements is positive and falls with every doubling, and the observed order between 8 and 16 elements lies in $[3.8, 4.2]$. Measured: 3.995, 3.995, 3.994 and 3.994.
