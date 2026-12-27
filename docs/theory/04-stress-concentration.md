# 4. Stress concentration around a hole

Drill a small round hole into a wide plate under tension and the stress at its edge is three times the stress far away, however small the hole is. Cracks and fatigue failures therefore start at holes. Kirsch found the closed form in 1898. The model solves the plane-stress equations around the hole by finite elements, without using that closed form, and is compared with it. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S08 — Kirsch: the hoop stress at the edge is σ(1 − 2 cos 2θ), with the peak 3σ

**Statement.** An infinite plate with a circular hole of radius $a$ carries the remote tension $\sigma$ along $x$. With $\theta$ measured from the direction of the tension, the stresses for $r \ge a$ are

$$\sigma_{rr} = \frac{\sigma}{2}\left(1 - \frac{a^2}{r^2}\right) + \frac{\sigma}{2}\left(1 - \frac{4a^2}{r^2} + \frac{3a^4}{r^4}\right)\cos 2\theta,$$

$$\sigma_{\theta\theta} = \frac{\sigma}{2}\left(1 + \frac{a^2}{r^2}\right) - \frac{\sigma}{2}\left(1 + \frac{3a^4}{r^4}\right)\cos 2\theta, \qquad \sigma_{r\theta} = -\frac{\sigma}{2}\left(1 + \frac{2a^2}{r^2} - \frac{3a^4}{r^4}\right)\sin 2\theta.$$

At the edge $\sigma_{\theta\theta} = \sigma(1 - 2\cos 2\theta)$: the peak is $3\sigma$ at $\theta = 90°$, on the section across the tension, and at $\theta = 0$ the edge is under the compression $-\sigma$. The stresses depend neither on $a$ alone nor on the elastic constants.

![Hoop stress along the edge of the hole](figures/hole-edge.svg)

*Figure: $\sigma_{\theta\theta} / \sigma$ at the edge of the hole against $\theta$, from Kirsch's closed form (line) and from `hole_plate_stress` with an outer radius of $40a$ (dots).*

![Hoop stress along the two axes through the hole](figures/hole-section.svg)

*Figure: $\sigma_{\theta\theta} / \sigma$ against $r / a$ across the tension ($\theta = 90°$) and along it ($\theta = 0$): the disturbance has nearly gone five radii from the centre.*

**Assumptions and where they break.** The plate is thin (plane stress), linear elastic and isotropic, and wide against the hole. In a strip whose width is not large against the hole the peak over the remote stress is larger (see S09 for a round plate). A ductile material yields at the edge first, which caps the peak under a static load, but not its effect on fatigue. The closed form holds for one hole far from every edge and every other hole.

**Derivation outline.** The remote tension is a uniform biaxial tension $\sigma / 2$ plus a part that varies as $\cos 2\theta$. The Airy stress functions that decay from the hole are $\ln r$ for the first part and $(C r^{-2} + D)\cos 2\theta$ for the second, added to $r^2$ and $r^2 \cos 2\theta$; $\sigma_{rr} = \sigma_{r\theta} = 0$ at $r = a$ fixes their coefficients. See Kirsch, *Zeitschrift des Vereines deutscher Ingenieure* 42 (1898), and Timoshenko and Goodier, *Theory of Elasticity*, chapter 4.

**Code.** `kirsch_stress` in `src/hole.c` is the closed form. `hole_plate_stress` solves a quarter of a round plate of radius $R$ with nine-node biquadratic elements, whose radial size grows in geometric progression from the hole outwards; the outer edge carries the tractions of the uniform tension $\sigma$, and the two axes of symmetry are held. The banded stiffness matrix is solved by Cholesky decomposition, and the stresses at a node are averaged over the elements that share it.

**Check.** `test_kirsch_peak`: with $R = 40a$, 24 elements outwards and 12 over the quarter, and $\nu = 0$, $0.3$ and $0.45$, the peak is within 2 % of $3\sigma$, the stress at $\theta = 0$ is within $0.06\sigma$ of $-\sigma$, and at every node up to $r = 5a$ the three stresses are within $0.06\sigma$ (2 % of the peak) of the closed form. `test_kirsch_closed_form`: `kirsch_stress` agrees with the formulas above, written out in the test, to $1 \times 10^{-14}\sigma$. Measured peaks: $3.0056\sigma$, $3.0137\sigma$ and $3.0210\sigma$ for $\nu = 0$, $0.3$ and $0.45$; the largest difference of any stress up to $5a$ is $0.035\sigma$, at $\nu = 0.45$.

## S09 — In a plate of finite radius the peak is higher and falls to 3σ as (a/R)²

**Statement.** In a round plate of radius $R$ whose edge carries the tractions of the uniform tension $\sigma$, the peak at the hole is

$$\frac{\sigma_{\max}}{\sigma} = \frac{R^2}{R^2 - a^2} - \left(2A + 12Ba^2 + \frac{6C}{a^4}\right),$$

where $A, B, C, D$ are the coefficients of the stress function $\varphi = \sigma(A r^2 + B r^4 + C r^{-2} + D)\cos 2\theta$ that satisfies $\sigma_{rr} = \sigma_{r\theta} = 0$ at $r = a$ and $\sigma_{rr} = \tfrac{\sigma}{2}\cos 2\theta$, $\sigma_{r\theta} = -\tfrac{\sigma}{2}\sin 2\theta$ at $r = R$. It exceeds 3 and tends to 3 as $R / a \to \infty$, with a difference that falls as $(a / R)^2$.

![Peak stress against the outer radius](figures/hole-outer.svg)

*Figure: the peak over $\sigma$ against $R / a$, exact (line) and from `hole_plate_stress` (dots); the lower line is Kirsch's 3.*

**Assumptions and where they break.** Those of S08, for a round plate loaded by the given tractions. A strip with parallel edges has other numbers (Peterson's charts), with the same limit 3.

**Derivation outline.** The uniform part is Lamé's thick ring under the outer tension $\sigma / 2$, whose hoop stress at the inner edge is $\sigma R^2 / (R^2 - a^2)$. For the $\cos 2\theta$ part, $\sigma_{rr} = \varphi_r / r + \varphi_{\theta\theta} / r^2$, $\sigma_{\theta\theta} = \varphi_{rr}$ and $\sigma_{r\theta} = -\partial_r(\varphi_\theta / r)$ turn the four edge conditions into four linear equations for $A, B, C, D$. Timoshenko and Goodier, chapter 4.

**Code.** `hole_plate_stress` in `src/hole.c`, as in S08, for any $R > a$.

**Check.** `test_hole_outer_radius`: for $R / a = 3, 5, 10, 20, 40$ the computed peak is within 2 % of the exact one and falls as the plate grows. `test_hole_convergence`: for $R = 10a$ the error of the peak falls with every doubling of the mesh from $8 \times 4$ to $64 \times 32$ elements, is below 1 % with $16 \times 8$, and the observed order between the two finest meshes is at least 1.8. The stresses are first derivatives of a biquadratic displacement, so their error is $O(h^2)$ once the mesh resolves the edge. The first version of this check asked for a fall from the $2 \times 1$ mesh on; that is not a theorem, and the error indeed changes sign between the $4 \times 2$ and $8 \times 4$ meshes ($7.2 \times 10^{-2}$, $2.9 \times 10^{-3}$, $6.5 \times 10^{-3}$, $2.3 \times 10^{-3}$ from $2 \times 1$ to $16 \times 8$). `test_hole_refusals`: $R = a$, $\nu$ outside $[0, 0.5)$ and an empty mesh are refused. Measured: peaks of 4.2187, 3.3873, 3.0950, 3.0282 and 3.0137 against 4.2188, 3.3854, 3.0915, 3.0226 and 3.0056; errors of $6.5 \times 10^{-3}$, $2.3 \times 10^{-3}$, $6.7 \times 10^{-4}$ and $1.8 \times 10^{-4}$ from $8 \times 4$ to $64 \times 32$ elements, order 1.92.
