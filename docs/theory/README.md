# Theory handbook

Why the models are correct, from the repository alone: every law and formula the code relies on, each stated in Markdown **with a figure**, its assumptions, a derivation outline or a reference, the place in the code that implements it, and the test that checks it numerically within a stated tolerance.

- Conventions: SI units; $x$ runs along the beam from $0$ to $L$; the deflection $w(x)$, the uniform load $q$ and the point load $P$ are positive in the same direction (along the load); $EI$ is the flexural rigidity, constant along the beam; a grid of $n$ intervals has the nodes $x_i = i h$, $h = L / n$, $i = 0, \dots, n$.
- The reference curves are the closed forms of the engineering tables, written out in the tests independently of `src/beam.c`.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Euler–Bernoulli beam deflection](01-beam-deflection.md) — the cantilever, beams supported at both ends, the discrete problem and its order of accuracy

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 cantilever: PL^3/(3EI), qL^4/(8EI)"] --> S03["S03 unique exactly when the supports hold; error falls as h^2"]
    S02["S02 pinned and clamped at both ends: 5qL^4/(384EI), PL^3/(48EI), qL^4/(384EI)"] --> S03
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | A cantilever clamped at $x = 0$ satisfies $EI\,w'''' = q$ with $w(0) = w'(0) = 0$, $w''(L) = 0$, $EI\,w'''(L) = -P$; its tip deflects by $PL^3 / (3EI)$ under a tip load and $qL^4 / (8EI)$ under a uniform load, and clamping the other end gives the mirror image | [1](01-beam-deflection.md) | `figures/cantilever.svg` | `src/beam.c#beam_deflection` | `tests/test_beam.c#test_cantilever` |
| S02 | Pinned at both ends, the midspan deflection is $5qL^4 / (384EI)$ under a uniform load and $PL^3 / (48EI)$ under a midspan point load; clamped at both ends it is $qL^4 / (384EI)$ | [1](01-beam-deflection.md) | `figures/supported.svg` | `src/beam.c#beam_deflection` | `tests/test_beam.c#test_supported_beams` |
| S03 | The finite-difference system has a unique solution exactly when the supports exclude a rigid-body motion, and then its largest error falls as $h^2$ | [1](01-beam-deflection.md) | `figures/convergence.svg` | `src/beam.c#beam_deflection` | `tests/test_beam.c#test_second_order_convergence`, `tests/test_beam.c#test_rejects_mechanisms` |

## Checks and tolerances

The test beam has $L = 2$ m and $EI = 2 \times 10^5$ N m² (a steel section with $E = 200$ GPa and $I = 10^{-6}$ m⁴), under $P = 1$ kN or $q = 500$ N/m. A curve error is $\max_i \lvert w_i - w(x_i) \rvert$ over all $n + 1$ nodes, divided by the largest closed-form deflection; a value that is not a number counts as a failure, and every curve comparison needs all $n + 1$ nodes to be finite.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_cantilever` | $n = 100$: the tip deflection against $PL^3 / (3EI)$ and $qL^4 / (8EI)$; the curve error of both on all 101 nodes; the free–clamped beam against the clamped–free beam read backwards | 0.1 %; 0.1 %; $1 \times 10^{-8}$ of the tip deflection (rounding, about $n^4 \varepsilon$) |
| `test_supported_beams` | $n = 100$: the midspan deflection of the pinned–pinned beam under $q$ and under $P$ at midspan and of the clamped–clamped beam under $q$ against $5qL^4 / (384EI)$, $PL^3 / (48EI)$ and $qL^4 / (384EI)$; the curve error of each on all 101 nodes | 0.1 %; 0.1 % |
| `test_second_order_convergence` | the five beams of S01 and S02 at $n = 20, 40, 80, 160$: $e_n$ falls with every doubling; the observed order $\log_2 (e_{80} / e_{160})$; all five beams compared | strictly; $[1.9, 2.1]$; exact |
| `test_rejects_mechanisms` | the clamped–free, pinned–pinned, clamped–pinned and clamped–clamped beams return 0; the pinned–free, free–pinned and free–free beams, $n = 3$, $L = 0$, $EI = 0$ and a point load at $x = 1.5 L$ return $-1$ | exact |
| `test_worse_keeps_nan` | the helper `worse` that folds the largest error: `worse(NaN, 1)` and `worse(1, NaN)` are NaN, so an error seeded with NaN for a refused call stays NaN; `worse(1, 2)` and `worse(2, 1)` are 2 | exact |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/linalg.c#solve_linear` | Gaussian elimination with partial pivoting; refuses a system whose pivot vanishes |
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
