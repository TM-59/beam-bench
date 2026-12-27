# 5. Fatigue life: S–N curves, Miner's rule and rainflow counting

A part that carries a load easily once may break after a million repetitions of it. Three empirical rules turn a measured stress history into a life: the S–N curve gives the cycles to failure at one amplitude, Miner's rule adds up the damage of different amplitudes, and rainflow counting decides what the cycles of an irregular history are. The model applies the load cycle by cycle and compares the cycle in which the part fails with the closed form. The laws are engineering formulas fitted to tests, not theorems; what is checked here is that the code applies them correctly. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S10 — Basquin's law S = σ_f′ (2N)^b

**Statement.** In the high-cycle range the stress amplitude $S$ (half the range) and the number of cycles to failure $N$ lie on a straight line in logarithmic scales,

$$S = \sigma_f'\,(2N)^b, \qquad N = \frac{1}{2}\left(\frac{S}{\sigma_f'}\right)^{1/b},$$

with the fatigue strength coefficient $\sigma_f'$ and the exponent $b < 0$. Doubling the amplitude divides the life by $2^{-1/b}$: by 1024 for $b = -0.1$. Some steels have a fatigue limit, an amplitude below which the life is taken as infinite.

![S-N curve with the counted lives](figures/fatigue-sn.svg)

*Figure: $\log_{10} S$ against $\log_{10} N$ for $\sigma_f' = 1000$ MPa, $b = -0.1$: Basquin's law (line) and the cycle in which `cycles_to_failure` breaks the part (dots).*

**Assumptions and where they break.** Uniaxial, fully reversed stress (zero mean); a tensile mean stress shortens the life and needs a correction such as Goodman's. The law describes the median of widely scattered tests: lives at one amplitude spread over a factor of several. Below some $10^3$ to $10^4$ cycles plastic strain governs and the Coffin–Manson relation applies. Notches, surface finish, size and corrosion change the constants. The constants of the examples are round numbers of the order found for medium-strength steel, not data of a material.

**Derivation outline.** Basquin observed in 1910 that S–N data are straight in logarithmic scales; the law is that observation. The factor 2 counts reversals instead of cycles. See Dowling, *Mechanical Behavior of Materials*, chapter 9, and Stephens, Fatemi, Stephens and Fuchs, *Metal Fatigue in Engineering*, chapter 4.

**Code.** `basquin_life` in `src/fatigue.c` returns $N$, infinity up to the fatigue limit and NaN for a bad curve or amplitude; `cycles_to_failure` adds $1 / N$ for every cycle until the sum reaches 1.

**Check.** `test_constant_amplitude`: at 400, 300, 250 and 200 MPa, $N$ equals $\tfrac{1}{2}(1000 / S)^{10}$ to $1 \times 10^{-12}$ (relative), the counted cycle of failure is $\lceil N \rceil$ within one cycle, and half the amplitude gives 1024 times the life. `test_fatigue_limit_and_refusals`: below the limit the life is infinite and the part never fails, small cycles below the limit between large ones add nothing, and bad curves, amplitudes and histories are refused. Measured: failure in cycles 4769, 84 676, 524 288 and 4 882 813 for $N = 4768.37$, 84 675.44, 524 288 and 4 882 812.5.

## S11 — Miner's rule: failure when Σ nᵢ/Nᵢ = 1

**Statement.** If a program of blocks of $n_i$ cycles at the amplitude $S_i$ is repeated, each block uses up the fraction $n_i / N_i$ of the life, and the part fails when the fractions add up to 1. The number of cycles to failure is, to within one program,

$$N_f = \frac{\sum_i n_i}{\sum_i n_i / N_i},$$

whatever the order of the blocks. With Basquin's law the program does the damage of a constant amplitude $S_{eq} = \big(\sum n_i S_i^m / \sum n_i\big)^{1/m}$, $m = -1 / b$, applied for as many cycles.

![Damage against the applied cycles for two orders of the blocks](figures/fatigue-damage.svg)

*Figure: Miner's sum while the program of 100 cycles at 400 MPa, 1000 at 300 MPa and 5000 at 250 MPa is repeated, with the largest amplitude first and with the smallest first: the paths differ within a program and meet at the end of each.*

**Assumptions and where they break.** Damage is linear and independent of the order. Real tests disagree: a high load first often makes the later low loads more damaging than the rule says, a single overload can retard a crack, and sums at failure between about 0.5 and 2 are common. Cycles below the fatigue limit are given no damage here, although they can do damage once a crack has started.

**Derivation outline.** One cycle at $S_i$ uses the share $1 / N_i$ of the life; adding the shares of a program and dividing 1 by the sum gives the number of programs. Substituting $1 / N_i = 2(S_i / \sigma_f')^m$ gives $S_{eq}$. See Miner, *Journal of Applied Mechanics* 12 (1945), and Dowling, chapter 9.

**Code.** `miner_damage` in `src/fatigue.c` is the sum over the blocks; `cycles_to_failure` applies the program one cycle at a time, with a compensated sum.

**Check.** `test_block_loading`: for the program of the figure in all six orders, the counted cycle of failure is within one cycle of the closed form (whole programs, then block by block), and within one program of $N_f$; `miner_damage` equals the sum to $1 \times 10^{-12}$. `test_equivalent_amplitude`: $S_{eq}$ applied for 6100 cycles does the damage of the program, to $1 \times 10^{-12}$. Measured: the counted cycle is that of the closed form in all six orders, between 140 884 and 146 326, around $N_f = 144\,146$.

## S12 — Rainflow counting of an irregular history

**Statement.** The cycles of an irregular stress history are counted on its sequence of peaks and valleys: whenever the last range $X$ is at least as large as the range $Y$ before it, $Y$ is counted, as one full cycle, and its two points are removed, or as half a cycle if it contains the start of the history; what remains at the end is counted as half cycles. A history of $r$ peaks and valleys gives cycles that add up to $(r - 1) / 2$.

![The history of the ASTM example](figures/fatigue-rainflow.svg)

*Figure: the history of the example in ASTM E1049. The full cycle counted by `rainflow` is the pair $-1, 3$ inside the large fall from 5 to $-4$ (dots).*

**Assumptions and where they break.** The order of the cycles is lost, which is harmless only under Miner's rule. The counting matches the closed hysteresis loops of the material; it ignores the frequency and the shape of the wave and, in this model, the mean stress of each cycle.

**Derivation outline.** A small reversal inside a larger one closes its own stress–strain loop, after which the material continues along the larger loop as if the small one had not happened; removing the pair and counting it as a cycle copies that behaviour. See Matsuishi and Endo (1968) and ASTM E1049, *Standard Practices for Cycle Counting in Fatigue Analysis*, section 5.4.4.

**Code.** `rainflow` in `src/fatigue.c` keeps the peaks and valleys on a stack and applies the rule above whenever one is added.

**Check.** `test_rainflow_example`: the history $-2, 1, -3, 5, -1, 3, -4, 4, -2$ of the standard gives 0.5, 1.5, 0.5, 1 and 0.5 cycles of the ranges 3, 4, 6, 8 and 9, exactly. `test_rainflow_blocks`: a sampled history of 60 sine waves each at 400, 300 and 250 MPa gives Miner's sum of the three blocks to within the damage of four cycles at 400 MPa, for its start, its end and its two changes of amplitude. Measured: 0.013324 against 0.013406, a difference of 0.4 cycles at 400 MPa.
