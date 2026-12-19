# Experiment 024 | Sharpening active hiding with protected propagation and fermionic parity

## Result at a glance

For the uncoded 022 configuration the certified hiding duration increases from **53.25% to 72.59%** of the scheduled release time. For extended Hamming it increases from **52.66% to 71.85%**. Both proposed bounds hold. A further estimate using the occupied source rail gives the strongest universal certificate obtained here,

$$
D_{\rm active}^{(M)}(t)\le \min\{1,4M E_L(t)^2\},\qquad
E_L(t)=\frac{|J_{L-1}|}{\hbar}\int_0^t
\left|\langle L-1|e^{-iH_{\rm cut}s/\hbar}|1\rangle\right|\,ds .
$$

A receiver with **one shared memory qubit** can exceed the target strictly before passive readout in every tested configuration. The true optimal deadline remains unknown. The two-sided bounds below use a universal guarantee on one side and an explicit admissible strategy on the other. Percentages in this paragraph are rounded for readability.

![Integrated comparison](experiment_024_figures/12_timeline.png)

### Milestones

| Gate | Outcome |
|---|---|
| A. Baseline | Both 023B instances reproduced. Maximum absolute difference in the independent floating evaluation was $7.11\times10^{-15}$ or less. The full dual-rail bond norm is $2\lvert J_j\rvert$. |
| B. Exact protected propagation | The creator comparison proves $2ME_L$ under joint adaptive access. Verified integration improves coverage by about 9.78 and 9.31 percentage points. |
| C. Parity | The requested $2M\sinh^2(2E_L)$ follows from source parity and tracing out the source. Compression to a fixed source input gives $4ME_L^2$. Two derivations are documented. |
| D. Full-Fock checks | No bound violation in 966 numerical evaluations. Three small two-round strategy SDPs have independently verified feasible upper bounds for their fixed schedules. |
| E. Integration | All three improvements can replace the physical term in 022 after the common transcript coupling and protected start. No other protocol guarantee is strengthened. |

## Certified times and coverage

The threshold is pairwise trace distance 0.02, equivalent to guessing probability 0.51 for equal priors. All times use $\hbar=g_{\max}=1$. Every percentage is $100t/T_{\rm release}$ with $T_{\rm release}=\pi L/2$. At $L=64$ this is $32\pi\simeq100.53096491487338$. The uncoded configuration has $K=8,a=5,R=3,n=257,H_c=257,M=771$. Extended Hamming changes $n,H_c,M$ to $517,516,1548$. The receiver still controls every exposed terminal and arbitrary private memory.

The following entries **round down** the lower ends of [verified crossing brackets](experiment_024_integrated.csv). For the active rows these are guaranteed durations. The passive row concerns the exact collective snapshot only.

| Function at first crossing | A time | A coverage | B time | B coverage |
|---|---:|---:|---:|---:|
| 017 locality | 13.530876 | 13.4594% | 13.381996 | 13.3113% |
| 018 quadratic factorial | 53.531286 | 53.2485% | 52.942282 | 52.6626% |
| Exact cut integral | 63.360218 | 63.0255% | 62.303263 | 61.9742% |
| Dyson parity | 72.230890 | 71.8493% | 71.498950 | 71.1213% |
| **Fixed occupation** | **72.980427** | **72.5949%** | **72.226757** | **71.8452%** |
| Passive snapshot | 74.705273 | 74.3107% | 73.890461 | 73.5002% |

The gain over 018 is **19.3464** and **19.1826** percentage points. The remaining gaps to passive are **1.7157** and **1.6549** points, or about **1.72485** and **1.66370** time units. A gap to passive can include both certificate slack and a genuine receiver advantage.

For the known ordered candidate pairs reaching these budgets, the allowed phase pulse at $63t/64$ with angle $\pi/4$ gives the following **outward** limits on the optimal initial hiding duration. At the witness deadlines the verified distance is strictly greater than 0.02. Rounding the upper deadline up is safe for the optimized receiver because a record can be retained.

| Pair | Guaranteed through | Violation by | Optimal coverage lies within |
|---|---:|---:|---:|
| A | 72.9804279007 | 74.4965011683 | 72.594974% to 74.103041% |
| B | 72.2267578226 | 73.6874651026 | 71.845284% to 73.298277% |

The [witness table](experiment_024_witnesses.csv) records exact ticks and distance intervals. These bounds apply to the full-preimage pair game with retained masks known at the pulse. The attack does not establish decoding of an unknown random payload.

## Numerical estimates, separately

Independent tridiagonal diagonalization and ordinary quadrature give the following [diagnostic results](experiment_024_diagnostics.csv). The last column uses the best detected crossing in the finite phase-pulse search. These values have no certified rounding direction.

| Configuration | Integral estimate | Parity estimate | Fixed-occupation estimate | Best sampled pulse crossing estimate |
|---|---:|---:|---:|---:|
| A | 63.360219 (63.0256%) | 72.230890 (71.8494%) | 72.980428 (72.5950%) | 74.496501 (74.1030%) |
| B | 62.303263 (61.9742%) | 71.498951 (71.1213%) | 72.226758 (71.8453%) | 73.687465 (73.2983%) |

The preliminary expectations are reproduced at the requested precision. The scalar crossing error of ordinary quadrature relative to the verified brackets reaches about $2\times10^{-9}$. Agreement of solvers was never a certification criterion.

## Validation and scale

The exact-integer calculation uses a skew tridiagonal recurrence, degree-36 Taylor polynomials, 192 fractional bits, outward integration through zeros and monotone endpoint tests. The [numerical analysis](experiment_024_numerical_certification.md) accounts for coupling error, rounded products, unitary propagation, truncation, integral and threshold errors. All **882** method-by-configuration brackets have width $2^{-40}$. Seven lengths, seven differing-chain budgets and three targets give 147 configurations. The fixed-occupation duration beats 018 in all of them. At $L=64,M=100000,\epsilon=0.02$ the guaranteed percentages rounded down are 49.2911 for 018, 56.3507 for the integral, 67.1457 for Dyson parity and 67.7674 for fixed occupation. The passive crossing is near 69.1475%. More stringent targets are in the [scaling table](experiment_024_scaling.csv).

At fixed $L,M$ the active upper bound changes from order $t^{L-1}$ to order $t^{2(L-1)}$. Passive readout supplies a lower bound of the latter order. Together these pin down the power of the optimal distance. The coefficient is unresolved. Global parity by itself would be insufficient. A correlated source and terminal with definite total parity can show linear leakage for $L=2$. See the [proof review](experiment_024_proof_review.md) for the explicit out-of-model counterexample.

The full Fock dimensions before ancillary memory were 16, 64 and 256 for one chain and 256 for two two-cell chains. CAR, decomposition, perturbation norm and source cancellation were checked separately. Some policies produced more particles than the honest preparation with probability above 0.995. Maximum branch-summed normalization error was below $1.34\times10^{-15}$. Selected controls and the unrestricted proof have distinct roles. The [strategy results](experiment_024_strategy.csv) give finite-schedule upper bounds of 0.0880430, 0.3181612 and 0.8474253 rounded up for $L=2$ at times 0.5, 1 and 2. These upper bounds require one intervention at the midpoint, with no initial control. They cannot be used as continuous-game caps.

## Reproduce and inspect

The experiment reads the archived 023B baseline for regression only. The starting revision was `410ce9138c91714b1c352030c59f63443eae4751`. The [metadata](experiment_024_metadata.json) gives source and table hashes, versions, machine, seeds and tolerances. The recorded run used Python 3.11.0, NumPy 2.1.0, SciPy 1.14.0, Matplotlib 3.11.2, CVXPY 1.9.4 and SCS 3.3.2. Use the repository root with those packages on the import path.

```sh
OPENBLAS_NUM_THREADS=2 python -B -m experiments.experiment_024_active_hiding
python -B -m unittest -q experiments.test_experiment_024_active_hiding
python -B -m unittest discover -q
```

Use `--output-dir PATH` on the experiment for a fresh destination. The runner writes the computational artifacts and figures. These seven research reports are maintained separately. Regression tests replay the bundled tables in `results`. Exact certificate decisions are independent of BLAS. Numerical solver witnesses, eigenvalues, QR samples and figure bytes can vary by platform. The full run passed **178 tests** in 34.054 seconds, including **166 historical** and **12 new** tests.

### Reading guide

* [Theorem and derivation](experiment_024_theorem.md), [second proof and failure probes](experiment_024_proof_review.md), [receiver game and comb](experiment_024_adversarial_model.md)
* [Numerical certification](experiment_024_numerical_certification.md), [protocol scope](experiment_024_security_scope.md), [literature and priority](experiment_024_literature_review.md)
* [Entry point](../experiments/experiment_024_active_hiding.py), [regressions](../experiments/test_experiment_024_active_hiding.py), [metadata](experiment_024_metadata.json)
* [Baseline](experiment_024_baseline.csv), [propagation](experiment_024_propagation.csv), [integral enclosures](experiment_024_integrals.csv), [thresholds](experiment_024_thresholds.csv), [composition](experiment_024_multichain.csv), [integrated coverage](experiment_024_integrated.csv)
* [Parity](experiment_024_parity.csv), [all controls](experiment_024_controls.csv), [best tested small policies](experiment_024_attacks.csv), [repaired SDP witnesses](experiment_024_duals.json), [large-system phase witnesses](experiment_024_witnesses.csv)
* [Figure directory](experiment_024_figures/) contains 12 vector PDFs and matching 300-dpi PNGs. Figures 1–3 show the physical cut, transformed bridge and source sectors. Figures 4–7 compare propagation, certificates, gaps and short-time powers. Figures 8–12 cover receiver controls, both scaling axes, numerical uncertainty and the integrated timeline. Curves interpolate display samples. The tabulated directed bounds carry the certification.

## Decision and next question

The proof supports replacing the physical hiding term in the ideal 022 theorem. Scheduled recovery, admission soundness, voluntary-forced consistency and classical transcript security retain their previous assumptions. No computational time-lock conclusion follows.

A useful next experiment would compare optimized coherent memory policies with symmetry-reduced finite-round dual bounds, starting from the same small Fock cases. A uniform error bound for replacing arbitrary intervention times by a finite schedule would be needed before applying those dual bounds to the continuous game. This work stops at 024.
