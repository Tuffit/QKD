# Experiment 023B — Corrections and recommended statements

Reference revision `cdbf4803f27d02fb3ec74b540cd0a68c9b3d90df`. Use the [review report](experiment_023b_report.md) alongside [023's original audit](experiment_023_audit_report.md). The prior numerical files, including the record of the clock fault, remain historical artifacts.

## Corrections to the record

### 020 dephasing grid

The review's “phase-offset” wording refers to the **nonzero initial time of a numerical grid for dephasing**, with $L=8$ and rates 0.001 and 0.005. The Hamiltonian has no newly inferred phase shift. The [archived calculation](../experiments/experiment_020_channels.py) starts one sparse exponential-action interval at $0.85T$, stops at $1.15T$ and requests 61 equally spaced samples. The sampled mirror occurs at index 30. [023](experiment_023_dephasing_grid.csv) showed that this invocation reproduced the error, while a zero-start grid, absolute-time dense exponentiation and an ODE solver agreed. The source-level explanation is limited to this numerical pathway and environment. There is no evidence of a universal library defect, a wrong Hamiltonian convention or a mathematical error in the erasure decoder.

For an independent check use the number-basis density equation

$$
\dot\rho=-i[H,\rho]-\gamma(\rho-\operatorname{diag}\rho),\qquad \rho(0)=|0\rangle\langle0|.
$$

With $u_{jk}=i^{j-k}\rho_{jk}$ the generator is real. For each coordinate $m=j,k$ it adds $J_m u_{m-1}-J_{m+1}u_{m+1}$ along that coordinate, with missing neighbors set to zero and $J_m=\sqrt{m(8-m)}/8$. Subtract $\gamma u_{jk}$ off the diagonal. From zero, apply the exponential by repeated Taylor terms at steps $T/200$, retaining ticks 170 through 230. Each term follows from applying the step generator to the previous term and dividing by its order. Stop when the largest term falls below $10^{3-b}$ for decimal precision $b$. Repeating at 35 and 55 digits gives maximum difference $3.14\times10^{-34}$ or less. The agreement with the independent dense grid is within $1.23\times10^{-15}$. This is a numerical convergence test, without interval certification.

| Rate | 020 terminal probability | 023B corrected probability | Absolute change |
|---:|---:|---:|---:|
| 0.001 | 0.9930215908588094 | 0.99302411092355884 | 0.00000252006474944 |
| 0.005 | 0.9656870661660971 | 0.96568941663945188 | 0.00000235047335478 |

**Attribution by field.** Join the [023 discrepancies](experiment_023_independent_reproduction.csv) on source table, configuration and metric. Reconstruct the two correct-observation fields and their erasure complements separately. Recompute every whole-word probability twice, first with the old population and then with the corrected population. The old population reproduces the downstream nominal fields to within $4.51\times10^{-15}$. This isolates the decoder from the upstream error. The correction agrees with 023's independently integrated flagged values within $4.30\times10^{-14}$.

| Previously flagged quantity | Count | Evidence |
|---|---:|---|
| Correct terminal symbol given rail zero or one | 4 | Symmetric dual-rail population on two grids |
| Erasure | 2 | One minus that population |
| Whole-word success | 108 | Recomputed from code-specific erasure polynomials |
| Declared refusal | 108 | Complement of success in a pure erasure channel |
| Unexplained | 0 | All 222 flags matched by key |

The [correction table](experiment_023b_phase_corrections.csv) has 1,026 entries including controls and derived fields beyond the prior absolute-error flags. The [grid](experiment_023b_phase_grid.csv) preserves all 122 pairs of terminal populations. For all six codes, five payload sizes (32, 128, 256, 257, 512), both correlations and both rates, the largest nominal success change is 0.000132570059 at 128 bits, uncoded, rate 0.001. Some auxiliary union lower bounds move by 0.000322568288. Undetected errors stay zero. The maximizing sampled clock factor stays at one. Relative change means absolute difference divided by the magnitude of the corrected value. Identical zeros use zero.

The [20 rank comparisons](experiment_023b_phase_rankings.csv) show no change to the ordering by complete recovery. The 020 design Pareto calculation uses shared links at 1%, shared clock at 0.5%, a separate stress channel and analytic costs. It does not use dephasing. The 64-cell candidates and their ordering therefore require no adjustment from this correction. The archived routines remain as executed. Anyone quoting the eight-cell study should use the 023B table, including for rescheduled and recalibrated results.

### 022 scheduler

[023 recorded](experiment_023_interfaces.csv) release with zero elapsed time when the origin was $2^{61}$. The spacing then is 512, so adding the nominal 100.5309649 duration in binary64 can round the deadline down to the origin. A future observation at the same time triggered nominal mirror readout.

The [live scheduler](../experiments/experiment_022_protocol.py) now uses a bounded-resolution monotone clock.

* Timestamps are finite nonnegative Python or NumPy binary64 values or exactly binary64-representable integers. Unsupported types, inexact integers, overflow, backward jumps and nonfinite values raise `PolicyError` before mutation. Repeating a timestamp is idempotent. Input conversion cannot reconstruct precision already lost outside this interface.
* The origin and nominal binary64 duration are converted to their exact rational values. Form their sum exactly, convert once and round upward by one representable step if the rounded value is below the rational target. Reject an unrepresentable deadline or a spacing larger than $10^{-9}$ times the duration before entering the running phase. This tolerance is an explicit engineering choice for this simulator. At the declared length, $2^{28}$ is accepted as an origin and $2^{29}$ is rejected.
* For admitted origins the deadline is the least representable timestamp no earlier than the sum **of the represented inputs**. Rounding slack is below one local spacing. Capture tests that deadline directly. Subtraction used for displaying elapsed time cannot advance capture. The duration itself approximates the real-valued $\pi$ expression. The scheduler cannot guarantee the sampling frequency, honesty of supplied timestamps or physical capture precision.
* Refusal to start leaves the admitted batch unreleased. An advance past a valid deadline executes the modeled scheduled capture once, with later reads returning the same result. See [48 interface cases](experiment_023b_clock_precision.csv) and [regressions](../experiments/test_experiment_023b_research_review.py).

To reproduce 023's original positive bug witness, use the unmodified revision above in a separate checkout with its historical 022 source. The historical 023 harness deliberately checks old source hashes and the original failure. Running that harness against the corrected 022 file is not a valid replay. The new 023B command checks the corrected behavior and preserves the old record.

## Publication language

| Topic | Defensible wording |
|---|---|
| Transfer | “With maximum full dual-rail bond norm one and $\hbar=1$, 64 cells mirror the source occupation at $32\pi$. A source revival occurs at $64\pi$.” |
| Hiding | “For three retained registers, one terminal cell per chain and pair target 0.02, the analytic quadratic prefix covers 53.25% of the schedule uncoded and 52.66% with the shortened code.” |
| Apparent 47-unit gap | “The uncoded gap is approximately 46.99967823. Rounding to three decimal places gives 47.000.” |
| Passive comparison | “The uncoded passive collective threshold is 74.31% of the scheduled time. The 21.06 percentage-point difference from the active certificate leaves the optimal active threshold undetermined.” |
| Recovery | “In the empirical 24-draw shared 1% link ensemble the complete-recovery means are 16.2583% uncoded and 99.9933% coded. Loss is erasure-only in this model.” |
| Admission | “One uniform five-of-eight challenge bounds acceptance together with the absence of a valid forced candidate by $1/56$. Failure given acceptance can be certain.” |
| Earlier SYK evidence | “Quadratic dynamics has the larger sampled frozen ratio on 18 of 20 paired fixed-link RMS draws in each profile. The reasons for the exceptions depend on profile and decoder.” |
| Security | “This is a conditional physical model with an ideal classical service. The public hash demonstration does not establish hiding or a post-quantum timed commitment.” |

These clarifications change the precision and scope of the numerical statements. They leave the stated 017–022 ideal physical inequalities intact.
