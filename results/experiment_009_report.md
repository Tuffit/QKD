# Experiment 009 — Robust engineering of autonomous temporal release

**Recommendation. Reframe the project as Hamiltonian-mediated quantum information release.** The experiment treats the prepared bit as an unknown quantum input. Alice sends no secret-dependent information after preparation. All ratios and clocks in the report use the dimensionless time Jt/ℏ.

## Reference reproduction and methods

The strongest archived single-copy case is reproduced at guessing probability 0.90547221, time 1.525. Both Experiment 008 schedules are reproduced using their archived full grids, physical access, decoder hypotheses and independent-copy budget. Across the three checked trajectories, the maximum trace-distance residual is 1.77e-15.

| Archived schedule | Preparations | T lock | T unlock | T end | R lock |
|---|---:|---:|---:|---:|---:|
| matched support unitary / restricted right | 100 | 0.675 | 65.75 | 67.8333 | 0.0102662 |
| III opposite A1 / paired left-right | 10 | 0.00857696 | 1.05 | 6.2 | 0.00816853 |

A candidate uses a parity-even encoding on Alice’s modes and a fixed accessible even algebra on Bob’s modes. Every preparation has the same unknown bit. Alice can publish a measurement label at preparation in the archived outcome-assisted reference. The full classical-quantum accessible state is used for that reference. General opposite rotations use an operator-norm-one generator and direct exponential propagation. The solver checks the involution separately.

The limited catalog contains 43 operator and Hamiltonian profiles. The sweep uses 8 and 10 Majoranas per side, the declared repository η and μ values, and preparation budgets 1, 10, 100, 1,000, 10,000, 100,000. It checks absolute window lengths of 0.1, 0.5 and 1 and relative minimum lengths of 0%, 5% and 20% in the coarse reference sweep. The practical shortlist uses 0.5 as the minimum sampled window. Clock refinement and binary-effect calibration precede the freeze. The pooled and reference-only policies were scored across 8 training seeds before any of the 20 evaluation seeds were used.

## 1. Can structure or symmetry suppress early leakage?

Locality gives exact hiding at preparation for the no-transcript encodings. In the restricted-right geometry the first commutator is also identical for the two encodings. For any even restricted-right observable, its commutator with H acts on right modes and on the paired left Majoranas in Bob’s partition. An even Alice-local encoding commutes with this first derivative observable. This structural argument applies independently of disorder and the encoding angle. The leading mixed commutators can then involve the left SYK terms and the coupling.

The symmetry-constrained generator search used same-degree even words and minimized the small-angle response on seed 7. Theta parity was checked explicitly. A cancellation found by the numerical SVD or a small fourth-order coefficient is reported as a resolved numerical observation. The only protected minimum orders claimed here follow from support and commutation.

| B generator on restricted right | First resolved order | Leading coefficient of D |
|---|---:|---:|
| tangent min I 2 | 2 | 6.6561e-05 |
| tangent min I 4 | 2 | 0.00080996 |
| tangent min III 2 | 2 | 0.00057616 |
| tangent min III 4 | 2 | 0.0039382 |
| commuting bilinear pair | 2 | 0.0028974 |

## 2. Does higher-order onset improve the lock at fixed cost?

Across the B reference screening rows, 0 had a first resolved order later than the structure-protected minimum. The fixed-budget comparison below uses the best time-calibrated ratio observed for each resolved order. The values therefore screen profiles and access effects jointly.

| Independent preparations | Best first-order R | Best second-order R | Best order ≥3 R |
|---:|---:|---:|---:|
| 1 | — | — | — |
| 10 | 0.012414 | — | — |
| 100 | 0.021872 | 0.01 | — |
| 1,000 | 0.017991 | 0.13228 | — |
| 10,000 | 0.012832 | 0.18584 | — |
| 100,000 | 0.01 | 0.18841 | — |

A small early coefficient extends the hidden prefix only if it survives at the actual finite angle and preparation budget. Recoverable signal, the time to first sustained decode, and the ability to freeze a measurement all enter the final ratio.

## 3. What spectral mechanism produces the release?

The selected observable for profile_1 has 112 positive grouped frequencies above the amplitude floor. The 12 strongest carry 97.3% of its squared grouped amplitude, with 7 contributing more than 1% each. The maximum error of the 12-frequency approximation on the reported trajectory is 0.016562. The exact reconstruction uses sums of Δρᵢⱼ Oⱼᵢ exp[−i(Eᵢ−Eⱼ)t]. The same terms enter the onset through their frequency moments, where the first accessible coefficients cancel or vanish according to the commutator calculation.

The ground gap is 0.00759833 and its reciprocal is 131.61. The observed decoding start is 1.35. The resolvable amplitudes and their phases govern this observable. A gap alone supplies no general release time. The late interval and subsequent losses are compatible with interference of discrete finite-system frequencies. The spectral result explains the chosen observable and does not uniquely decompose the nonlinear trace norm.

## 4–5. How much did the ratio improve and can the decoder be fixed?

The stronger archived ratio is 0.0102662. The strongest selected nominal ratio is 0.214741, a **20.9×** comparison to that baseline. The continuous passive certificate uses a separate, generally smaller ratio. The suffix of the table reports worst equal-prior accuracy for the three decoder calibrations on the same prescribed window.

| Candidate | Configuration / encoding / access | M | T lock sampled | T lock certified | T unlock | T end | R sampled | R certified |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| profile_1 | A / III opposite A1 / restricted right | 100,000 | 0.2899 | 0.278304 | 1.35 | 4.65 | 0.21474 | 0.20615 |
| profile_3 | A / matched support unitary / restricted right | 1,000 | 0.59015 | 0.566544 | 3.8075 | 23.5 | 0.155 | 0.1488 |

| Candidate | Decoder | Passive early upper bound | Worst late equal-prior success | Worst bit 0 | Worst bit 1 |
|---|---|---:|---:|---:|---:|
| profile_1 | time calibrated | 0.509858 | 0.952489 | 0.95253 | 0.952448 |
| profile_1 | fixed at unlock | 0.509858 | 0.952489 | 0.92902 | 0.952448 |
| profile_1 | fixed interval | 0.509858 | 0.952489 | 0.92902 | 0.952448 |
| profile_3 | time calibrated | 0.509935 | 0.950032 | 0.952835 | 0.947228 |
| profile_3 | fixed at unlock | 0.509935 | 0.950032 | 0.939077 | 0.947228 |
| profile_3 | fixed interval | 0.509935 | 0.950068 | 0.944023 | 0.948895 |

The fixed decoder is one parity-even binary effect per public label and a frozen integer decision rule for the count across independent copies. The interval optimizer compared a finite family of effects built from calibration snapshots, pooled training differences and a reweighting of poorly decoded samples. The reported performance applies to these realizable effects. A time-specific Helstrom effect uses a separate measurement at each clock reading. Thresholds use equal-prior success and the table provides conditional errors for transparency.

The continuous hiding certificate bounds each interval from its nearest endpoint using order-four local Taylor terms, the full fifth-commutator integral remainder, and the global first-derivative Lipschitz bound. It propagates the valid single-copy bound as min(1, M D). A separate bound propagates a lower fidelity limit from the square-root Sylvester identity, the reduced-state eigenvalue floors, and the Frobenius norm of the accessible difference. The certificate takes the smaller valid upper bound. Its scope is passive observation. Late window minima are sampled.
For interval radius r the Taylor remainder is at most r⁵ ‖ad_H⁵(Δρ)‖₁/240 in trace distance. For the fidelity route, λ₀ and λ₁ are lower bounds on the two reduced minimal eigenvalues over the interval. If at least one floor is positive, the Frobenius norm of the difference of square roots is bounded by ‖ρ₀−ρ₁‖₂/(√λ₀+√λ₁). Half its square bounds 1−√F from above. Tensoring the fidelity and applying the trace-distance bound gives the certified M-copy guessing limit used in the CSV.

## 6. Did the schedule transfer to independent disorder?

| Candidate | Evaluation mode | Hiding fraction | Decoding fraction | Joint fraction | Joint 95% interval | Median R | IQR | Worst qualifying R |
|---|---|---:|---:|---:|---|---:|---|---:|
| profile_1 | frozen | 0% | 5% | 0% | 0.0%–16.8% | 0.12079 | 0.097175–0.13627 | 0.094486 |
| profile_1 | physical readout calibrated | 0% | 75% | 0% | 0.0%–16.8% | 0.11381 | 0.094486–0.15267 | 0.068717 |
| profile_1 | public model rescheduled | 100% | 100% | 100% | 83.2%–100.0% | 0.13538 | 0.10762–0.16922 | 0.087517 |
| profile_3 | frozen | 15% | 0% | 0% | 0.0%–16.8% | 0.020484 | 0.019772–0.029388 | 0.019061 |
| profile_3 | physical readout calibrated | 15% | 5% | 0% | 0.0%–16.8% | 0.05513 | 0.029623–0.065853 | 0.011862 |
| profile_3 | public model rescheduled | 100% | 100% | 100% | 83.2%–100.0% | 0.078655 | 0.060066–0.087997 | 0.030061 |

Frozen transfer fixes the encoding, access, budget, dates, effect, and count rule. Public readout calibration can refit the effect and count using both known model hypotheses at the frozen schedule. Model rescheduling also searches a new clock window and needs the Hamiltonian and encoding hypotheses before the secret is prepared. This calibration presumes the device can prepare known calibration inputs or calculate them from characterized parameters. For profile_1, perturbations breaking at least one frozen target were mu minus 5 percent, mu plus 5 percent, eta minus .03, clock minus 2 percent, clock plus 2 percent, assignment error 1 percent.

## 7. Can active measurements bypass the hiding period?

At the tested early cutoffs for profile_1, the largest passive achievable success was 0.50783. The largest success among the explicit policies was 0.534883 from three adaptive projective at time 0.2899, using the same budget. The policy family includes two probes, three adaptive probes, a coherent flag stored to final readout, fixed pulses and a local control Hamiltonian with operator norm at most μ/2 and one sign switch.
The largest tested active success within the same candidate’s certified passive prefix was 0.532244. The continuous certificate and this finite-family lower bound answer separate questions.

The reduced two-slot exchange process uses an explicit qubit process Choi operator. At time 0.3, the achievable tester succeeds with probability 0.543666 and a positive semidefinite dual certificate gives upper bound 0.549312. The dual covers arbitrary intermediate memory in that reduced model. The full SYK results give achievable lower bounds for the tested policies. [Gutoski, On a measure of distance for quantum strategies](https://arxiv.org/abs/1008.4636)

## 8. Does interacting SYK outperform simpler controls?

| Evolution Hamiltonian | First accessible order | Peak time-calibrated success | Fixed R | Passive-certified R | Clock perturbations passed |
|---|---:|---:|---:|---:|---:|
| interacting SYK | 2 | 1 | 0.21568 | 0.20609 | 0 |
| decoupled SYK | — | 0.5 | — | — | — |
| quadratic Majorana | 4 | 1 | 0.41935 | 0.40538 | 0 |
| coupled fermion links | 1 | 1 | 0.010095 | 0.010095 | 0 |
| two link exchange | 1 | 1 | 0.010095 | 0.010095 | 0 |

The controls use the same encoded input states, Hilbert-space dimensions, access, nominal elementary coupling scale, copy count, and decoder resources. The post-preparation spectral bandwidth and the input energy with respect to the substituted Hamiltonian differ and are tabulated. The strongest simpler control is quadratic Majorana at R = 0.41935, versus 0.21568 for interacting SYK. The comparison supports a statement about the tested topologies and resource matching.

## 9. Do QET-compatible operations help?

In the paired-access comparison for the same state and clock, the largest fixed-rotation improvement over zero rotation under energy readout was 0.350814 in guessing probability. The window minimum was 0.649186 with zero rotation and 0.499981 with the fixed rotation. Across that window the best minimum work over the two encoded bits was -0.00498479 J, and the worst was -0.0118622 J. The readout table includes covariance weights where pair observables exist, the fixed-effect baseline, outcome alphabet sizes, preparation counts and both work channels.

The rotation is common to both hypotheses and preserves optimal accessible trace distance. Passive readout already realizes the release. Positive work from a fixed local operation is ordinary local work extraction in this setup. The secret-dependent Alice feedback used in the original QET experiment is absent.

## 10–12. What trust does physical waiting require, and what is still missing?

The model requires trusted preparation, enforced access, a calibrated coupling and an upper bound on the energy scale and control resources of the actual encoded system. With full-scale control, multiplying H by λ compresses every release time by λ. Full joint access exposes the globally distinguishable states at preparation. Public knowledge of H and the two hypotheses gives a simulator no actual encoded input. The norm-based speed bounds follow from the prepared difference derivative and bounded control commutators. Their product-state extension uses a necessary single-copy trace-distance threshold. They constrain this physical model and supply no computational sequentiality bound.
For profile_1 the passive and bounded-active speed limits are respectively 9.1832e-06 and 5.8587e-06 at the working budget, compared with its observed decoding start at 1.35. Neither speed estimate is tight enough to establish the observed waiting time.

Milestone A (fivefold ratio, with the early and late targets) is **met** for the tested nominal fixed schedules. Milestone B (ratio at least 0.1 with a 0.5 window and no more than 1,000 preparations) is **met**. Milestone C (ratio at least 0.5 and at least 80% frozen held-out joint success) is **unmet**. The metadata reports separately the certified passive and finite-attack findings for each schedule. These results guide physical-release engineering. A computational time-lock puzzle would additionally require a puzzle encoding and a security argument that bounds the resources of a solver who actually receives the puzzle instance.

## Reproduction

Run `python -m experiments.experiment_009_robust_temporal_release` from the repository root. Run `python -m unittest discover -v` for regression and algebra checks. The CSVs contain the actual frozen effects, counts, resource assumptions, coefficient tables, continuous envelopes, and per-seed results. The JSON records the parameters, run time, search budgets, and tolerances.
