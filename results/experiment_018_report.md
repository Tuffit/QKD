# Experiment 018 — Engineered perfect state transfer for physical delayed release

**One physical preparation suffices for ideal perfect readout.** With the maximum full two-cell link norm fixed, the engineered chain has an exact transfer law and a rigorous active hiding interval. A separate creator-operator argument strengthens the Experiment 017 certificate for this encoded vacuum-plus-excitation system while keeping the same admissible receiver, including quantum memory and non-Gaussian boundary operations.

The strongest certified active lock ratio in the sweep was **0.66468** on 64 cells with 100,000 preparations. The exact passive ratio for that configuration was **0.93243**. With one preparation the strongest certified ratio was **0.60756** on 64 cells, with exact passive ratio **0.86469**. Ratios use the first 95% guessing clock with the same preparation count. They are different metrics from the sampled SYK ratios in the earlier experiments.

## Encoding, full link norms and thresholds

The two logical states are one fermion on either of Alice’s input rails. They have the same odd parity, and their initial complement states agree. Each hopping term is a difference of bonding and antibonding occupations on its rail. Both rails can reach their extreme energies simultaneously, giving the full link norm 2|Jⱼ|. The global maximum is one for each connected matched chain. Physical time τ is measured in units of ℏ divided by that maximum. The spin baseline uses vacuum versus excitation on one qubit per cell. The other baselines use two complete complex modes per cell. Removing a link in the decoupled control can lower its actual maximum.

The analytic probability of transfer along either rail is sin^(2d)(ωt/ℏ), where d=L−1 and ω is length-dependent to enforce the same maximum physical norm. An independent tridiagonal solver verifies the result for every requested size. Full CAR dynamics, occupation POVMs, and signed fermionic marginal reductions were cross-checked for lengths 2, 3 and 4. [Analytic derivation](experiment_018_analytic_derivation.md) · [Christandl et al.](https://arxiv.org/abs/quant-ph/0309131)

Honest decoding reports three outcomes, logical zero, logical one and erasure. For M preparations the probability of a conclusive ideal read is 1−(1−p)^M. This is also the unconditional probability of a correct, conclusive read. Conditional correctness is one when there is a conclusive read. Guessing uses a fair coin for all-erasure records and therefore equals 1−(1−p)^M/2. The reduced states commute, so the fixed occupation measurement followed by this rule is optimal even among collective passive measurements. The perturbed runs separately report conclusive probability, unconditional correct decoding, conditional correctness and optimal one-copy guessing.

## Active certificate and empirical attacks

The Experiment 017 edge product gives active trace distance at most min(1, M(4ωt/ℏ)^d). In the engineered bulk, cut the last edge and compare the evolution of an input creation operator before and after this cut. Its cut form stays linear and cannot be changed by Bob. CAR give the commutator norm with the final hopping. A second prefix argument bounds the coefficient reaching the cut. Comparing each encoded hypothesis to the common evolved vacuum, and using the same hybrid over preparations, gives the stronger bound min(1, 2M(ωt/ℏ)^d). Its 51% endpoint is ℏ(0.01/M)^(1/d)/ω. This proof is about the specified input encoding and number-conserving quadratic **bulk**. It does not grant a Gaussian reduction for Bob’s operations. For genuinely interacting cells the general certificate applies. [Experiment 017 theorem](experiment_017_theorem.md)

| Cells | Preparations | 017 uniform endpoint | 017 edge endpoint | Quadratic-bulk endpoint | Passive endpoint | First tested active >51% | First 95% | Perfect clock | 95% window |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 0.01 | 0.01 | 0.02 | 0.283794 | 0.280499 | 2.49809 | 3.14159 | 1.287 |
| 2 | 100,000 | 1e-07 | 1e-07 | 2e-07 | 0.000898948 | 0.000943896 | 0.00959703 | 3.14159 | 6.26399 |
| 3 | 1 | 0.1 | 0.1 | 0.282843 | 1.09047 | 1.09047 | 3.79654 | 4.44288 | 1.29268 |
| 3 | 100,000 | 0.000316228 | 0.000316228 | 0.000894427 | 0.0599694 | 0.0629679 | 0.196086 | 4.44288 | 8.49359 |
| 4 | 1 | 0.246621 | 0.271442 | 0.861774 | 2.19209 | 2.19209 | 5.53576 | 6.28319 | 1.49485 |
| 4 | 100,000 | 0.00531329 | 0.00584804 | 0.0185664 | 0.306705 | 0.32204 | 0.677916 | 6.28319 | 11.2105 |
| 8 | 1 | 0.966448 | 1.14372 | 4.14358 | 6.86007 | — | 11.5861 | 12.5664 | 1.96049 |
| 8 | 100,000 | 0.186592 | 0.220818 | 0.8 | 2.71178 | — | 3.88145 | 12.5664 | 17.3698 |
| 24 | 1 | 3.97702 | 5.06154 | 19.6451 | 27.9408 | — | 36.0754 | 37.6991 | 3.24751 |
| 24 | 100,000 | 2.41083 | 3.06826 | 11.9087 | 19.128 | — | 21.9704 | 37.6991 | 31.4574 |
| 64 | 1 | 11.4202 | 15.0367 | 59.4886 | 84.6652 | — | 97.9141 | 100.531 | 5.23381 |
| 64 | 100,000 | 9.51278 | 12.5253 | 49.5529 | 69.5146 | — | 74.552 | 100.531 | 51.9579 |

On four cells with one preparation the certificate ends at 0.861774. Exact passive hiding lasts until 2.19209. The first sampled intervention above 51% occurred at 2.19209. This gap leaves room for better bounds and strategies. The tested attacks use projective, repeated, adaptive, coherent-ancilla and boundary-unitary variants on lengths 2, 3 and 4. At M greater than one the attack is an achievable repeated binary measurement with a likelihood decision. Two full registers were simulated jointly at L=2. The large-chain active results are analytic certificates, with no exponentially large Fock-space calculation and no extrapolation of an attack. A dash means no threshold was detected in the declared numerical scope or the configuration was untested.

The fixed-slot SDP was rerun on the two-level spin boundary. The maximum repaired primal–dual gap across 9 cases was 1.2712e-08 in trace-distance units. Primal normalization and positivity and dual feasibility were checked. This optimization does not certify the four-level fermionic pad or arbitrary intervention times. The fermionic active results are finite-family lower bounds checked against the analytic upper. The archive checks recovered the Experiment 017 spin lock endpoint and the Experiment 016 53.7884% active example against its 50.6333% passive upper.

## Engineered and uniform performance

| Four-cell model, one preparation | Maximum link | Peak frozen guessing | First ≥95% | Active certified endpoint |
|---|---:|---:|---:|---:|
| uniform spin | 1 | 0.986374 | 2.52979 | 0.246621 |
| uniform fermion | 1 | 0.986374 | 5.05959 | 0.782974 |
| engineered PST | 1 | 1 | 5.53576 | 0.861774 |
| interacting cells | 1 | 0.767129 | — | 0.271442 |
| decoupled | 0.866025 | 0.5 | — | all times |

The interacting cells keep the engineered intercell links but add onsite parity-preserving pair creation and annihilation, rail mixing, detuning and density–density coupling. These runs are a control for combined internal dynamics. Their difference from PST does not isolate the quartic term. The interacting arm did not meet 95% at any tested size by its declared horizon. The decoupled system remains hidden and never releases. The engineered pulse can sharpen a single-preparation release relative to uniform dual rail while requiring a later clock than the one-mode spin baseline. Large uniform and engineered chains use single-particle dynamics for honest timing. The interacting comparison is full Fock space at lengths 2 through 4 with one preparation.

At fixed M the certified time grows linearly with distance for large L. More preparations shorten the active interval as M^(−1/d). At fixed M the active lock ratios tend to 1/(2π) for the 017 edge proof and 2/π for the quadratic-bulk proof, while the passive ratio tends to one. The first reliable window grows in absolute time but narrows as a fraction of the nominal time. A single L=64 device uses 128 complex modes and reads two output occupations. M such devices cost 128M mode preparations and at most M output-zone occupation measurements. The resource figure includes early readout reliability at 90% of the nominal clock; ideal peak reliability is one throughout.

## Frozen schedule under held-out perturbations

Each entry below uses 20 predetermined seeds at length 8 or 24. Link perturbations are bounded uniform relative draws, with a global recapping if any link would exceed the maximum norm. Onsite disorder is bounded Hermitian number-conserving rail mixing and detuning. Parasitic hopping joins the input and output and its level bounds the full physical norm of that extra edge. The nominal analytic release clock and fixed occupation decoder are kept for the frozen column. Recalibration is optimal one-copy readout at the same clock. Rescheduling keeps the occupation decoder and searches a predeclared window from 0.75 to 1.25 nominal transfer times.

| L | Perturbation envelope | Frozen median | Frozen ≥95% | Recalibrated median | Rescheduled median | Worst-envelope active endpoint |
|---:|---|---:|---:|---:|---:|---:|
| 8 | 1% link | 0.999806 | 20/20 | 0.999806 | 0.999882 | 4.10839 |
| 8 | 5% link | 0.994692 | 20/20 | 0.994692 | 0.997266 | 3.99267 |
| 8 | 10% link | 0.977773 | 15/20 | 0.977773 | 0.989304 | 3.88793 |
| 8 | 0.01 J onsite | 0.999437 | 20/20 | 0.999707 | 0.999437 | 4.14358 |
| 8 | 0.1 J onsite | 0.946213 | 9/20 | 0.971214 | 0.947325 | 4.14358 |
| 8 | 0.025 J parasitic | 0.999148 | 20/20 | 0.999148 | 0.999148 | 0.4 |
| 24 | 1% link | 0.999264 | 20/20 | 0.999264 | 0.999576 | 19.47 |
| 24 | 5% link | 0.978055 | 18/20 | 0.978055 | 0.989623 | 18.9074 |
| 24 | 10% link | 0.908338 | 4/20 | 0.908338 | 0.959732 | 18.3634 |
| 24 | 0.01 J onsite | 0.997844 | 20/20 | 0.998991 | 0.997844 | 19.6451 |
| 24 | 0.1 J onsite | 0.806845 | 0/20 | 0.905243 | 0.812933 | 19.6451 |
| 24 | 0.025 J parasitic | 0.997588 | 20/20 | 0.997588 | 0.997588 | 0.4 |

The worst-case certificates use the permitted link envelopes, including the norm cap, rather than selecting a favorable draw. The parasitic correction adds twice the time-integrated full off-graph norm to the ideal trace bound. Weak parasitic terms can retain robust late decoding while strongly reducing the certified early interval. The reported release-time distribution is conditional on achieving the threshold in the declared window. It is empirical spread, not statistical proof of a certified bound.

Uniform local loss and local dephasing were evaluated for honest propagation under the specified Markov models. They have no active certificate here. The detector and input flip controls are classical detector error and a local mixture of the two preparations. The detector model leaves the physical state unchanged. The preparation retains an identical complement and is covered by the ideal bound by convexity. The noise table separates frozen, recalibrated and rescheduled guessing. Environment records are not supplied to Bob.

## Clock tolerance, capture and negative controls

For one preparation the largest symmetric bounded offset about the perfect clock that guarantees ideal 95% is half the first release window. At L=8 this is 0.980246 in physical clock units. The clock figure separately gives the mean for Gaussian jitter. A deterministic tolerance and a mean under a random clock error answer different questions.

Perfect transfer does not leave a permanent record in the evolving chain. In the capture calculation an even local fermionic swap transfers the boundary modes into isolated private vacuum memory. The simulated memory retains the readout probability from that capture clock, including the off-peak example in the data. The comparison without capture sees the probability fall as the excitation leaves the output.

| Four-cell negative control | First sampled guess above 51% | Points above the protected quadratic certificate |
|---|---:|---:|
| full access | 0 | 182 |
| protected PST | 2.19911 | 0 |
| expanded access | 1.18682 | 0 |
| shortcut | 1.29154 | 35 |
| accelerated ×3 | 0.733038 | 117 |
| modified last link ×4 | 1.50098 | 0 |

Full access makes the secret recoverable at preparation. Interior access removes a protected cut. A shortcut creates an off-graph interaction, global acceleration changes the lab generator, and increasing the last link beyond its budget invalidates the nominal edge strengths. Some violations of the physical assumptions still satisfy a loose numerical bound at sampled clocks. Fast-forwarding a known quadratic matrix in classical software gives no access to an unknown deposited state.

Quadratic dynamics suffices for single-preparation autonomous release under protected physical custody. A spatial SYK implementation should be compared on the same physical norm caps, measurement access and preparation cost. It would need to improve robustness, readout reliability or practical release windows while retaining a continuous active certificate. Nothing in this benchmark establishes computational time-lock security, complete commitment, or a validated hardware implementation.

## Reproduction

Run `python -m experiments.experiment_018_perfect_state_transfer` to regenerate the data and figures, and `python -m unittest discover -q` to run the suite. All analytic, sampled, SDP and archive results are labeled separately. The metadata record declared sample grids, seeds, precision, versions and stopping conditions.

[Metadata](experiment_018_metadata.json) · [Timing](experiment_018_timing.csv) · [Active strategies](experiment_018_active.csv) · [Held-out trials](experiment_018_disorder.csv) · [Noise](experiment_018_noise.csv) · [Clock and capture](experiment_018_clock.csv)

- [Engineered physical architecture (PDF)](experiment_018_figures/01_architecture.pdf) · [PNG](experiment_018_figures/01_architecture.png)
- [Analytic and numerical validation (PDF)](experiment_018_figures/02_validation.pdf) · [PNG](experiment_018_figures/02_validation.png)
- [Hiding-to-release transition (PDF)](experiment_018_figures/03_transition.pdf) · [PNG](experiment_018_figures/03_transition.png)
- [Scaling with physical distance (PDF)](experiment_018_figures/04_scaling.pdf) · [PNG](experiment_018_figures/04_scaling.png)
- [Matched Hamiltonian comparison (PDF)](experiment_018_figures/05_comparison.pdf) · [PNG](experiment_018_figures/05_comparison.png)
- [Disorder robustness (PDF)](experiment_018_figures/06_disorder.pdf) · [PNG](experiment_018_figures/06_disorder.png)
- [Physical resource tradeoff (PDF)](experiment_018_figures/07_cost.pdf) · [PNG](experiment_018_figures/07_cost.png)
- [Release-window robustness (PDF)](experiment_018_figures/08_capture.pdf) · [PNG](experiment_018_figures/08_capture.png)
