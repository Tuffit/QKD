# Experiment 019 — Spatial SYK versus quadratic physical delayed release

**Weak genuine local SYK interaction permits single-preparation release.** The three-cell, eight-Majorana-per-cell, all-cell arm at λ=0.05 reaches 97.835% with the unchanged occupation decoder. The interior-only arm at λ=0.1 reaches 97.923%. The matched quadratic reference reaches 100% and has the longer rigorous active hiding interval. Stronger full-chain local disorder degrades even the optimal accessible snapshot. These results support engineered quadratic transport as the default for transferring a larger secret under the tested physical assumptions.

## Architecture, resources and preparation

Each physical subsystem contains complete fermionic modes. The only transport terms hop matching rails between adjacent cells. Their two-cell operator norm is 2|Jₗ| over the full Fock space, which includes every state accessible after a physical intervention. All connected principal arms use maximum norm one. The uniform and engineered profiles coincide at two and three cells. Four six-Majorana cells supply a separate spatial comparison where the edge profiles differ. The receiver can measure the full even algebra of the last cell, including spectator modes, and keep private memory. All complex modes count toward the preparation cost.

Local quartics use the repository convention χ²=1/2, real Gaussian coefficients of variance 6/n³ before normalization, and local independent seeded disorder. The centered RMS of each selected quartic is one before applying λ. The quadratic disorder arm matches centered RMS on each cell. A second arm matches the full local operator norm instead. Both keep the intercell links fixed. The resource table separately gives full and parity-sector dimensions, actual edge norms, total Hamiltonian RMS, and a centered total-norm upper bound.

The vacuum encoding occupies one of the first cell’s rails. The filled encoding adds a common product occupation background. With spectator modes present, mode 2 is occupied in every cell. For four-Majorana cells the other cells instead start with rail 0 occupied. The hypotheses differ by an even local rail exchange and preserve the same global parity in both preparations. The numerical tests verify the initially equal complement using independent signed fermionic reductions. There is no globally entangled reference state in this experiment.

| Majoranas per cell | Max relative residual after a local quadratic fit in fixed parity | Interpretation |
|---:|---:|---|
| 4 | 1.45e-16 | Quartic is a parity-sector scalar |
| 6 | 5.0024e-16 | Hodge-dual to bilinears within fixed local parity |
| 8 | 1 | Quartics retain genuinely nonquadratic terms within fixed local parity |

Links exchange local parity, so a quadratic representation within each six-Majorana sector does not make the full chain globally quadratic. The eight-Majorana pilot has nonzero number-changing onsite action in both preparations. In the weak all-cell SYK run the maximum honest weight outside the initial total-number sector is 15.368%. Thus the interaction actually acts on the prepared state. The finite-cell results alone do not establish generic SYK scrambling. [SYK background](https://arxiv.org/abs/1604.07818)

## Honest release and active certificates

| Three 8-Majorana cells, vacuum | λ | Frozen occupation peak | Helstrom peak | Passive 51% bracket or exact | 95% clock / window width | Certified active time | First tested active >51% |
|---|---:|---:|---:|---|---|---:|---:|
| engineered | 0 | 1 | 1 | 1.0905 | 3.7965 / 1.2927 | 0.28284 | 1.0741 |
| SYK weak follow-up | 0.05 | 0.97835 | 0.98717 | 0.99965–1.1107 | 3.9986 / 0.7775 | 0.1 | 1.0941 |
| spatial SYK | 0.25 | 0.70204 | 0.78104 | 0.99965–1.1107 | — / — | 0.1 | 1.0941 |
| hybrid interior | 0.1 | 0.97923 | 0.9825 | 0.99965–1.1107 | 3.9986 / 0.88858 | 0.1 | 1.0941 |
| quadratic RMS | 0.25 | 0.73596 | 0.93266 | 0.99965–1.1107 | — / — | 0.1 | — |
| quadratic norm | 0.25 | 0.68218 | 0.91925 | 0.99965–1.1107 | — / — | 0.1 | — |

The fixed occupation decoder reports logical rails or erasure, with an unbiased guess on erasure. It keeps the spectators unmeasured. The separate fully accessible Helstrom distinguishes the actual output hypotheses at each time. The curve files give a fixed parity effect, a pilot-trained even effect, and optimal pilot choices of individual degree-two and degree-four observables. These measurements remain local and frozen after calibration. Where conclusive outcomes can be wrong, repeated counts use the exact trinomial likelihood and their extra mode-preparation costs. The ten-copy result is a recalibrated accessibility check, distinct from the frozen one-preparation protocol.

For the vacuum engineered reference the certified active lock ratio is 0.0745 and the exact passive ratio is 0.28723. For the weak all-cell SYK and interior-only hybrid the certified ratios are 0.025009 and 0.025009. Their passive ratios use the lower endpoint of a numerical bracket and the report provides the upper endpoint in the raw data. No ratio is assigned if 95% never occurs. Sampled contiguous windows can miss narrower excursions and certify neither between-sample correctness nor the earliest possible active breach.

The 017 bound is continuous and permits arbitrary physical boundary controls, adaptivity, and joint boundaries across independent copies. The stronger 018 result applies directly to the vacuum quadratic transport. The random number-changing quadratic arms, filled background and genuine quartics require the general argument. For the vacuum interacting arms the existing 017 additive Duhamel result compares the full evolution to the quadratic reference. Subtracting a scalar from the onsite sum preserves its action on observables. Since onsite terms are disjoint, its half spectral width is the sum of local half widths. The correction is 2τ times that sum, with an off-graph contribution when present. The experiment takes the better of this corrected bound and the general edge certificate. At the primary interacting shortlist strengths the better endpoint is still the general 017 endpoint. [Experiment 017 locality proof](experiment_017_theorem.md) · [Experiment 018 quadratic bound](experiment_018_analytic_derivation.md)

The quadratic benchmark itself has an active–passive gap. A coherent memory strategy achieves 51.0144% at τ=1.0741, before its exact passive crossing at τ=1.0905. This remains above the elapsed time through which the analytic upper certifies hiding.

The active tests retain the conditional quantum states of the measurement history and the coherent probe’s ancilla. They include occupation, adaptive projective-and-parity instruments and even boundary pulses. The boundary operations are instantaneous in the simulation and the elapsed clock counts protected drift. Each tested strategy supplies a lower bound on the optimized adversary. The full physical pad starts at dimension four and grows to sixteen. The unrestricted finite-slot SDP was outside the chosen scope. The analytic bounds hold independently of that optimization. Earlier or equal sampled breaches do not establish equality of the true active hiding time.

## Transport, decoding loss and coherent refocusing

At λ=0.25 the all-cell SYK, RMS-matched quadratic and norm-matched quadratic peak Helstrom successes are 0.78104, 0.93266 and 0.91925. The frozen occupation readout also leaves an additional gap. A weaker optimal output signal accounts for part of the lost peak. Matching local RMS and the physical edges can leave different onsite operator norms. The separate norm arm matches those full onsite norms and still shows reduced refocusing.

The pilot global target-overlap diagnostic at the declared clock is 1 for quadratic, 0.92585 for interior-only and 0.26656 for all-cell λ=0.25. The cell-and-pair trace distances, entropy and input–output mutual information quantify alternative locations of information. The local Hilbert–Schmidt fraction separates accessible state weight from Heisenberg operator growth. Exact Clifford expansions on two eight-Majorana cells distinguish words touching the output from words supported wholly inside it. Matching within a run and varying λ support a refocusing interpretation. Those overlaps alone cannot separate destructive spectral interference from changes in the spectral support of the target. [Operator-size background](https://arxiv.org/abs/1802.02633)

| Four cells of six Majoranas, vacuum | Peak fixed guessing | Ideal-target overlap at nominal clock | 95% window width |
|---|---:|---:|---:|
| engineered | 1 | 1 | 1.4948 |
| uniform | 0.98623 | 0.97245 | 0.94248 |
| hybrid all | 0.62077 | 0.097503 | — |
| hybrid interior | 0.74906 | 0.31734 | — |
| hybrid selected | 0.83087 | 0.53609 | — |

The four-cell geometry separates the uniform and engineered edge profiles. Within the engineered geometry, limiting the local disorder to a single interior cell preserves more of the target overlap. This comparison changes the number of interacting cells as well as their location, while preserving their per-cell RMS. It does not independently isolate the placement effect at equal total onsite strength.

## Held-out robustness and resource tradeoffs

The predeclared shortlist contains engineered quadratic, all-cell λ=0.25 SYK and interior-only λ=0.10. The all-cell λ=0.05 follow-up was selected after seeing seed 7 and before evaluating this follow-up on the held-out seeds. All four use the same fixed pilot clock search range and freeze their own occupation maximum. The table gives trials reaching the 95% target with the frozen protocol. The nominal clock can differ between profiles. Clock uncertainty averages five fixed offsets from −5% to +5% of the common nominal PST time, with the worst of the five recorded separately. Perturbation cases share reproducible seeds. Recalibration, physical rescheduling and their combination are separately recorded. The proportions describe this finite ensemble.

| Model | Local draws | 1% links | 10% links | Onsite | Shortcut | Preparation | Clock | Local-draw mean frozen / recalibrated |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| engineered | 20/20 | 20/20 | 20/20 | 20/20 | 20/20 | 20/20 | 20/20 | 1 / 1 |
| spatial SYK | 0/20 | 0/20 | 0/20 | 0/20 | 0/20 | 0/20 | 0/20 | 0.7305 / 0.80564 |
| hybrid interior | 20/20 | 20/20 | 20/20 | 20/20 | 20/20 | 9/20 | 20/20 | 0.97884 / 0.98538 |
| SYK weak follow-up | 20/20 | 20/20 | 20/20 | 20/20 | 20/20 | 17/20 | 20/20 | 0.98095 / 0.98995 |

For connected cases the generic bound uses the worst declared per-link envelopes and the known full shortcut norm, independently of onsite strength or seed. The sharper corrected quadratic calculation uses the known local terms for each realization and the declared field envelope. Site occupation flips are mixtures of the same local preparations and need no new interface. A clock-error perturbation changes honest readout timing and does not accelerate the device. Full protection cannot be inferred from release robustness. The negative controls remove a protected cut, introduce a shortcut, or exceed the protected link cap. The two disconnected controls remain hidden throughout the checked times.

| Matched shortlist | Certified time with weak shortcut | Fraction of nominal certificate retained | Tested breach on common clocks | Pareto front |
|---|---:|---:|---:|---|
| engineered | 0.26355 | 0.93179 | 1.7772 | Yes |
| spatial SYK | 0.097531 | 0.97531 | 1.7772 | No |
| hybrid interior | 0.097531 | 0.97531 | 1.7772 | Yes |
| SYK weak follow-up | 0.097531 | 0.97531 | 1.7772 | Yes |

The Pareto calculation uses separate objectives for certified duration and ratio, conservatively estimated passive ratio, the first tested active breach, peak and window, held-out frozen success, cost, accessible modes, and fractional certificate retention. A missing release contributes zero to functionality objectives and stays undefined in timing tables. Fractional retention can favor an architecture with a shorter baseline certificate. The absolute corrected times above expose that distinction. A point on this empirical front is not a proof of better active resistance. None of the tested interacting configurations exceeds the quadratic certificate under matched access and resource caps.

## QET and the next architecture

The spatial channel transfers information by natural evolution. Its Hamiltonian does not itself realize measurement-and-feedforward QET. A small Bob-only readout compares conditional rotations, zero rotation, the same rotation without feedback, and a measurement of local onsite energy. These conditions supply no message from Alice and hence add no communications interface. They do not demonstrate a QET advantage over ordinary local decoding. An externally supplied, bit-correlated Alice outcome would require a separate security proof.

| Bob-only readout at the pilot clock | Conditional rotation | Zero rotation | No feedback | Onsite energy | Helstrom |
|---|---:|---:|---:|---:|---:|
| engineered | 0.5 | 0.5 | 0.5 | 0.5 | 1 |
| spatial SYK | 0.5 | 0.5 | 0.68812 | 0.60172 | 0.77391 |
| hybrid interior | 0.5 | 0.5 | 0.9715 | 0.5 | 0.9825 |
| SYK weak follow-up | 0.5 | 0.5 | 0.5 | 0.67492 | 0.98717 |

The quadratic certificate advantage is a proven difference between upper bounds for two specified physical models. Nominal and held-out readout favor engineered transport, which is a separate physical performance result. The tests leave a gap between active upper and lower bounds and do not establish an actual security ordering. Interior-only SYK retains viable release under several studied perturbations, but provides no demonstrated improvement in absolute certified hiding or preparation cost. Experiment 020 should start with the engineered reference for transferring a multi-bit payload or preimage and carry over the explicit per-link, access, and preparation assumptions. An interacting alternative would first need a concrete robustness or resource gain under those conditions.

## Reproducibility

Run `python -m experiments.experiment_019_spatial_syk` and run `python -m unittest discover -q` for the full suite. The metadata record seeds, grids, tolerances, exposure assumptions and runtime. Sparse full Fock evolution stops at dimension 4096. Four cells with eight Majoranas each were outside that limit. The archived 017 and 018 endpoints were independently reproduced. No previous outputs were overwritten.

[Metadata](experiment_019_metadata.json) · [Nominal sweep](experiment_019_nominal.csv) · [Resource accounting](experiment_019_resources.csv) · [Active strategies](experiment_019_active.csv) · [Held-out trials](experiment_019_robustness.csv) · [Pareto data](experiment_019_pareto.csv)

- [Spatial SYK architecture (PDF)](experiment_019_figures/01_architecture.pdf) · [PNG](experiment_019_figures/01_architecture.png)
- [Interaction-strength dependence (PDF)](experiment_019_figures/02_interaction.pdf) · [PNG](experiment_019_figures/02_interaction.png)
- [Matched dynamical comparison (PDF)](experiment_019_figures/03_comparison.pdf) · [PNG](experiment_019_figures/03_comparison.png)
- [Spatial propagation (PDF)](experiment_019_figures/04_propagation.pdf) · [PNG](experiment_019_figures/04_propagation.png)
- [Operator structure and accessibility (PDF)](experiment_019_figures/05_operators.pdf) · [PNG](experiment_019_figures/05_operators.png)
- [Active certificates and tested attacks (PDF)](experiment_019_figures/06_active.pdf) · [PNG](experiment_019_figures/06_active.png)
- [Held-out disorder robustness (PDF)](experiment_019_figures/07_robustness.pdf) · [PNG](experiment_019_figures/07_robustness.png)
- [Resource and security Pareto front (PDF)](experiment_019_figures/08_pareto.pdf) · [PNG](experiment_019_figures/08_pareto.png)
