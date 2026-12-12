# Experiment 008 — Autonomous time-dependent information release

**Classification. Approximate autonomous information release under restricted access.** The positive findings concern a fixed-access passive decoder and a finite grid. The trusted controls and explicit early interventions examined here bound the interpretation.

## Protocol and model

Alice operates the trusted preparation apparatus. It prepares the ground state of the disclosed coupled Hamiltonian and applies a local parity-even encoding for a uniformly random bit. The apparatus then hands Bob access only to the designated algebra. The fixed Hamiltonian evolves the encoded system. In the trusted model a physical controller sets the energy scale and the run schedule, and Bob chooses when to measure within his access. The basis, settings, model parameters, alphabet, and decoder are public. Encoding IV also sends its outcome at preparation. Every decoder uses the same rule for both hypotheses and receives zero post-preparation messages. Each copy is independently prepared with the same bit.

Access I contains the right partition only. Access II contains all right Majoranas. Access III contains the paired left and right Majoranas from Bob’s partition. The paired readout presumes physical access to both partners. All measurement calculations use the accessible even Majorana algebra and its parity sectors. The test grid spans dimensionless time 0 to 100, with extra samples around threshold crossings. Charged work is the change in total Hamiltonian expectation produced by the fixed Bob operation.

For each preparation the decoder compares the two model-predicted accessible densities. Helstrom discrimination and the squared-fidelity product bounds follow standard state-discrimination theory. The matched-support baseline changes one or both available monomials using a recorded seed. Configuration A has a single local quartic monomial, so its control retains that monomial and changes the bilinear. [Watrous, The Theory of Quantum Information](https://johnwatrous.com/wp-content/uploads/TQI.pdf#page=132) · [Maldacena and Qi, Eternal Traversable Wormhole](https://arxiv.org/abs/1804.00491)

## 1. Which encoding changes distinguishability the most?

The strongest initially hidden single-copy state in the reference grid is **III_opposite_A1** in A, with paired left-right access. Its peak is D = 0.810944 and guessing probability 0.905472 at time 1.525. B peaks at D = 0.663327 using III_opposite_A1 and paired left-right.

| Encoding family | Config | Access | Initial D | Peak D at largest change | Gain |
|---|---|---|---:|---:|---:|
| I | A | paired left-right | 0 | 0.3277 | 0.3277 |
| II | C | paired left-right | 0 | 0.6604 | 0.6604 |
| III | A | paired left-right | 0 | 0.8109 | 0.8109 |
| IV | C | full right | 0.1536 | 0.4219 | 0.2683 |

For IV, B’s largest initial classical-quantum distance is 0.421976. This leakage is visible when the decoder includes the preparation transcript. The squared pure-state overlap for III is cos²(2φ) + ⟨A⟩² sin²(2φ). The opposite rotations therefore become orthogonal at π/4 only for zero ground expectation. The preparation table records each overlap and both physical and transcript-augmented global distances.

## 2–4. Approximate transition, preparation budget, and early hiding

4,206 sampled profiles meet a tested target with a positive hidden prefix and a contiguous decoding interval formed from at least two samples. The criteria use the passive snapshot upper bound through the entire sampled prefix and the achievable independent-measurement success throughout the release window at the same budget. For the selected B schedules the target is 1% early guessing advantage and 95% late success.

1. **matched support unitary with restricted right access.** At 100 preparations the sampled lock ends at 0.675. Decoding runs from 65.75 through 67.8333, a duration of 2.08333 after a transition of 65.075. The early upper bound on guessing probability is 0.509768 and the late minimum is 0.950093. The fixed interval requires at least 100 preparations for the chosen independent decoder, with an early upper bound of 0.509768 at that same count.
   The late-to-early guessing-advantage ratio is at least 46.0798.
   The threshold is later lost. The sampled trajectory has 2 decoding window(s).
   The strongest tested local policy at the selected lock and budget achieves guessing probability 0.507233.
2. **III opposite A1 with paired left-right access.** At 10 preparations the sampled lock ends at 0.00857696. Decoding runs from 1.05 through 6.2, a duration of 5.15 after a transition of 1.04142. The early upper bound on guessing probability is 0.508589 and the late minimum is 0.950154. The fixed interval requires at least 10 preparations for the chosen independent decoder, with an early upper bound of 0.508589 at that same count.
   The late-to-early guessing-advantage ratio is at least 52.4087.
   The threshold is later lost. The sampled trajectory has 13 decoding window(s).
   The strongest tested local policy at the selected lock and budget achieves guessing probability 0.50626.

Analyticity constrains the sharpness of the release. Each matrix entry of the restricted state difference is a finite sum of analytic phase factors. Vanishing throughout an open interval forces that difference to vanish at all times under the same Hamiltonian and access. The direct commutator expansion in the short-time table resolves the first nonzero accessible order, including mixed left-SYK and coupling terms. The quoted nonzero windows are sampled claims and time uncertainty is tested separately.

For B’s deterministic encoding, the onset is restricted right quadratic, full right linear, paired left-right linear. The restricted-right quadratic coefficient is 0.00618356. Right-only access detects no signal from left evolution alone. The restricted-right second-order term includes a mixed contribution from the left Hamiltonian and the interaction.

## 5. Can adaptive early access help?

The greatest tested single-copy improvement is 0.0301384 from three_adaptive_projective for IV_public_outcome at time 1, with paired left-right. Its success is 0.709693 versus 0.679555 passively. Across IID budgets, the largest tested gain is 0.0980473 at 1,000,000 copies. Adaptive probe bases are selected from the two conditional predictions given the observed record. A separate coherent strategy stores a probe flag and measures it jointly with Bob’s later subsystem. These probabilities are achievable lower bounds for explicit local operations. The snapshot upper bounds apply to passive observation at a single time.

## 6. Can Hamiltonian control bypass the wait?

For purely right readout, removing the interaction after preparation holds B’s unitary encoding at its initial distance, with maximum guessing advantage 1.02e-13 in the full-right control. Local pulses can change the dynamics when the coupling remains present. Uniform rescaling of the actual encoded system gives U(λH,t/λ) = U(H,t) and correspondingly reduces the laboratory wait, as checked with independent exponential propagation. A simulator that only knows H and both possible encodings has no additional sample of the secret at t=0. The shortcut requires access to the physical encoded system or a separate way to acquire the unknown state.

## 7. What does QET add?

Across the B unitary trajectory with paired access, the greatest increase from a secret-independent fixed rotation under energy readout is 0.0232369 in guessing probability. The greatest minimum extracted work across both preparations for that rotation is 0.00176368 J. Fixed unitary conjugation preserves the accessible trace distance, as verified numerically. The autonomous transfer is already present with no operation by Bob. An outcome-conditioned QET step based on Alice’s private outcome is unavailable in this protocol.

The explicit local-decoder comparison at the selected late midpoints reaches 0.989391 with the two_projective policy at its selected budget of 10 preparations.

## 8. What transfers across disorder?

| B schedule | Decoder | Held-out pass fraction | Median late minimum | Worst late minimum | Largest early upper bound |
|---|---|---:|---:|---:|---:|
| 1 | frozen | 0/4 | 0.55887 | 0.507584 | 0.512417 |
| 1 | recalibrated | 0/4 | 0.870368 | 0.785565 | 0.512417 |
| 1 | time calibrated Helstrom | 0/4 | 0.871861 | 0.787185 | 0.512417 |
| 2 | frozen | 0/4 | 0.441316 | 0.335234 | 0.515886 |
| 2 | recalibrated | 0/4 | 0.243506 | 0.131091 | 0.515886 |
| 2 | time calibrated Helstrom | 0/4 | 0.944258 | 0.932038 | 0.515886 |

The held-out seeds are separate from the seed-7 angle, support, and parameter sweep. The robustness table separately tests clock offsets, Hamiltonian perturbations, readout errors, a preparation admixture of the unencoded ground state, and a normalized parity-even dephasing channel. These are sensitivity settings with dimensionless parameters.

## 9–11. Trust assumptions, physical interpretation, and a time-lock puzzle

The observed release assumes a trusted encoded-state preparation, fixed and calibrated evolution including its scale, access restricted to the stated even algebra, and independent preparations at the declared cost. The approximate passive release is an autonomous physical information-transfer effect. A deployable timing primitive would additionally need enforced hardware access and control assumptions and evidence that its hiding margin survives the permitted active strategies, disorder, and timing uncertainty. A computational puzzle would require a separate encoding and security argument that gives a sequentiality or resource lower bound to a solver who holds the puzzle instance. The elapsed time in this model supplies no such lower bound.

## Reproduction and artifacts

Run `python -m experiments.experiment_008_autonomous_information_release` from the repository root. The CSV files record the raw trajectories, interval and Pareto results, product bounds, optimizers, instruments, control assumptions and robustness measurements. The JSON records the numerical checks and reference settings. Run `python -m unittest discover -v` for the regressions.
