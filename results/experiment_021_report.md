# Experiment 021 — Masked physical admission

The expected-codeword PST audit closes the specific physical authentication gap in Experiment 014 under fixed classical labels, protected custody and exact readout. At the exact transfer clock, a correctly admitted preparation guarantees a valid forced candidate. Cut-and-choose bounds acceptance with no validated candidate by the reciprocal binomial coefficient, even for arbitrary entangled deposits. A hardware-level fixed-label protocol and a concrete post-quantum classical layer remain open.

## Ideal soundness and forced consistency

Exact spectra at K = 2 through 6 agree with the theorem to 5.6e-17. For K = 4 and a = 2, the entangled saturator has joint acceptance and failure 0.166667 and failure given acceptance 1. The latter follows because the strategy accepts only on its targeted good-position patterns. The all-inverted deposit is detected with exact expected-word admission. Code membership alone accepts deliberately different valid words. The two-cell Fock test distinguishes the expected rail even though the energies of the inverted input have the same distribution and the two preparations have the same parity.

The Experiment 014 projective GHZ witness replays at 1.00000000 for the minimum joint acceptance and opposite result over all six audit subsets. Its separate parity-cat audit replay accepts with probability 0.95. The archived collective gap lower bound is 0.8342557873. Experiment 021 changes the measured observable and adds a trusted route to sacrificed inputs. The Experiment 014 result remains valid for its original architecture. Experiments 012 and 013 supplied consistency and preparation-key controls without this exact, authenticated source-projector guarantee.

For exact PST, an admitted rail occupation and the matching output occupation are related by a full Fock-space mirror identity. The controls show that a source-only test can accept unauthenticated background excitations even when the ideal output is correct. A full preparation test rejects these. Trusted bulk initialization is explicit in the primary model, especially for hiding, effect calibration and any claim about the complete state.

The forced verifier searches all retained words, applies each authenticated mask and validates the reconstructed preimage. One correct masked word suffices. The no-candidate event is distinct from two different valid preimages or disagreement with a valid voluntary disclosure. The latter cases require a classical binding guarantee. Aborted admissions, including refusals and incomplete openings, do not contribute to the joint failure event.

## Hiding, clocks and hardware faults

In the ideal classical functionality the exposed masked values and retained masks have total variation zero between honest preimage hypotheses. The certificate applies to the complete retained-chain transcript with Bob’s adaptive output access. It scales with the retained codeword diameter summed over registers. A direct unmasked audit or a deterministic digest distinguishing two known candidate preimages has total variation one. SHA-256 is an integrity demonstration here. A classical layer must justify the fixed-label and selective-opening properties in the presence of quantum side information and specify the early candidate-verification interface.

The loading control counts elapsed evolution from preparation. At 1% of the nominal mirror time before the audit, the uncoded K = 4 control passes an undisturbed full honest source audit with probability 0.000338744. The late start of an administrative clock cannot undo that transport or its leakage. The paused protocol avoids this effect. Leakage and completeness from active loading are reported as separate quantities.

With uniformly calibrated product effects at K = 12 and a = 6, α = η = 10⁻⁴, the proven joint bound is 0.00108849, versus 0.00108225 ideally and 0.0616823 from the direct additive estimate. With a 1% independent common fault flag and no guarantee on that branch the bound becomes 0.0110776. The coherent spectra and exact timing-offset Fock calculations check the mathematical bounds for specific effects. Experiment 020’s 99.9933% Hamming result under held-out shared 1% link disorder is a reliability result for that sampled model.

The replay of Experiment 020’s 1% shared detector inversion gives 1% undetected decoder error for uncoded and Hamming release. In the new fixture, a shared inverted audit rejects an honest word. A correspondingly inverted deposit can pass that same faulty audit. Its wrong forced output fails the fixture’s preimage validation. That example gives joint accept-and-fail probability one conditional on the audit fault being present and on the matched malicious deposit. No small bound follows from allowing arbitrary shared hardware faults.

## Physical budgets

The least-cost design for the 2.5% target uses K = 8. The target table uses the larger audit size among equally cheap solutions when available, to retain fewer leaking chains. At a = 5 the joint bound is 0.0178571 with 2,056 uncoded or 4,136 Hamming chains. A balanced K = 8, a = 4 allocation reaches 1/70 and uses the same number of preparations. Both codes have unit ideal honest completion at the nominal clock. Relative to each code’s first 95% complete-recovery time, the selected allocation has lock ratio 0.5343 uncoded and 0.5415 Hamming. Hamming can recover earlier in the erasure model, at the cost of more physical chains and a larger diameter.

| Target | K | Audited | Retained | Ideal joint bound | Chains, uncoded / Hamming | Certified interval, uncoded / Hamming |
|---|---:|---:|---:|---:|---:|---:|
| .025 | 8 | 5 | 3 | 0.01786 | 2,056 / 4,136 | 53.5313 / 52.9423 |
| .01 | 9 | 5 | 4 | 0.007937 | 2,313 / 4,653 | 53.2874 / 52.7011 |
| 10⁻³ | 13 | 8 | 5 | 0.000777 | 3,341 / 6,721 | 53.0990 / 52.5147 |
| 10⁻⁶ | 23 | 13 | 10 | 8.741e-07 | 5,911 / 11,891 | 52.5180 / 51.9401 |
| 2⁻³² | 35 | 18 | 17 | 2.204e-10 | 8,995 / 18,095 | 52.0775 / 51.5045 |
| 2⁻¹²⁸ | 132 | 68 | 64 | 2.814e-39 | 33,924 / 68,244 | 50.9931 / 50.4320 |

Durations use the archived time units, with nominal length-64 transfer at 100.531. The table chooses the least total K by the central binomial coefficient, then maximizes the audited count within target. The Pareto flags in the budget CSV use chains, unconditional soundness and certified hiding duration. Any claim with hardware error must use the uniform calibration bounds and account for shared faults. K above 32 is analytic extrapolation, with no many-register Fock simulation or hardware demonstration. The code- and length-matched Experiment 020 one-register endpoints are reproduced in the archive table.

## Decision for Experiment 022

Proceed with conditional integration tests using the authenticated router model, exact fixed labels and a shared validation target for both opening paths. An end-to-end claim would require independently justified fixed-label commitments and a quantum-sound, selectively hiding relation proof, calibrated detector and source effects including correlated faults, a verified clock and route, and control of unauthorized interfaces. The operator proof establishes per-batch probabilistic admission soundness. It supplies no computational time-lock guarantee.

## Reproduction and artifacts

Run **python -m experiments.experiment_021_physical_admission** and **python -m unittest discover -q** from the repository root with the project dependencies available. The large budgets are closed-form calculations. The exact attacks use finite Hilbert-space diagonalization, a full two-cell Fock model and deterministic transcript fixtures.

- [Mathematical proof](experiment_021_soundness_theorem.md) · [Protocol and assumptions](experiment_021_protocol_specification.md)
- [Metadata and numerical residuals](experiment_021_metadata.json) · [Budgets](experiment_021_budgets.csv) · [Targets](experiment_021_targets.csv)
- [Spectra](experiment_021_spectra.csv) · [Quantum attacks](experiment_021_attacks.csv) · [Physical source controls](experiment_021_fock.csv)
- [Transcript guards](experiment_021_protocol.csv) · [Detector faults](experiment_021_detectors.csv) · [Early hiding](experiment_021_transcript.csv)
- [Noisy bounds](experiment_021_noise.csv) · [Architecture controls](experiment_021_comparisons.csv) · [Archive regressions](experiment_021_archive.csv)

## Figures

- Masked admission timeline · [PDF](experiment_021_figures/01_timeline.pdf) · [PNG](experiment_021_figures/01_timeline.png)
- Ideal soundness versus audit budget · [PDF](experiment_021_figures/02_ideal_soundness.pdf) · [PNG](experiment_021_figures/02_ideal_soundness.png)
- Exact norms and correlated attacks · [PDF](experiment_021_figures/03_quantum_spectra.pdf) · [PNG](experiment_021_figures/03_quantum_spectra.png)
- Hiding after the permitted transcript · [PDF](experiment_021_figures/04_transcript_hiding.pdf) · [PNG](experiment_021_figures/04_transcript_hiding.png)
- Physical admission and validated recovery · [PDF](experiment_021_figures/05_validated_recovery.pdf) · [PNG](experiment_021_figures/05_validated_recovery.png)
- Imperfect admission and release · [PDF](experiment_021_figures/06_noisy_soundness.pdf) · [PNG](experiment_021_figures/06_noisy_soundness.png)
- Resource cost and hiding duration · [PDF](experiment_021_figures/07_resources.pdf) · [PNG](experiment_021_figures/07_resources.png)
- Earlier verification controls · [PDF](experiment_021_figures/08_previous_controls.pdf) · [PNG](experiment_021_figures/08_previous_controls.png)
