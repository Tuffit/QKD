# Experiment 022 — End-to-end physics-based timed escrow

The ideal prototype completes voluntary and autonomous forced opening of the same 257-bit preimage. The forced path uses only previously authenticated masks and scheduled output capture. The physical admission theorem bounds the probability of accepting and then recovering no valid preimage. Distinct validated preimages are a separate classical binding event. The executable public SHA-256 variant preserves the validation demonstration and exposes an immediate known-preimage distinguishing attack.

## End-to-end execution

Both codes recovered every bit in the honest voluntary, forced and combined scenarios. The forced-only demo revoked Alice’s capability immediately after admission. When both paths ran, the complete byte strings matched. The verifier accepted valid voluntary requests at admission, within certified hiding, between the two deadlines and at capture. It rejected wrong messages, wrong randomness, malformed lengths, cross-session requests and wrong sender capabilities. A premature or forged request did not change the scheduled capture.

Exact source checks aborted deposits encoding the opposite bit, altered opening witnesses or inverted codewords. A targeted mixture of physical words passed its chosen audit subset and gave no validated forced result. In the exact K = 4, a = 2 entangled attack, joint acceptance and failure was 1/6, with failure given acceptance equal to one. The small-system Fock calculation reproduced the source-to-terminal effect relation and binomial spectra checked the bound.

An exact classical mixture yields joint failure 0.083333 and failure given acceptance 0.142857. Refusing to proceed on the good branch leaves the same joint mass and raises failure given acceptance to 1.000000. This illustrates the distinction between the joint and conditional guarantees without relying on an already-failing reply.

## Hiding and scheduled forced opening

The active certificate bounds pairwise distance of the complete ideal view for honest deposits, including the allowed classical transcript, prior boundary observations, adaptive memory and the unconditioned accept-or-abort flag. The target is trace distance 0.02, or binary success at most 51% for equal priors. The one-register physical link assumptions and fixed-label waveform remain those of Experiments 018–021. Exact tests of joint and adaptive operations in a short chain lie below the continuous bound. The tests are finite controls and the certificate is mathematical.

For the two main configurations the certified window ends at 53.531 and 52.942, with both forced captures scheduled at 100.531. The respective gaps are 47.000 and 47.589 in the archived time units. The protocol provides no guarantee at the 0.02 target in those gaps. The passive receiver can reach 95% complete recovery before the exact mirror. The earlier 95% time is used only for the performance ratio and its modeled clock tolerance.

A public deterministic digest gives total variation one for the explicit two known preimages at time zero. Physical shielding cannot hide the digest. Message-level secrecy averaged over a uniformly random 256-bit opening witness requires independently justified cryptography and transcript simulation. A gated ideal comparator with a private preimage is a different interface.

## Resources, noise and repeated attempts

| Configuration | K / a / retained | Prepared chains | Bob complex modes | Ideal joint failure upper | T hide | T complete 95 | Nominal ratio | 95% ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A | 8 / 5 / 3 | 2,056 | 1,542 | 0.01786 | 53.531 | 100.190 | 0.5325 | 0.5343 |
| B | 8 / 5 / 3 | 4,136 | 3,102 | 0.01786 | 52.942 | 97.777 | 0.5266 | 0.5415 |
| C-uncoded | 8 / 4 / 4 | 2,056 | 2,056 | 0.01429 | 53.287 | 100.128 | 0.5301 | 0.5322 |
| C-Hamming | 8 / 4 / 4 | 4,136 | 4,136 | 0.01429 | 52.701 | 97.639 | 0.5242 | 0.5398 |
| D0.01-uncoded | 9 / 5 / 4 | 2,313 | 2,056 | 0.007937 | 53.287 | 100.128 | 0.5301 | 0.5322 |
| D0.01-hamming4 | 9 / 5 / 4 | 4,653 | 4,136 | 0.007937 | 52.701 | 97.639 | 0.5242 | 0.5398 |
| D0.001-uncoded | 13 / 8 / 5 | 3,341 | 2,570 | 0.000777 | 53.099 | 100.082 | 0.5282 | 0.5306 |
| D0.001-hamming4 | 13 / 8 / 5 | 6,721 | 5,170 | 0.000777 | 52.515 | 97.543 | 0.5224 | 0.5384 |
| D1e-06-uncoded | 23 / 13 / 10 | 5,911 | 5,140 | 8.741e-07 | 52.518 | 99.946 | 0.5224 | 0.5255 |
| D1e-06-hamming4 | 23 / 13 / 10 | 11,891 | 10,340 | 8.741e-07 | 51.940 | 97.293 | 0.5167 | 0.5339 |

A is the lower-cost requested reference, using 2,056 dual-rail chains and 129,528 independently protected inter-cell links during loading. The balanced uncoded candidate C uses the same preparations and improves the ideal bound to 1.4286%. It exposes four retained registers and slightly shortens the hiding window. B is the reliability control, with 4,136 chains and a modeled 95% erasure clock half-window of 2.754, versus 0.341 for A. Both windows assume exact dynamics except the fixed readout offset. The stronger D rows are analytic estimates, with no many-register Fock simulation or build feasibility claim.

At nominal capture under the archived shared 1% link model, searching three retained candidates recovers 36.8075% for uncoded and leaves a Hamming declared-failure probability of 3.75e-12. These values average conditional product calculations over the 24 archived draws. Under a common 1% terminal detector inversion, decoder-only output is wrong with probability 1.00%. Ideal validation turns that into a declared failure with the same probability and zero undetected error. An inverted malicious source also passes an inverted audit on the common audit fault branch and is unrecoverable. Redundancy cannot amplify away a common inversion.

For A, the calibrated joint bound is 0.0179031 at hypothetical whole-register α = η = 10⁻⁴, and 0.0277241 when a separate independent 1% common-fault flag is allowed. The resulting bound misses the 2.5% target for A. At the 10⁻⁶ target, even with ideal local effects the maximum separately allowed common-fault probability is 1.26e-07. These are requirements on hardware certification. Unrestricted shared faults make the bound vacuous.

At 1% of nominal time spent in unintended transport during loading, the undisturbed source-audit pass probability for A is 2.11e-09. The physical clock must count that exposure. A device-wide parasitic bound of 10⁻⁶ per prepared chain shortens B’s certified window to 2.418 under the global perturbation comparison. Inaccurate link estimates require justified upper bounds and a verified quadratic regime or the general locality fallback.

At 100 independent fresh attempts with the A saturator, the probability of at least one accepted failure is 83.501%. A bounded-attempt policy must count fresh authenticated sessions. On each accepted run of this attack the forced path fails. The general adaptive bound uses conditional freshness and a union bound, with no independence claim for the deposited states.

## Review verdict

The ideal functionality, explicit authenticated state machine, physical admission theorem and replay data are ready for independent theoretical and numerical review. Physical locality enforces the delay and selected source access. The classical interface enforces the fixed relation, selective disclosure and both opening validations. A concrete post-quantum layer, adversarial calibration of routing and timing hardware, and bounds on common faults and uncontrolled couplings remain open. PST uses direct Hamiltonian propagation and the voluntary path is classical. The integrated experiment supplies no QET security advantage or computational sequentiality claim.

## Reproduction

Run **python -m experiments.experiment_022_timed_escrow** and **python -m unittest discover -q** with the project dependencies. Numerical results separate exact finite controls, uniform conditional mathematical bounds and archived illustrative noise models.

- [Protocol specification](experiment_022_protocol_specification.md) · [Security theorem](experiment_022_security_theorem.md) · [Assumptions and evidence](experiment_022_assumptions.md)
- [Metadata and validation](experiment_022_metadata.json) · [Resources and isolation](experiment_022_resources.csv) · [Timeline](experiment_022_timeline.csv)
- [Demonstrations](experiment_022_demonstrations.csv) · [Attacks](experiment_022_attacks.csv) · [Quantum controls](experiment_022_quantum.csv)
- [Hiding and release](experiment_022_hiding.csv) · [Noisy recovery](experiment_022_noisy_release.csv) · [Hardware](experiment_022_hardware.csv) · [Calibration](experiment_022_calibration.csv)
- [Repeated attempts](experiment_022_repeated.csv) · [Classical variants](experiment_022_classical.csv)

## Figures

- End-to-end timeline · [PDF](experiment_022_figures/01_timeline.pdf) · [PNG](experiment_022_figures/01_timeline.png)
- Opening paths · [PDF](experiment_022_figures/02_opening_paths.pdf) · [PNG](experiment_022_figures/02_opening_paths.png)
- Certified hiding and honest recovery · [PDF](experiment_022_figures/03_hiding_release.pdf) · [PNG](experiment_022_figures/03_hiding_release.png)
- Admission and consistency games · [PDF](experiment_022_figures/04_security_games.pdf) · [PNG](experiment_022_figures/04_security_games.png)
- Attacks and failure modes · [PDF](experiment_022_figures/05_attacks.pdf) · [PNG](experiment_022_figures/05_attacks.png)
- Noisy hardware · [PDF](experiment_022_figures/06_hardware.pdf) · [PNG](experiment_022_figures/06_hardware.png)
- Retries and resource scaling · [PDF](experiment_022_figures/07_repeated_resources.pdf) · [PNG](experiment_022_figures/07_repeated_resources.png)
- Ideal and public digest variants · [PDF](experiment_022_figures/08_classical_variants.pdf) · [PNG](experiment_022_figures/08_classical_variants.png)
