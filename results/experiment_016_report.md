# Experiment 016 — Adversarial early decoding and fast-forwarding

Both encodings are already perfectly distinguishable with full access at preparation, to numerical precision. At seed 7, adding one appropriate Majorana to the four-Majorana pad defeats the 51% hiding target under both protocols. Some restricted interventions also exceed the passive bound before the certified endpoint for SYK. The measured waiting time depends on custody, the allowed operations and the decoder.

## Passive replay and separate protocol profiles

The original Experiment 009 gives lock ratios of **0.419355** for quadratic dynamics and **0.215677** for SYK. The certified passive prefix ratios are 0.405376 and 0.206091. The 009 profile uses opposite b01 rotations at ±π/4, η=1 and 100,000 preparations. The 015B pad-only profile uses the q0123/b03 matched-support encoding, η=0.9 and 1,000 preparations. Both have 16 Majoranas, identical left and right disorder, μ=0.08719280810474439 and an even pad on indices 12–15. They preserve the original preparation and readout. Fixed-link RMS scales the quadratic intraside terms to the SYK RMS on each seed and preserves all eight paired inter-side coefficients and both initial kets.

| Profile | Scale | Dynamics | Sampled lock | Continuous passive lock | Frozen window | Sampled ratio |
|---|---|---|---:|---:|---|---:|
| 009 encoding · 100,000 preparations | native | quadratic | 3.575 | 3.45583 | 8.525–10.5 | 0.419355 |
| 009 encoding · 100,000 preparations | native | SYK | 0.290625 | 0.277708 | 1.3475–4.66 | 0.215677 |
| 009 encoding · 100,000 preparations | fixed_link_rms | quadratic | 1.885 | 1.82217 | 6.3–18 | 0.299206 |
| 009 encoding · 100,000 preparations | fixed_link_rms | SYK | 0.290625 | 0.277708 | 1.3475–4.66 | 0.215677 |
| 015 pad · 1,000 preparations | native | quadratic | 3.4 | 3.24889 | 14.15–24.5 | 0.240283 |
| 015 pad · 1,000 preparations | native | SYK | 0.575 | 0.562222 | 3.85–23.5 | 0.149351 |
| 015 pad · 1,000 preparations | fixed_link_rms | quadratic | 1.95 | 1.86333 | 10.35–11.55 | 0.188406 |
| 015 pad · 1,000 preparations | fixed_link_rms | SYK | 0.575 | 0.562222 | 3.85–23.5 | 0.149351 |

The archived autonomous two-rail protocol is a separate replay at 1,000 preparations. Its worst-bit, worst-time IID-key correctness is shown below. The other access tests use the pad-only protocols.

| Two-rail dynamics | Archived release window | Reproduced minimum |
|---|---|---:|
| SYK | 4.475–5.575 | 0.952299804 |
| quadratic | 14.25–14.75 | 0.960133759 |
| decoupled | 4.475–5.575 | 0.500000000 |

The twenty held-out disorders from 015B were rerun under both scales. Continuous passive certificates cover seed 7. A sampled window requires at least 95% frozen readout for at least 0.5 time units after the initial sampled prefix with optimal collective passive success bounded by 51%. The exact one-copy optimum is Helstrom on the given even algebra. The budget count is achievable, and the upper bound is the tighter of the telescoping trace distance and the fidelity bound.

| Fixed-link RMS pairs | Mean quadratic minus SYK lock ratio | 95% paired bootstrap interval | Pairs |
|---|---:|---|---:|
| 009 encoding · 100,000 preparations | 0.146308 | [0.107791, 0.178635] | 20 |
| 015 pad · 1,000 preparations | 0.0735928 | [0.0473782, 0.0993712] | 20 |

## Models C and D — Expanded and full access

The preparation scan exhausts every single and double addition at seed 7, then follows the encoder-first, right-only and right-plus-encoder paths. The data include an early snapshot and preparation budgets of 1, 10, 100 and each nominal budget. At nominal budgets a feasible lower bound above 51% establishes a bypass. The results apply to the stated even algebra. In particular, access to one more Majorana grants all even observables of the enlarged region.

| Profile | Full one-copy optimum at preparation | Smallest tested addition and accessible indices | Achievable success at nominal budget |
|---|---:|---|---:|
| 009 encoding · 100,000 preparations | 1 | +1, indices 0 12 13 14 15 | 1 |
| 015 pad · 1,000 preparations | 1 | +1, indices 1 12 13 14 15 | 0.99833 |

For global pure states the equal-prior optimum on m copies is (1 + √(1 − |⟨ψ₀|ψ₁⟩|^(2m)))/2. The two hypotheses occupy the same parity sector. The Helstrom effect acts in their span and remains implementable in principle by a parity-preserving basis change. Its existence needs no evolution or knowledge of the actual bit. Its hardware synthesis cost is a separate resource. The overlap, and hence the optimum, is invariant under common unitary evolution.

## Models A and B — Passive snapshots and active local policies

Model A gives a single snapshot or independent snapshots at the same time. Model B acts only in the pad. The single intervention measures a native pad bilinear at the midpoint. The adaptive sequence measures at one-third, uses the outcome to choose a second bilinear at two-thirds, then uses both records with the final pad. A coherent probe writes parity into a neutral qubit without measuring it until final readout. Continuous local controls add a pad bilinear of norm 0.1 J or 1 J throughout the drift.

A final conditional binary effect scores each record and pad state. The budget decision uses the best tested binary grouping of those classical outcomes and an IID likelihood count. The coherent probe retains one qubit per preparation and the projective policies use one or two record bits. Disturbance is average full-register fidelity loss relative to the unperturbed pure state after discarding records and ancillas. The projective and coherent interventions are instantaneous in the numerical drift. The elapsed model charges 0.02 per projective intervention and π/2 at 10 J plus 0.02 for the coherent probe. Final readout overhead is unspecified.

| Profile | Scale | Dynamics | Best finite strategy before passive endpoint | Guessing | Modeled elapsed | Disturbance |
|---|---|---|---|---:|---:|---:|
| 009 encoding · 100,000 preparations | native | quadratic | coherent parity probe | 0.505082 | 3.28733 | 0.5 |
| 009 encoding · 100,000 preparations | native | SYK | single projective | 0.537884 | 0.269937 | 0.5 |
| 009 encoding · 100,000 preparations | fixed_link_rms | quadratic | bounded local 0.1 J | 0.504758 | 1.78572 | 0.0308074 |
| 009 encoding · 100,000 preparations | fixed_link_rms | SYK | single projective | 0.537884 | 0.269937 | 0.5 |
| 015 pad · 1,000 preparations | native | quadratic | bounded local 0.1 J | 0.506205 | 3.18391 | 0.0956155 |
| 015 pad · 1,000 preparations | native | SYK | bounded local 1 J | 0.511997 | 0.550978 | 0.27391 |
| 015 pad · 1,000 preparations | fixed_link_rms | quadratic | bounded local 0.1 J | 0.506383 | 1.82607 | 0.032225 |
| 015 pad · 1,000 preparations | fixed_link_rms | SYK | bounded local 1 J | 0.511997 | 0.550978 | 0.27391 |

The causal tester on 8 Majoranas has one accessible mode, one intervention at the midpoint, unrestricted intermediate quantum memory and one final decision. Its parity relaxation gives an upper bound for parity-preserving testers in that slot. The positive tester obeys normalization Θ = I(final) ⊗ S, with Tr(returned) S = I(initial). Some solver runs flagged possible inaccuracy. Explicit eigenvalue shifts repair the dual witness. The largest repair was 1.00021e-07; the largest gap against the solver’s primal estimate was 1.01944e-08. These floating-point enclosures apply to that causal interface. [Quantum strategy discrimination](https://arxiv.org/abs/1008.4636)

A separate conservative Duhamel bound removes all terms crossing the pad boundary. For N copies its trace-distance upper bound is min(1, N [D(pad at preparation) + 2t × sum of absolute crossing coefficients]). Including finite local controls leaves the comparison drift on the inaccessible side. The bound is trivial at 2208 of 2208 nonzero tabulated strategy clocks. A negative finite-family result therefore gives no general active-security guarantee.

## Direct effects and Hamiltonian shortcuts

The release effect pulled back to an earlier time is U(T−t)† F U(T−t). Its probability, and the frozen count success, agree with the actual late measurement. Its nonidentity weights distinguish words touching the pad from words wholly in the pad. The tested truncations keep degrees through 2, 4 or 6, or retain 4, 16 or 64 leading words. An affine spectral rescaling enforces 0 ≤ F ≤ I. Projection onto the pad is a conditional expectation. The data give the frozen count and the separately calibrated count for all approximations.

| Seed-7 matched profile | Family | Best native global word | Global pullback, frozen | Pad projection, refit |
|---|---|---:|---:|---:|
| 009 encoding · 100,000 preparations | quadratic | 1 | 0.950843 | 0.5 |
| 009 encoding · 100,000 preparations | SYK | 1 | 0.951678 | 0.5 |
| 015 pad · 1,000 preparations | quadratic | 1 | 0.951588 | 0.5 |
| 015 pad · 1,000 preparations | SYK | 1 | 0.953775 | 0.5 |

The preparation-time word transfer needed no re-selection or count threshold refit.

| Profile | Fixed seed-7 bilinear (Majorana indices) | Held-out mean at nominal budget | Seeds above 51% |
|---|---|---:|---:|
| 009 encoding · 100,000 preparations | 0 9 | 1.000000000 | 20/20 |
| 015 pad · 1,000 preparations | 1 9 | 0.999999986 | 20/20 |

One native single-word parity readout suffices for the word strategy. In the waiting-cost figure the receiver has a neutral ancilla and a 10 J controlled-word readout primitive. A π/2 pulse plus 0.02 measurement overhead costs 0.1771 time units per lane. The optimized two-word family searches anticommuting pairs among sixteen large-contrast candidates. Its chosen effect uses one even word rotation and a parity measurement. An arbitrary truncated or pulled-back matrix still requires a physical circuit.

The Bob-only QET-style measurement uses a pad bilinear outcome, a sign-controlled local rotation and a final pad observable. Thirteen angles were tested under the same access. Its snapshot success obeys the same Helstrom bound by data processing. Supplying an external Alice message or permitting a joint interaction-energy readout would change the access model.

Quadratic evolution rotates the normalized Majoranas by exp(tK) with a real skew generator K. The grade-d evolution describes minors of this rotation via its exterior power. Adjacent Givens elimination compiles it into at most n(n−1)/2 even pulses, validated directly on the many-body space up to global phase. The circuit requires a chain on the ordered Majoranas over the whole register. The depth schedule overlaps only disjoint JW modes. Dense classical preprocessing costs O(n³) arithmetic at fixed precision. Many-body validation uses exponential space. [Fermionic linear optics and Givens rotations](https://www.nature.com/articles/s41534-025-01015-y)

The quadratic gate-count bound is independent of target time. For G pulses, rounding angles at spacing π/2^b with b ≥ ceiling(log₂(πG/ε)) bounds accumulated unitary error by ε given sufficiently precise input phases. Much larger target times require more precision in the frequencies and phases. The data test 8, 12 and 16 Majoranas, three predefined seeds, times through 16 and error targets of 0.01 and 0.0001. Pulses cost angle divided by strength plus 0.01 per layer, at strengths of 0.1 J, 1 J and 10 J. This model assumes that the natural drift can be suppressed or refocused during circuit execution. Gating independent replicas in parallel uses a full lane per preparation. With one lane, the elapsed circuit cost grows linearly with the preparation count. Gate totals are reported separately.

SYK exact diagonalization benchmarks the small register. The Lie and symmetric product formulas act on the unknown state using the calibrated Hamiltonian. Lie has the stated commutator-sum operator error bound. Reproducing the detector probability can be much easier than accurate state simulation. The serial SYK pulse model allows native even rotations on arbitrary listed supports up to quartic at 10 J, with 0.01 per pulse. It assigns no routing or decomposition overhead. Classical propagation of the two reference hypotheses calibrates the detector and does not obtain the unknown bit.

| Fixed-link RMS | Quadratic natural wait | Compiled pulse time at 10 J | Gates / depth | SYK natural wait | Best tested product-formula success | Fastest qualifying SYK pulse time |
|---|---:|---:|---|---:|---:|---:|
| 009 encoding · 100,000 preparations | 6.3 | 5.35312 | 120 / 41 | 1.3475 | 0.989061 | 1.18241 |
| 015 pad · 1,000 preparations | 10.35 | 4.99053 | 120 / 41 | 3.85 | 0.962145 | 7.06973 |

## Model E and scientific decision

Globally replacing H by sH reproduces the release effect at T/s. It requires an additional centered generator norm (s−1) times half the spectral width. Both fixed speed multipliers and caps of 0.1 J and 1 J were tested. These operations require global Hamiltonian control and differ physically from the intra-pad perturbations of the same stated strength.

Under the faster tested pulse hardware the quadratic dynamics can be accelerated. The fastest qualifying SYK product formula beats the nominal 009 wait in the idealized serial clock and takes longer for the 015 pad. Both comparisons exclude final readout. With enlarged or full access, a direct calibrated word measurement bypasses natural dynamics in both Hamiltonian families. The measured circuit costs distinguish particular simulation strategies. They establish no empirical hardness advantage for SYK as a decoder.

Protected custody restricts the receiver to algebra elements and dynamical controls that may initially expose little of the deposit. Passive bounds certify that particular restriction. The active results show what can change when the receiver can disturb the device. The small causal bound, finite active trials, sampled small-system scaling and pulse assumptions do not establish a lower bound on general adversarial resources. The construction is a physical delayed-release mechanism. Computational time-lock security remains unsupported.

## Reproducibility

Run `python -m experiments.experiment_016_adversarial_release` to regenerate the tables and figures with NumPy, SciPy, Matplotlib and CVXPY with Clarabel. Run `python -m unittest discover -q` for the new tests and previous regressions. In the held-out active comparisons the reference clocks are the sampled lock endpoints; the bootstrap spread is across disorder, separate from deterministic passive certificates.

[Metadata](experiment_016_metadata.json) · [Access](experiment_016_access.csv) · [Active](experiment_016_active.csv) · [Causal tester](experiment_016_process.csv) · [Gate sequence](experiment_016_gates.csv) · [Held-out statistics](experiment_016_robustness.csv) · [Native-word robustness](experiment_016_native_words.csv) · [Collaborator summary](experiment_016_collaborator_summary.md)

- [Guessing versus access (PDF)](experiment_016_access.pdf) · [PNG](experiment_016_access.png)
- [Passive and active readout (PDF)](experiment_016_active.pdf) · [PNG](experiment_016_active.png)
- [Release effect support and degree (PDF)](experiment_016_effect_support.pdf) · [PNG](experiment_016_effect_support.png)
- [Approximate decoder accuracy (PDF)](experiment_016_approximation.pdf) · [PNG](experiment_016_approximation.png)
- [Quadratic circuit cost (PDF)](experiment_016_flo_cost.pdf) · [PNG](experiment_016_flo_cost.png)
- [SYK simulation shortcuts (PDF)](experiment_016_syk_shortcuts.pdf) · [PNG](experiment_016_syk_shortcuts.png)
- [Waiting versus recovery cost (PDF)](experiment_016_waiting_cost.pdf) · [PNG](experiment_016_waiting_cost.png)
- [Held-out robustness and scaling (PDF)](experiment_016_robustness.pdf) · [PNG](experiment_016_robustness.png)
