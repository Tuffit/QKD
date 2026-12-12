# Experiment 010 — Timed QET commitment and autonomous escrow

This experiment tests whether two opening paths recover the same bit and whether the voluntary path authenticates the value released by the autonomous path. The probability threshold is 51% early guessing and at least 95% late guessing across a sampled window of width 0.5 or more in dimensionless time. Hiding statements concern a declared physical access algebra and the full public mask. The verification threshold is 95% honest acceptance in the one-shot message test.

## Encodings

- **Direct mask.** Alice turns the sign of a local projective measurement into a bit m and publishes c = s XOR m at preparation. To open voluntarily she reveals m. Bob decodes s and tests the message with a QET-conditioned energy measurement. If no message arrives, Bob waits and uses a fixed calibrated outcome measurement to recover m and thus s.
- **Two rails.** Alice also draws an independent uniform pad r and prepares a separate autonomous release register carrying r. She publishes c = s XOR m XOR r. Voluntary opening reveals both m and r. Forced opening reads both registers. Bob has restricted-right access to the pad rail. The preparation, mask, clocks, Hamiltonians, gates and readout hypotheses are fixed by the stated model. The voluntary energy measurement can consume the QET rail. The experiments compare alternative executions on the same encoded hypotheses.

There is no post-preparation message in either forced path. In both encodings the honest messages recover s exactly on the classical path. The autonomous probabilities measure recovery of that same s, including decoder errors. Nominal forcing assumes custody that preserves the prepared input, prevents later Alice interventions and fixes the Hamiltonian until readout. The adversarial rows relax the restriction on Alice’s local interventions. A failed destructive energy check has no implicit fallback on the consumed register.

## Outcome prediction, no-signalling and access

With 12 Majoranas total and the checked-in tutorial parameters (seed 7, η = 0, μ = 0.3), full-right outcome guessing is **98.6012%** for the quartic measurement. The checked-in tutorial uses eight Majoranas per side. The separate 12-per-side snapshot and the checked-in geometry are included to make the size ambiguity explicit. The external demo configuration that produced roughly 95.4% was unavailable, so these are documented reference runs.

The reported outcome probabilities use the actual Born priors. The snapshots also report equalized priors and prior-only guessing. An outcome can be predictable from correlations while the nonselective measurement leaves the remote reduced state unchanged at preparation. For a fixed public c in the direct mask, the outcome and secret are in one-to-one correspondence. Without c, averaging over outcomes gives the same state for both secrets. [Watrous, The Theory of Quantum Information](https://johnwatrous.com/wp-content/uploads/TQI.pdf#page=132)

| Setting | Total Majoranas | Weighted outcome guessing with full-right access | Equalized priors | Prior only |
|---|---:|---:|---:|---:|
| Tutorial parameters | 12 | 0.986012 | 0.985986 | 0.508045 |
| Tutorial parameters | 16 | 0.951804 | 0.951503 | 0.524616 |
| Tutorial parameters | 24 | 0.891919 | 0.891859 | 0.507834 |

The access labels are I for restricted right, II for full right, and energy support for the actual support of the shifted Bob Hamiltonian. The energy-support view includes left modes when the meter uses pairing terms. If this meter exposes extra modes to Bob before opening, the energy-support leakage is the applicable calculation. A genuinely gated meter requires a trusted access restriction.

## Forced decoding and early leakage

The single-copy curves are optimal for passive snapshots under the even fermionic algebra. The two-rail trace distance equals the product of the outcome and pad trace distances. Independent copies encode the same secret with fresh masks and pad bits. At larger budgets, independent measurements give achievable success and additive and fidelity inequalities give upper bounds. The two-rail fidelity bound grants Bob the outcome for free, leaving pad discrimination. These upper bounds have sampled passive scope. Interventions are evaluated separately as achievable early guesses.

18 of 216 configurations in the window table meet the sampled thresholds using one frozen forced decoder. The following rows show the nominal full-right comparisons. Both late measurement policies and the first time-calibrated decoding window are retained in the CSV.

| QET rail | Encoding | Preparations | Early bound at preparation | First sampled lock end | First fixed decoding window | Peak frozen success |
|---|---|---:|---:|---:|---|---:|
| six_per_side_quartic | direct_mask | 1 | 0.986012 | — | — | 0.986012 |
| six_per_side_quartic | direct_mask | 1000 | 1.000000 | — | — | 1.000000 |
| six_per_side_quartic | two_rail | 1 | 0.500000 | 2.575 | — | 0.563093 |
| six_per_side_quartic | two_rail | 1000 | 0.500000 | 0.575 | 4.7–5.8 | 0.985294 |
| six_per_side_balanced | direct_mask | 1 | 0.984415 | — | — | 0.984415 |
| six_per_side_balanced | direct_mask | 1000 | 1.000000 | — | — | 1.000000 |
| six_per_side_balanced | two_rail | 1 | 0.500000 | 3.4 | — | 0.574663 |
| six_per_side_balanced | two_rail | 1000 | 0.500000 | 0.575 | 4.35–6.25 | 0.986575 |
| eight_per_side_qet_reference | direct_mask | 1 | 0.690909 | — | — | 0.698603 |
| eight_per_side_qet_reference | direct_mask | 1000 | 1.000000 | — | — | 1.000000 |
| eight_per_side_qet_reference | two_rail | 1 | 0.500000 | 4.275 | — | 0.535078 |
| eight_per_side_qet_reference | two_rail | 1000 | 0.500000 | 0.575 | 10.75–12 | 0.961329 |

The two-rail model with the energy meter in Bob’s access hides through 0.575 and reaches 95.2300% or better on the sampled window 4.475–5.575 with 1,000 preparations. At the last sampled time in the hidden prefix, the strongest tested early intervention achieves 50.5587%.
With the same access and budget, the quadratic control hides through 3.4 and decodes from 14.25 through 14.75.

The quadratic controls evolve the same initial branch states at the same coupling per paired link and with identical readout access. Replacing quartic interactions changes the bandwidth and propagation. Decoupling is a negative control. The outcome correlations already present at preparation also remain present under local decoupled evolution on the full right. The simulation therefore measures information transport and pre-existing correlations separately from scrambling.

## What the voluntary test actually verifies

At preparation the blind π/8 rotation in the 12-total model has mean work -0.0898695 J. The repository QET reference has mean feedback work 2.80869e-05 J. For each announced bit, the energy tester uses the randomized likelihood rule on the measured spectrum, comparing genuine and opposite branch preparations under the same announced operation. The 12-total quartic energy distributions are disjoint at preparation even with zero rotation. A common accessible rotation preserves the conditional-state trace distance.

For the 12-total model at preparation, the largest tested single-copy binding violation was 0 using early measure adaptive announcement. Each row starts with a fixed published mask and the same commitment-stage policy for both possible declarations. Abort counts as failure. Counterfactual forced support is evaluated on a separate branch without the voluntary energy measurement. It is therefore a diagnostic of the two alternative executions and does not represent their joint success probability.
At voluntary time 4, the policy stationary defer measurement always announce achieves voluntary acceptance 94.2779% for one secret and 97.1099% for the other. That gives a same-strategy violation of 0.913878. Binding at one clock does not establish binding throughout voluntary access.

The two-rail design exposes an exact substitution attack when Bob checks only the genuine QET message. Alice can keep m unchanged and flip the declared pad. The two declarations then pass the same energy check and give opposite classical secrets. The forced decoder still reads the originally prepared pad. With 95% honest acceptance on both declarations, the QET-only test has a same-strategy violation of 0.90. A passive verification that also measures the pad rail can lower false acceptance by at most its trace distance at the same preparation budget. At preparation that distance is zero in this model. An external commitment or trusted authentication must bind the voluntary transcript to the actual stored value if voluntary acceptance is to authenticate the escrowed secret. [Mayers, Unconditionally Secure Quantum Bit Commitment Is Impossible](https://arxiv.org/abs/quant-ph/9605044)

## Reproduction

Run `python -m experiments.experiment_010_hybrid_escrow` from the repository root. The classical masks, fixed calibration choices and restrictions apply to the same bit in both paths. The experiment does not assume that coupling or wait time is a cryptographic resource bound.
