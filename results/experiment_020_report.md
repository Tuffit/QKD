# Experiment 020 — Composable multi-bit physical delayed release

**The ideal architecture releases an entire 257-bit preimage at its nominal clock.** The codeword travels on separate protected dual-rail chains. A single receiver can control every accessible output boundary jointly and keep private memory. The security certificate bounds statistical distinguishability of any pair of complete classical payloads. It also bounds the classical–quantum correlation for any classical payload distribution.

At pairwise ε=0.02 the largest certified ratio among the multi-bit rows is **0.619925**, using 8 bits, 128 cells and Repeat ×5. For 257 bits the maximum is **0.595372**, using 128 cells and Repeat ×5. These ratios divide the active-certified physical interval by the first **complete-payload** 95% clock. A ratio by itself omits preparation cost and robustness.

## Security scope and composition

The conditional physical preparation is a product, although the code bits are generally correlated. Both encoded rails occupy the same odd parity sector, and the complement of the changed input cell has the same initial state. A hybrid changes only the differing physical symbols. The other entire chains can be viewed as part of that changed chain’s enlarged boundary. This retains every requirement of the single-chain creator proof because the protected interior has no shortcuts via the other devices. Joint boundary operations and coherent adaptive memory remain allowed.

The ideal active distance is bounded by min(1, H δ), where H is the maximum Hamming distance of the chosen code and δ is the Experiment 018 single-chain distance bound. Replacing H with chain count gives the requested conservative certificate. At pairwise ε=0.02 an equal-prior pair can be guessed with probability at most 0.51, an advantage of 0.01. The cq proof uses convexity over pairs and a separate expected-Hamming bound. It applies to any classical input prior and excludes unmodeled secret-dependent public information. [Composition theorem and proof](experiment_020_theorem.md) · [Experiment 017](experiment_017_theorem.md) · [Experiment 018](experiment_018_analytic_derivation.md)

The passive ideal output states commute. A pair differs when any differing position is detected, so its exact distance is 1−(1−p)^h. For the uniform uncoded payload, the cq distance is exactly 1−(1−p/2)^k. Small joint Fock reductions independently check both expressions and a finite set of joint active probes lies below the analytic upper. The theorem supplies the guarantee for every allowed strategy and all continuous times. Finite tests alone do not.

## Ideal whole-payload recovery

With an uncoded transfer, exact recovery declares failure if any bit erases. Its success is p^k. Filling missing bits by fair guesses gives [(1+p)/2]^k for a uniform payload and is tracked separately. The exact transfer probability is verified independently by tridiagonal diagonalization for each length, at fixed maximum full Fock link norm gmax. Selected small systems check parity, the full link norm, and signed joint reductions independently. Time τ is gmax t/ℏ. [PST reference](https://arxiv.org/abs/quant-ph/0309131)

| Target exact recovery for 257 bits | Required single-chain transfer | First ideal clock, L=64 | Symmetric tolerance |
|---:|---:|---:|---:|
| 95% | 0.9998004351 | 100.417 | 0.113913 |
| 99% | 0.9999608944 | 100.481 | 0.0504235 |
| 99.9% | 0.999996107 | 100.515 | 0.0159093 |
| 99.99% | 0.9999996109 | 100.526 | 0.00502984 |

The first ideal window extends one tolerance interval before and after the nominal perfect transfer. The operational receiver captures or measures its outputs at the frozen clock, then decodes the declared ternary outputs. There is no release message from Alice. The locally even output-to-vacuum swap on a small Fock system preserves the state captured into isolated memory. The modeled propagation time excludes capture, measurement and classical processing latency.

| 257-bit architecture at L=64 | Chains / code diameter | Complex modes | Certified time | Complete 95% ratio | Guaranteed erasures per block |
|---|---:|---:|---:|---:|---:|
| Uncoded | 257 / 257 | 32,896 | 54.473 | 0.542467 | 0 |
| Repeat ×2 | 514 / 514 | 65,792 | 53.8769 | 0.5411 | 1 |
| Repeat ×3 | 771 / 771 | 98,688 | 53.5313 | 0.543175 | 2 |
| Repeat ×5 | 1285 / 1285 | 164,480 | 53.099 | 0.547875 | 4 |
| Parity blocks | 290 / 258 | 37,120 | 54.4696 | 0.545426 | 1 |
| Extended Hamming | 517 / 516 | 66,176 | 53.8736 | 0.546906 | 3 |

The resource tables count two complex modes per cell, four Majoranas per cell and one independent preparation per encoded chain. Bob can use n two-mode readouts in sequence after simultaneous capture, or one parallel measurement round with n stations. Capture can require 2n additional private modes. All declared decoders cost linear time in the number of fixed-size blocks. The Hamming search has a larger fixed per-block constant. No timing conversion to a physical device is assumed.

| At L=64 | Encoding | Chains | Complex modes | Majoranas | Certified time at ε=.02 | Certified time at ε=10⁻⁶ |
|---:|---|---:|---:|---:|---:|---:|
| 128 | Uncoded | 128 | 16,384 | 32,768 | 55.079 | 47.0669 |
| 128 | Extended Hamming | 256 | 32,768 | 65,536 | 54.4763 | 46.5519 |
| 256 | Uncoded | 256 | 32,768 | 65,536 | 54.4763 | 46.5519 |
| 256 | Extended Hamming | 512 | 65,536 | 131,072 | 53.8803 | 46.0425 |
| 257 | Uncoded | 257 | 32,896 | 65,792 | 54.473 | 46.549 |
| 257 | Extended Hamming | 517 | 66,176 | 132,352 | 53.8736 | 46.0369 |

## Error correction, shared disorder and failure accounting

Uncoded transfer and repeat factors 2, 3 and 5 use unique majority over conclusive observations, with ties declared failures. A parity block protects up to eight bits with one parity symbol, including a shorter final block. The extended [8,4,4] Hamming code is implemented as affine evaluation, shortened at the final block. Block decoding accepts a unique candidate within 2e+s<dmin. In particular, some patterns outside this guaranteed radius could have full surviving rank, but this decoder declares failure on those patterns. Codeword enumeration and independent GF(2) ranks verify the parameters and guaranteed erasures. [Extended Hamming reference](https://errorcorrectionzoo.org/c/extended_hamming)

Exact conditional probabilities follow from enumerating each block’s ternary observations. A returned wrong payload is an undetected error. The tables preserve that outcome separately from declared failure. The block union lower bound uses known marginal block failures; the symbol union bound uses only the marginal wrong-or-erased probability and remains valid even if dependence within blocks is unknown. For shared hardware one evaluates the whole payload conditionally on each draw and then averages. For independent identically distributed hardware faults one can average each channel first. Similar single-bit averages do not resolve this distinction.

| Frozen readout at L=64 and 257 bits | Uncoded | Parity blocks | Extended Hamming |
|---|---:|---:|---:|
| Shared 1% link disorder | 0.162583 | 0.905394 | 0.999933 |
| Independent 1% link disorder | 0.103159 | 0.917776 | 0.999974 |
| Shared 5% link disorder | 4.63712e-16 | 1.0404e-06 | 0.086553 |
| Shared 1% clock offset | 0.591294 | 0.972692 | 0.999987 |
| Independent 1% clock offset | 0.426058 | 0.987604 | 0.999999 |
| Independent 0.1% detector flip | 0.773269 | 0.748155 | 0.998207 |
| Shared 1% detector inversion | 0.99 | 0.99 | 0.99 |

Across the declared shared 1% link draws, frozen success is 0.162583 uncoded and 0.999933 with Hamming. Rescheduling the uncoded reader to the best common grid clock raises it to 0.47351. Under a bounded shared 1% clock offset, uncoded success is 0.591294. These are conditional-channel calculations aggregated over 24 held-out draws per stochastic condition and bounded models for explicitly specified faults. They are not worst-case hardware guarantees. The shared detector inversion causes an undetected error with probability 0.01 for the uncoded and Hamming 257-bit examples. The parity architecture declares failure on that event.

Full link, onsite, bounded timing and calibration envelopes are documented in the numerical metadata and channel tables. Static recapping preserves the physical maximum link limit. Rail-label recalibration leaves the measured symmetric channels unchanged at the selected error levels. Rescheduling is reported separately, including an oracle for known static draws and a public common grid choice. Loss and dephasing are honest-only models. The dephasing calculation uses the single-particle density on eight cells. It supplies no active bound with an accessible environment. No calibration assumes hidden dynamic fault flags are available to the decoder.

## Isolation budget and candidate architectures

With 257 uncoded chains at L=64, the nominal active certificate is 54.473. A per-chain shortcut norm of 10⁻⁵ times gmax reduces its device-wide corrected time to 3.89105 even though nominal recovery remains 0.9999984927. Retaining half the ideal time requires at most 1.42862e-06 gmax per chain under the global correction, or 8.35904e-11 gmax when ε=10⁻⁶. The proof also supplies a diameter-based correction for chain-local parasitic terms. Inter-chain parasitics require the full device norm. This is a strength requirement on the modeled perturbation, independent of its sign or late-time performance.

The low-cost candidate is uncoded L=64 with 32,896 modes. It fits an ideal physical admission baseline and is sensitive to timing and loss. The reliability candidate uses shortened extended Hamming at L=64 with 66,176 modes and 517 preparations. It improves the frozen erasure-heavy readout at moderate disorder. Common whole-device inversions remain a concern, so a detection-first application can use the parity comparison as a control. Candidate selection is based on explicit tradeoffs. The Pareto sets compare at fixed privacy and recovery targets, keeping certified duration, ratio, clock tolerance, stressed and held-out recovery, modes, decoder work and allowed parasitic strength as separate objectives.

## Preimage interface and next step

The executable accepts a binary payload including a leading message bit followed by 256 randomness bits. The canonical byte encoding is a versioned domain marker, an unsigned eight-byte big-endian bit length, and MSB-first bits padded by zeros. The decoder sees ternary outcomes and returns a single payload candidate or failure. Two public illustrative 257-bit preimages round-trip at the ideal clock. The optional SHA-256 diagnostic compares canonical serialized data after reconstruction. It is absent from the privacy theorem and never changes the outcome assigned to a decode.

Experiment 021 can use the engineered quadratic transport as its physical deposit and compare the uncoded and Hamming reference configurations. Physical admission still has to authenticate the deposited preimage and link it to an independent voluntary commitment. The modeled device supplies neither that guarantee nor computational time-lock security.

## Reproduction

Run `python -m experiments.experiment_020_multibit_timelock` for the tables and figures. Supplying `--payload 0101` runs the small command-line channel-and-decoder demo instead. Run `python -m unittest discover -q` for all regressions.

[Metadata](experiment_020_metadata.json) · [Ideal timing and certificates](experiment_020_ideal.csv) · [Robustness](experiment_020_robust.csv) · [Off-graph bounds](experiment_020_parasites.csv) · [Pareto sets](experiment_020_pareto.csv) · [Preimage demonstrations](experiment_020_demo.csv)

- [Multi-bit physical architecture (PDF)](experiment_020_figures/01_architecture.pdf) · [PNG](experiment_020_figures/01_architecture.png)
- [Single-bit versus complete correctness (PDF)](experiment_020_figures/02_correctness.pdf) · [PNG](experiment_020_figures/02_correctness.png)
- [Complete-payload security scaling (PDF)](experiment_020_figures/03_security.pdf) · [PNG](experiment_020_figures/03_security.png)
- [Complete-payload hiding and release (PDF)](experiment_020_figures/04_transition.pdf) · [PNG](experiment_020_figures/04_transition.png)
- [Error-correction tradeoff (PDF)](experiment_020_figures/05_codes.pdf) · [PNG](experiment_020_figures/05_codes.png)
- [Shared versus independent disorder (PDF)](experiment_020_figures/06_disorder.pdf) · [PNG](experiment_020_figures/06_disorder.png)
- [Parasitic coupling and security degradation (PDF)](experiment_020_figures/07_parasitic.pdf) · [PNG](experiment_020_figures/07_parasitic.png)
- [Physical-resource Pareto front (PDF)](experiment_020_figures/08_pareto.pdf) · [PNG](experiment_020_figures/08_pareto.png)
