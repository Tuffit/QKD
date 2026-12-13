# Experiment 023 — Independent mathematical, numerical and adversarial audit

**Audited revision** `b05c00f4a541cbec8b2d031fd4b969307b3c65d4` of Tuffit/QKD. The evidence below is a computational and mathematical reconstruction attempt. It still requires independent expert review. It is not human peer review.

**Recommendation A for a conditional theory manuscript and C for an implemented protocol.** The protected-chain propagation and fixed-label admission arguments survive the audit within their domains. They support a two-deadline model with substantial trusted infrastructure. The public SHA-256 demonstration fails full-preimage hiding. A concrete cryptographic layer, global attempt policy and physical calibration remain open.

The main audit finding is a distinction between three events. For a passive or active receiver under the specified access limits, one can certify **some initial waiting time**. For an honest receiver the ideal device can **recover at a later clock**. For a malicious depositor the theorem bounds **acceptance together with failed recovery**. None of these says that every accepted batch will deliver a secret, or that the secret remains hidden until capture.

[Claim ledger](experiment_023_claim_ledger.csv) · [Mathematical review](experiment_023_mathematical_review.md) · [Assumptions and composition](experiment_023_assumptions_review.md) · [Counterexamples and corrections](experiment_023_counterexamples.md) · [Publication wording](experiment_023_publication_claims.md)

## Verdicts

| Subject | Verdict | Decisive point |
|---|---|---|
| 017 general locality theorem | Verified within stated assumptions | Backward propagation on nested suffixes yields the ordered simplex. Retained adaptive records and arbitrarily large finite local memory are allowed. |
| 018 quadratic creator-operator theorem | Verified within stated assumptions | Only the cut comparison creator must evolve linearly. The actual receiver can change particle number with even non-Gaussian boundary operations. |
| 020 complete-payload composition theorem | Verified within stated assumptions | The changed-symbol argument works for conditional product preparations and a common joint strategy. A separate numerical correction applies to an honest dephasing control. |
| 021 quantum cut-and-choose theorem | Verified within stated assumptions | Orthogonal fixed patterns and subnormalized response branches give a tight joint bound. The noisy extension requires uniform effect comparisons. |
| 022 ideal timed escrow construction | Verified within stated assumptions | The stated ideal games compose with trusted private fixation, protected routing, no early test oracle, a common no-disclosure interval and exact scheduling. There is no unconditional realization claim. |
| Concrete SHA-256 demonstration as a hiding protocol | Falsified | Known candidates can be separated by a public digest or a complementary receipt. The modeled honest opening paths still execute. |
| Post-quantum classical layer | Unresolved | No concrete state-preserving fixed-label implementation, hiding proof or compatible reduction for the full quantum side interface was established. |
| Physical hardware feasibility | Conditional and not independently established | The inventory and isolation allowances are model calculations. There is no calibrated physical implementation. |

These categories apply to the stated propositions. The numerical 020 release study requires corrections documented below, and the executable 022 scheduler has an edge case. Neither result changes the real-time conditional theorems. The [40-row ledger](experiment_023_claim_ledger.csv) labels proof, replay, finite searches, archive-only evidence and unsupported extrapolations separately.

## 1. How long is hiding actually certified?

Use 257 classical bits, $L=64$, maximum full link norm and $\hbar$ both one, $\omega=1/64$, $K=8$, $a=5$ and $R=3$ retained registers. The protected transport is paused until admission finishes. The hiding target is full-view pair distance 0.02, or at most 51% optimal equal-prior binary guessing. Let $H_c$ be the code diameter. Solve $2RH_c(t/64)^{63}=0.02$ for the endpoint. Solve $1-(1-P_{\rm word}(t))^R=0.95$ on the first rising branch for ideal complete recovery. The scheduled mirror is $32\pi$.

| Primary configuration | A, uncoded | B, shortened Hamming |
|---|---:|---:|
| Chains per register / diameter | 257 / 257 | 517 / 516 |
| Prepared / retained chains | 2,056 / 771 | 4,136 / 1,551 |
| Certified $T_{\rm hide}$ | 53.531287 | 52.942282 |
| First honest 95% complete recovery | 100.190018 | 97.776750 |
| Scheduled $T_{\rm release}$ | 100.530965 | 100.530965 |
| Uncertified interval to schedule | 46.999678 | 47.588683 |
| Hiding / scheduled time | 0.532486 | 0.526627 |
| Hiding / first 95% time | 0.534298 | 0.541461 |
| First 95% advance before mirror | 0.340947 | 2.754215 |

Coding improves the ideal erasure window while slightly shortening the certified prefix and roughly doubling the prepared chains. Quoting the ratio to first 95% alone changes which configuration appears preferable. The gap is a lack of guarantee. Its start does not demonstrate an attack. It is also inappropriate to promise secrecy up to the scheduled mirror when an honest receiver can already recover with high probability earlier. A voluntary opening ends the hiding game.

![Independently computed hiding intervals and capture times](experiment_023_figures/02_timing.png)

Full [ten-configuration timing and resource table](experiment_023_resource_review.csv), [clock exposure](experiment_023_clock_tails.csv), [isolation allowances](experiment_023_isolation.csv) and [resource recount across codes](experiment_023_inventory.csv) are supplied. Even preserving 90% of the original certified time under an equal global allocation allows only about $1.01\times10^{-7}$ and $5.07\times10^{-8}$ unintended norm per loaded chain for A and B. These are sufficient budgets in model units. They are not hardware measurements.

## 2. Adversarial results

**Active receiver.** The nearest-neighbor bound approaches equality at short times in an independent two-link spin construction. The dual-rail tests retain private memory and measurement histories, include number-changing parity-preserving feedback and a two-register joint output, and separately introduce a protected pairing term under 017. No in-scope violation was found. Direct access to a retained source gives distance one at preparation. The difference is the permitted physical interface. See [boundary strategies](experiment_023_strategies.csv) and [full Fock checks](experiment_023_fock.csv).

**Malicious depositor.** Place correct words in a chosen five registers and wrong valid words in the other three. Only one of 56 uniform challenges accepts. That acceptance leaves no correct retained candidate. The joint probability $1/56$ is tight, while conditional failure is one. Coherent attacks and selective refusal survive in the corresponding subnormalized analysis. Correct scheduled decoding follows from exact occupation mirroring and positivity of $F_i$, with $P_i F_i P_i=0$. A source-only audit certifies a larger subspace than the intended vacuum preparation. The exact occupation mirror still recovers the correct source pattern. Timing errors and preparation-based calibration require separate checks.

**Repeated attempts.** For 100 independent repetitions the probability of at least one accepted failure reaches $1-(55/56)^{100}=0.8350067228$. A conditionally fresh challenge and immutable new assignments permit the adaptive union bound. Authentication of session IDs alone cannot impose a durable principal-level cap. The [attempt budgets](experiment_023_attempt_budgets.csv) cover all twenty requested combinations of global targets and session counts. A single ideal central challenge with $K=132$ or 1,000 attempts with $K=142$ can meet the $2^{-128}$ ideal admission target. These values omit all other security losses. See [repeated risk](experiment_023_risk.csv) and [admission witnesses](experiment_023_admission.csv).

**Noise and coherence.** The projection dilation and the alternative weighted bound both hold. Each tested positive weight supplies a valid comparison in exact arithmetic. The [effect searches](experiment_023_effects.csv) found no violation. The joint measurement premise concerns the apparatus even when input entanglement is unrestricted. An unknown common detector flag, clock drift or disturbance during audit cannot be absorbed into an honest per-chain accuracy estimate. The [shared-fault controls](experiment_023_common_faults.csv) show failure, rejection and cancellation in different branches.

**Classical interface.** Both variants recover an honestly deposited 257-bit Hamming witness after Alice disconnects. Erasing every output makes the ideal API fail despite its private copy. The service already knows enough to implement a classical timed release on its own if granted broader authority. The physical mechanism adds a rate-limited channel and a test of a distinct deposit. There is no demonstrated reduction in the required trust. A public test on two known complete witnesses reveals which witness was committed whenever the digests differ. Removing the main hash still leaves a masked-value receipt test with its disclosed mask. A future public cryptographic design should define message hiding over the actual private witness distribution. It needs a separate quantum security argument. See [interface probes](experiment_023_interfaces.csv).

## 3. Independent numerical findings

The [comparison table](experiment_023_independent_reproduction.csv) contains **45,497 scalar comparisons**, of which **45,275** met the absolute tolerance $5\times10^{-10}$. These are correlated fields, not independent statistical trials. All **222 discrepancies** are in the 020 eight-cell dephasing study. The maximum absolute difference elsewhere was $4.89\times10^{-12}$. All internal reference checks met tolerance. The full report preserves the differences even when the diagnostic run exits successfully.

* Small Fock spaces at lengths 2–4 had dimensions 16, 64 and 256. The maximum dual-rail link norm residual was $3.34\times10^{-16}$ or smaller, the full mirror residual $1.43\times10^{-15}$ or smaller and $\|PFP\|\le4.45\times10^{-16}$. Dense one-body exponentials through 128 cells differed from the analytic transfer probability by at most $8.55\times10^{-15}$. The length-64 result uses the one-body reduction. No large full Fock space was diagonalized.
* [Direct cq calculations](experiment_023_cq.csv) include uniform and skewed priors. [Hamming enumeration](experiment_023_coding.csv) matched every one of 9,720 ternary observations and 30 codewords. Physical resource fields were checked across 15,240 ideal and noisy 020 rows covering 432 distinct code, word-size and length combinations.
* For all six 020 codes the audit reconstructed [6,600 nominal noisy recovery rows](experiment_023_channels.csv) over independent and shared draws. It also reconstructed all 12 integrated 022 noisy rows. Conditional channel mixtures are evaluated before or after decoding as dictated by the draw model. For 1% link perturbations at 64 cells and 257 bits, uncoded complete recovery is 0.103159 with independent draws and 0.162583 with a shared draw. The corresponding coded values are 0.999974 and 0.999933. For a 1% shared detector inversion the Hamming decoder is wrong without refusal on that whole branch. Ideal validation turns it into 1% declared failure across all three retained registers.
* At dephasing rate 0.001 the archived transfer is 0.993021590859 versus 0.993024110924 by independent integration. The largest payload difference is **0.0001325701** at 128 uncoded bits. The archived nonzero-start sparse grid reproduces the discrepancy. A dense exponential and a sparse grid starting at zero agree within $3.34\times10^{-15}$ over both grids. Direct differential-equation integration at the mirror agrees with dense evolution within $6.67\times10^{-16}$. The [122 grid points](experiment_023_dephasing_grid.csv) and [120 corrected recovery rows](experiment_023_dephasing_corrections.csv) supersede only those quoted values for interpretation. The archive is unchanged.
* Of 21 relative-tail flags, ten involve that dephasing issue, ten concern numerically negligible calibration slack, and one concerns a Hamming parasitic-link validated failure near $2.1\times10^{-42}$ with about 0.155% relative difference. These binary64 estimates are unsuitable for hard extreme-tail guarantees. An archived zero for a loading probability can be positive below floating-point range.
* A **software scheduling error** was reproduced. At a finite absolute origin $2^{61}$, binary64 addition of $32\pi$ rounds back to the origin. Advancing to the same timestamp returns the correct secret with zero elapsed time. The defect lies in the simulator's deadline comparison. Use separately validated elapsed ticks and reject unrepresentable schedules before relying on the software guard.

![Difference between the archived dephasing calculation and independent integration](experiment_023_figures/06_discrepancy.png)

All issues have severity, impact and publication actions in the [correction register](experiment_023_counterexamples.md). The earlier QET, SYK and fast-forwarding numerical studies are archive-only context. The [publication review](experiment_023_publication_claims.md) traces their negative controls and supplies replacement wording. The final device uses quadratic perfect state transfer. There is no computational delay, universal commitment, first-in-literature or comparative hardware advantage established here.

## 4. Reproduction and independence

Run from the repository root with the pinned Git history, archived CSV inputs and the 023 files present. The [metadata](experiment_023_metadata.json) records environment, tolerances, residuals, run time and source hashes. The interpreter used Python 3.11.0 on WSL2 with NumPy 2.1.0, SciPy 1.14.0 and Matplotlib 3.11.2. The separate protocol replay imports the original experiment dependencies.

```bash
OPENBLAS_NUM_THREADS=2 python -B -m experiments.experiment_023_independent_audit
python -B -m unittest discover -q
```

The first command writes only audit tables, metadata and figures. The written reviews and ledger are human-readable audit artifacts maintained separately. Use `--output PATH` for a separate run directory. Add `--strict-archive` to return nonzero on **any** absolute discrepancy, including the documented 020 ones. The normal run reports all mismatches and fails on discrepancies outside that identified family, reference-check failures or pinned input changes. It checks 124 archived source and input blobs allowing checkout line-ending conversion.

* [Reference calculations](../experiments/experiment_023_reference.py) use occupation-basis exterior multiplication, dense exponentials, direct integration, projected code images, independent parity equations, positive event sums and combinatorial coefficients. [Adversarial probes](../experiments/experiment_023_probes.py) build their own operators, tensor reductions, projectors and effects.
* [Archived interface comparisons](../experiments/experiment_023_interfaces.py) isolate original imports for decoder/API tests and the disputed grid replay. Original code is a comparison target. [Driver](../experiments/experiment_023_independent_audit.py) and [figures](../experiments/experiment_023_figures.py) use archive tables for comparison and prescribed parameter grids. Recalculating a closed formula checks arithmetic. Its mathematical justification comes separately from the derivation.
* Independent numerical RNG seeds are 23023 and 81023. Only paired archived disorder inputs reuse SeedSequence values [2001 through 2024, 20020]. Opaque credentials from the archived API vary and are never recorded or used as numerical evidence. The run used binary64, complex128, exact integer combinations, fractions and 80/100-digit decimal work for repeated-attempt probabilities.
* The recorded numerical run took 28.64 seconds. The archived regression suite separately passed **154 tests** in 28.454 seconds on the initial run and again in 37.835 seconds after the expanded audit. These tests establish compatibility only. Four of nine noisy witness searches and both boundary optimizations reached their stopping limits without convergence. Their values are lower witnesses. No exhaustive strategy, hardware or cryptographic search was completed.
* Initial audit development runs encountered a missing counter import, an incorrect interpretation of 018 per-chain fields and a WSL Git LFS working-tree filter error. The reference implementation and provenance check were corrected. The expanded comparison then failed on the genuine 020 discrepancies. These were retained, independently diagnosed and reported. No archived code, proof or result was repaired to make the comparison pass.

## Figures

| Evidence | Vector | Raster |
|---|---|---|
| Independent transfer, archived endpoints and admission spectra | [PDF](experiment_023_figures/01_reconstruction.pdf) | [PNG](experiment_023_figures/01_reconstruction.png) |
| Certified prefix and scheduled release | [PDF](experiment_023_figures/02_timing.pdf) | [PNG](experiment_023_figures/02_timing.png) |
| Independent repeated risk, archive and union bound | [PDF](experiment_023_figures/03_repetitions.pdf) | [PNG](experiment_023_figures/03_repetitions.png) |
| Physical preparation and isolation | [PDF](experiment_023_figures/04_isolation.pdf) | [PNG](experiment_023_figures/04_isolation.png) |
| Dependencies of each conditional guarantee | [PDF](experiment_023_figures/05_dependencies.pdf) | [PNG](experiment_023_figures/05_dependencies.png) |
| Numerical discrepancy in 020 | [PDF](experiment_023_figures/06_discrepancy.pdf) | [PNG](experiment_023_figures/06_discrepancy.png) |

## Publication decision

**A. Ready to prepare a conditional theoretical manuscript.** Include the numerical corrections, explicit two-deadline game, joint failure event, trust comparison and enforcement assumptions. The main mathematical arguments require expert scrutiny before publication.

**C. Requires additional cryptographic protocol development.** A real service would also need a correct scheduler, empirically justified physical budgets and enforceable attempt limits. If the intended goal requires secrecy from the trusted plaintext service itself or through the entire gap, the current model cannot deliver it.
