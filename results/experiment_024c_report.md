# Experiment 024C | Independent mathematical and computational audit

**Decision.** The fixed-source proof, the physical reduction, the conditional hybrid bound, the ideal decision-game simulations and the fixed-size short-time exponent are ready for external human review. The hiding-duration guarantees survive independently of the game simulations. The proposed tighter two-sided duration intervals remain **UNRESOLVED** here. The original primal SDP iterates are also unavailable. Send the [standalone review packet](experiment_024c_human_review_packet.md) with these limitations.

This review concerns a pair of honestly prepared occupation inputs. The distance $D$ is one half the trace norm of the difference of complete lab outputs. With equal priors the optimal success probability is $(1+D)/2$. The threshold $D\le 1/50$ therefore means success at most 0.51 in this game. For a time guarantee take the supremum over the allowed common rules, including retention of earlier decisions. Conditioning requires a common classical transcript and schedule. The analysis supplies no guarantee for arbitrary deposits, exposed interiors, additional side channels or the full escrow protocol.

## Decision gate and implications for a paper

Here VERIFIED means a derivation under the stated model or a checked mathematical inequality. CONDITIONALLY VERIFIED identifies a further specification needed to use it. NUMERICALLY REPRODUCED records finite evidence. UNRESOLVED indicates an open check in this audit. REFUTED requires a contradiction or counterexample to the particular statement named.

| Claim | Classification | Reason and consequence |
|---|---|---|
| 1. [A. Fixed-source lemma](experiment_024c_fixed_source_lemma.md) | VERIFIED | Centering removes the first-order return. Unitarity controls the positive remainder after tracing out the source. State the fixed tensor embedding and the common output channel explicitly. |
| A with a bare isometry compared to the original exterior | REFUTED | An exterior flip with zero generator gives distance one. Remove this generalization. |
| 2. [B. One dual rail](experiment_024c_physical_certificate.md) for finite interventions | VERIFIED | Two orthogonal source changes give a squared column bound of $2E_L^2$ after integration. Comparing two inputs costs $4E_L^2$. State which terminal algebra is available. Physical spin gates have no parity constraint. |
| B for continuous controls | CONDITIONALLY VERIFIED | Integrable lab drives admit a common reference. The more general local frame must exist with a common lab conjugation or admit operational approximation. Specify the closure before taking a supremum. |
| 3. [C. Joint multichain bound](experiment_024c_multichain_composition.md) | VERIFIED | Each hybrid has the same exterior input for the changed physical symbol. Joint terminal control and adaptive memory remain arbitrary. Use the count of differing physical symbols after valid conditioning. Continuous use inherits B's qualification. |
| C from equal local marginals or using isolated budgets after arbitrary new interior couplings | REFUTED | Jointly disjoint mixtures and an added exchange path invalidate these extensions. Keep conditional products and isolated interiors in the theorem. |
| 4. [D. Equal F, Q and S decision values](experiment_024c_game_equivalence.md) for finite schedules | VERIFIED | The parity lift and the two directions of coherent sign tracking preserve a final neutral decision. Require definite initial occupations or classical mixtures, separate rail charge conservation during drift and unlimited finite private extensions. The proof does not identify individual gates or reduced states. |
| D for continuous controls | CONDITIONALLY VERIFIED | Each admissible rule must admit a sequence of finite rules in the relevant decision topology. State equality for the specified operational closure. |
| 5. [E. Explicit shared-memory strategy](experiment_024c_shared_memory_attack.md) | UNRESOLVED | The cryptographic early-opening attack was outside the scope of independent reconstruction and execution. Omit any assertion that this audit validated its support, probability or resulting upper endpoints. |
| 6a. Guaranteed prefixes for both budgets | VERIFIED | Directed rational enclosures and B–C prove the stated one-sided guarantees for the specified ideal access class. Quote the conservative times below. |
| 6b. Both tighter two-sided optimal-duration brackets | UNRESOLVED | Their other endpoints need separate witness validation. A crossing of the certificate function cannot establish an optimal release time. Do not attribute those intervals to 024C. |
| [F. Fixed-schedule dual bounds and new feasible primal bounds](experiment_024c_sdp_and_scaling.md) | VERIFIED | Exact affine and positive definiteness checks with a directed process reserve enclose the midpoint values. Report the schedule and intervals. |
| F. Feasibility of the original primal matrices | UNRESOLVED | The archived matrices needed for this check are absent. The repaired dual bounds stand independently. |
| F. Archived approximate primal objectives | NUMERICALLY REPRODUCED | The independent enclosures support the scalar estimates at about $1.1\cdot10^{-6}$. The earlier scalar is used as a feasibility target. Do not claim an independent match of all printed digits. |
| F. Interpreting both negative reported gaps as exact feasible primal-dual gaps | REFUTED | Weak duality forbids negative gaps. Preserve these as numerical diagnostics. |
| F. Unrestricted optimum from a midpoint SDP | UNRESOLVED | The restricted feasible set gives no general upper bound on the larger optimum. Exclude this inference. |
| 7. Passive law and short-time order | VERIFIED | The symmetric-spin transfer law supplies the lower order and B–C supply the upper order. State fixed $L\ge2$, fixed $M\ge1$ and nonzero coupling. No exact leading coefficient or uniformity in size is established. |
| Finite matrix and circuit checks | NUMERICALLY REPRODUCED | The sampled identities and bounds agree within tolerance. Use as implementation checks only. |

The [counterexample inventory](experiment_024c_counterexamples.md) gives exact models for seven changes of hypotheses, with [numerical diagnostics](experiment_024c_negative.csv). These refutations are scoped to those extensions. A nonintegrable control with no well-defined initial evolution is an ill-defined game.

## Certified numerical statements

For $L=64$, $\hbar=g_{\max}=1$, $\omega=1/64$ and mirror time $T_*=32\pi$, the table rounds the guarantees down. Each budget uses three retained registers and the stated physical diameter. Applying these values to a real transcript requires checking the accounting and access assumptions in C.

| Configuration | Differing symbols at most | Guaranteed through | Coverage of mirror time at least |
|---|---:|---:|---:|
| Uncoded | 771 | 72.9804279007 | 72.594974% |
| Extended Hamming | 1548 | 72.2267578226 | 71.845284% |

A Volterra equation proves nonnegativity of the stripped cut flux through the first mirror. A degree-384 integrated series with a norm remainder bounds the integral using rational arithmetic. [Threshold diagnostics](experiment_024c_thresholds.csv) locate the two certificate crossings and two passive snapshot crossings between adjacent ticks of width $2^{-40}$. Both signs at every pair are strict. The four tick pairs agree with the archived tables. The passive rows refer to a different function. No witness of an earlier cryptographic violation was validated.

For the two-cell device with terminal vacuum, no initial action and a single action at half the deadline, the following intervals enclose both S and Q optima. Each model was checked against its own process. F inherits the upper bounds by inclusion and the lower bounds under D.

| Deadline | Lower, rounded down | Upper, rounded up |
|---:|---:|---:|
| 0.5 | 0.08804193500321 | 0.08804295450341 |
| 1 | 0.31816014474200 | 0.31816116348160 |
| 2 | 0.84742415088810 | 0.84742522498005 |

All six solver calls returned `optimal_inaccurate`. The [SDP diagnostics](experiment_024c_sdp.csv) separate solver status from exact checks of the rounded, corrected candidates. The widest enclosure is less than $1.08\cdot10^{-6}$. Original dual numerators, an independent real rotation model, exact integer minors and a $65/2^{42}$ spectral reserve suffice for the upper checks. The new primal proposals are regenerated and checked in memory. Their lower endpoints can vary with the solver.

For $x=|\omega|t/\hbar$ and fixed physical size, the established lower and upper asymptotic bounds on $D_{\rm active}^{(M)}(t)/x^{2(L-1)}$ are $M$ for the liminf and $4M$ for the limsup, respectively. This proves the exponent even if the ratio fails to converge.

## Dependency matrix

Each row removes one argument while holding the other model assumptions fixed. A lost proof leaves a claim open. It does not prove that claim false. "Prefix" below refers to the numerical multichain guarantee. The two-sided duration claim requires both that prefix and the separate E witness, which is already unresolved.

| Missing argument | Single chain | Multichain | Decision equivalence | Prefix | Short-time order | Fixed-schedule SDP |
|---|---|---|---|---|---|---|
| A. Compression | Open | Open | Survives | Open | Passive lower only | Survives |
| B. Physical reduction | Open for affected model | Open there | Survives | Open there | Passive lower only there | Survives |
| C. Hybrid | Survives | Open | Survives | Open | Single chain survives, passive lower for many | Survives |
| D. Game simulations | Survives directly | Survives directly | Open | Survives directly | Survives directly | Direct Q and S survive. F cap uses inclusion only |
| Continuous approximation | Finite survives | Finite survives | Finite survives | Finite survives | Finite survives | Survives |
| E. Witness | Survives | Survives | Survives | Survives | Survives | Survives |
| Cut integral enclosure | Symbolic bound survives | Symbolic bound survives | Survives | Recompute | Survives by shortest path | Survives |
| Passive lower estimate | Survives | Survives | Survives | Survives with separate endpoint identity | Upper order only | Survives |
| SDP calculations | Survives | Survives | Survives | Survives | Survives | Recheck affected side |
| Sampled diagnostics | Proof survives | Proof survives | Proof survives | Rational proof survives | Proof survives | Exact checks survive |

An error in the common hopping Hamiltonian or the identification of the accessible system would require revisiting all physical conclusions using it. The abstract lemma would still stand. A defect in the public-data coupling or in the code diameter invalidates use of the numerical budgets for that protocol even when all the conditional theorems hold.

## Independent implementation and checks

The baseline was `0f13eca0e8faeb30e8ad3191b58c70818e8b08f3`. The [input manifest](experiment_024c_inputs.csv) records 55 historical source, narrative and data files. All 39 previously declared LF-normalized hashes matched. The inventory was unchanged across execution. The reference implementation imports no prior experiment module. Historical files supply comparison targets, model definitions and saved certificate data. The [metadata](experiment_024c_metadata.json) record source and table digests, seed 240319, versions, tolerances and warnings.

* [Lemma trials](experiment_024c_lemma.csv) cover 72 centered generators or sequences with mixed and pure exterior states, changing bases and spectators. The worst excess was below $1.65\cdot10^{-15}$.
* [Operator checks](experiment_024c_operators.csv) cover 18 model, length and time combinations by direct occupation transitions. The largest residual was below $2.60\cdot10^{-15}$.
* [Joint circuit checks](experiment_024c_circuits.csv) cover 40 adaptive trials on one and two chains. Histories retain their probabilities. The maximum neutral-decision discrepancy was below $4.4\cdot10^{-16}$. [Pulse checks](experiment_024c_continuity.csv) record eight finite resolutions across two models. These tests establish neither uniform convergence nor a supremum.
* The full regression run passed 211 tests, including 194 historical tests and [17 new checks](../experiments/test_experiment_024c_audit.py). The suite is a software check. Mathematical conclusions rely on the displayed arguments and verified inequalities.

### Reproduction

Run at the repository root with Git and the recorded Python 3.11.0 environment, NumPy 2.1.0, SciPy 1.14.0, CVXPY 1.9.4 and Clarabel 0.11.1. The recorded run used WSL2 with two BLAS and two Rayon threads.

```sh
export OPENBLAS_NUM_THREADS=2 RAYON_NUM_THREADS=2
python -B -m experiments.experiment_024c_audit
python -B -m unittest discover -q
```

The [entry point](../experiments/experiment_024c_audit.py) accepts `--output-dir PATH` to generate the eight CSV files and metadata in a separate folder. It calls independent [matrix checks](../experiments/experiment_024c_checks.py), [rational arithmetic](../experiments/experiment_024c_bounds.py) and [cone verification](../experiments/experiment_024c_cones.py). The written proofs and reviewer questions are maintained as documents. This audit ends at 024C. No claim of physical feasibility, novelty or complete cryptographic security follows.
