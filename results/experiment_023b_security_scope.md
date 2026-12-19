# Experiment 023B — Security scope and classical requirements

The object studied is a **conditional model of Hamiltonian-mediated timed escrow**. [022](experiment_022_protocol_specification.md) fixes a canonical 257-bit opening witness, offers authenticated voluntary disclosure and schedules forced readout. [023](experiment_023_assumptions_review.md) explains why the parties' trust in the service matters. This document specifies the games used in the review. No new cryptographic construction or stronger physical bound is proposed.

## Distinct properties

| Property | Object and test | Status here |
|---|---|---|
| Computational time-lock puzzle | Lower bound on computational effort or parallel depth before a solver can recover a value | No such reduction or complexity bound |
| Physical delayed release | Accessible quantum states of two honest deposits remain close through a specified elapsed time | Conditional on protected transport, preparation, access and clock assumptions |
| Timed commitment | Fix a value, allow voluntary opening and make a valid forced result attainable even if the sender leaves | Idealized two-deadline analogue with a joint failure budget |
| Statistical hiding | Bound trace distance of complete early views, including allowed records and memory, uniformly over permitted strategies | Pair distance at most 0.02 over the certified ideal prefix. This is a finite error target. |
| Computational hiding and binding | Specify efficient adversaries, their quantum side information, a secret distribution and the object fixed against equivocation | Missing reductions for a concrete classical layer |
| Physical recoverability | Probability that an honest scheduled decoder and validator find at least one valid candidate | Exact for honest ideal deposits. Arbitrary deposits have a joint acceptance and failure bound. |
| Opening consistency | Absence of distinct validated voluntary or forced canonical witnesses in the same session | Consequence of assumed unique witness validation. No guarantee that either result exists follows from consistency alone. |
| Availability and robustness | Admission, capture, delivery and continued operation despite faults or refusal | Alice can abort before acceptance. Bob can spoil recovery. The service and controller must remain available. Numerical channel studies are conditional. |

### Comparison with timed commitments

[Boneh and Naor, CRYPTO 2000](https://cs.stanford.edu/people/dabo/pubs/abstracts/timedcommit.html) introduce sender-independent recovery through computational effort. The explicit three-phase account in [Dwork and Naor, *Zaps and Their Applications*, pp. 8–9](https://www.wisdom.weizmann.ac.il/~naor/PAPERS/zap.pdf#page=8) distinguishes the recovery budget $T$, earlier parallel-time privacy parameter $t$ and error $\epsilon$. The mere existence of two clocks is compatible with that distinction. It establishes no equivalence of games.

| Comparison | Computational formulation | Current model |
|---|---|---|
| Commit and normal open | The receiver can check a voluntary opening against the commitment | Trusted service freezes the relation and compares canonical preimages |
| Forced opening | Receiver runs a work-bounded recovery procedure without further sender help | Protected chains evolve and a trusted router captures at a clock. Recovery still needs the validator. |
| Verifiability | The receiver has assurance of future opening and verifiable opening evidence | Single-batch joint bound conditional on the physical interface. The ideal private service does not furnish a general publicly checkable proof. |
| Privacy | A parallel algorithm under a specified time budget has limited distinguishing power in the defined distributional game | Boundary access is constrained spatially. Arbitrary computation in that lab is allowed. The statistical ideal comparison covers honest classical inputs and the permitted transcript. |
| Time and composition | Parallel work and reductions determine the privacy guarantee | The units are $\hbar/g_{\max}$. No conversion to PRAM time, fair exchange, public auditability or concurrent protocol guarantee has been proved. |

### Why the earlier QET result does not establish general bit commitment

In the usual unrestricted two-party model, if the receiver's two commitment states are identical, purifications can be related by a local operation on the purifying system. Approximate concealment gives an approximate version through fidelity. A sender who keeps coherent control can postpone a choice which the honest description treats as an irreversible measurement. See [Mayers](https://arxiv.org/abs/quant-ph/9605044) and [Lo and Chau](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.78.3410).

The commuting pair in [001](experiment_001.json) permits a simpler joint-measurement control. [007](experiment_007_report.md) directly examines a coherent reversal. [012](experiment_012_report.md) through [014](experiment_014_report.md) show that a readable early record or relative parity can fail to authenticate the absolute physical bit. These examples are consistent with the general obstruction. They do not each instantiate all hypotheses of a no-go proof. Agreement of selected energy means is weaker than equality of receiver states. The present use of trusted exclusive custody and a private fixing service changes the assumptions of the two-party problem. No impossibility theorem is overturned.

## Protected custody and the boundary

A trusted router commits a one-to-one physical assignment to an authenticated session before the independent challenge. From handoff, Alice has no write, replacement, rerouting, reset or measurement access to any retained physical factor, even through an ancilla interface. She may keep a purification and choose whether to answer. A valid response must use the previously fixed labels. The router initializes or certifies the nonsource vacuum, pauses transport during admission, measures only authorized sacrifices, retires them, and controls the protected links, start, routing and capture. Custody also excludes secret-dependent side channels, extra output interfaces and clock acceleration. Python capabilities model access rules. They do not isolate physical apparatus.

Bob has **one terminal cell per retained chain**, two complex modes or four Majorana coordinates. He may join the output cells across all registers with arbitrary finite memory, private ancillas and retained histories. Adaptive measurements, feedback and non-Gaussian boundary operations are allowed via physical parity-preserving dilations. Local particle number may change while total fermionic parity is respected with the references included. The allowed operational closure preserves the bounds of finite strategies. Protected sources, the other 62 interior cells per chain, the transport generator and the clock remain inaccessible. Any newly allowed larger boundary would require revisiting the distance and link accounting.

The proof is a Lieb–Robinson-type bound on operator propagation for the stated graph. It has small nonzero tails at positive time. Even the ideal passive distance is positive for $0<t<T_{\rm PST}$ here. The constants depend on the Hamiltonian and graph, and changing the allowed interfaces changes the claim. This supplies no unconditional relativistic causal boundary or platform-independent velocity. See [Nachtergaele, Ogata and Sims](https://arxiv.org/abs/math-ph/0603064) and the [fermionic locality treatment](https://arxiv.org/abs/1705.08553).

### Staged hiding game

1. **Preparation and pre-challenge.** Honest masks are independent uniform strings. The ideal service issues independent handles. With stationary preparations, isolated custody and no early comparison oracle, the permitted record has identical law in both worlds. The elapsed transport budget is zero. If all $K$ outputs were exposed during transport, a conservative differing-chain count is $K H_c$, provided the same graph, common side information and hybrid proof still apply. This conditional budget alone cannot repair an altered audit measurement.
2. **Admission.** Couple the worlds by a common independent challenge $S$ and the same vector $(y_S,d_{\bar S})$. For each fixed preimage the vector is uniform by the bijection $y_i=w\oplus d_i$. The physical sacrifices now match. Only their authorized source observations may be exposed. No retained source is ever queried. The transcript includes the decision and any abort, with common public timing. No secret-dependent voluntary delivery is permitted in this game.
3. **After acceptance.** Conditional on the common data, inputs are product codewords. A hybrid changes one differing chain at a time while the receiver retains the same joint strategy. Now $M=\sum_{i\notin S}d_H(c(w\oplus d_i),c(w'\oplus d_i))\le (K-a)H_c$. For the two linear codes this maximum is attained by a maximum-weight difference simultaneously on each register. The certified prefix ends by the first voluntary disclosure or by $T_{\rm hide}$. The later scheduled capture is a separate reliability statement. Conditioning a view on a rare acceptance may amplify distance by up to the inverse of the smaller acceptance probability.
4. **Malicious preparation.** The separate admission game requires an honest receiver. The proof bounds the probability of acceptance together with no validated forced candidate. Denial of service and validated disagreement belong to separate events. A successful reduction would have to account for each unmodeled routing, validation or shared hardware error once.

## Requirements for a future classical layer

A conventional salted digest provides a deterministic comparison given the salt and candidate. The [023 observations](experiment_023_interfaces.csv) already preclude a general known-full-witness hiding claim for the public demonstration. Salt length alone gives no theorem for the joint transcript. A private service that knows $w$ could also act as a conventional trusted release service. The modeled API restricts its actions to authorized validation, and an all-erased batch fails. There is no demonstrated trust advantage over that comparator.

A replacement design must specify and justify the following properties before invoking the physical reduction.

1. Define the protected object and the prior. For randomized public commitments a natural target is message hiding averaged over the actual private opening randomness, conditioned on allowed side information. Decide whether binding means a unique message or a unique full witness. Adapt conflict handling if multiple valid witnesses can open the same message.
2. Freeze the session, encoding, clock policy, every mask and masked label before the challenge. Establish $y_i\oplus d_i=w$ for every authenticated index by a sound, privacy-preserving relation mechanism. The justification must preserve the joint quantum deposit, including correlations with private references.
3. Authenticate the association between labels and physical factors. A classical assertion about strings alone cannot establish how an arbitrary physical device was prepared. Retain physical admission and custodial enforcement or prove an equivalent replacement.
4. Justify selective opening with quantum side information, one role per index, fresh masks, a challenge independent of the conditional adversary state, and no replay, second challenge or cross-session label substitution.
5. Define complete and sound forced-candidate validation, its invocation times and rejected-input behavior. Check all retained candidates and preserve conflict handling. Specify what evidence is public, who can validate and who can learn the preimage early.
6. Prove transcript privacy for the actual messages, receipts, proof data, timing, decisions, physical observations and other sessions. Specify computational resources and any restrictions on concurrency. Efficient computational hybrids do not yield unconditional trace distance. Statistical simulation costs on each hypothesis must both be included.
7. Establish application-wide attempt accounting, failure aggregation, availability and recovery after faults. A fresh authenticated identifier alone has no principal-level budget. State which roles are trusted and what happens upon collusion, shutdown or loss of the validator.

No concrete instantiation, post-quantum assurance, computational delay guarantee or readiness for deployment follows from this review.
