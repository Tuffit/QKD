# Experiment 023 — Scope, composition and physical requirements

This review reads the [022 specification](experiment_022_protocol_specification.md) and [assumptions](experiment_022_assumptions.md) as a two-deadline primitive. The [derivations](experiment_023_mathematical_review.md) justify specific inequalities. The [issue register](experiment_023_counterexamples.md) separates demonstrated failures from model exclusions.

## Security games and event accounting

Fix an authenticated session, a fresh deposit, configuration, encoded length, clock policy and classical preimage $w=m\parallel r$. In formulas below $R=K-a$ counts retained registers. Public metadata, allowed timing and external signals must have the same distribution in the two hiding worlds or be declared leakage. Setup, custody, fixed labels, challenge, sacrifice, acceptance, start and capture are separate events.

| Game | Who follows the rules | Event or metric | What follows |
|---|---|---|---|
| Honest completeness | Both parties, service and hardware | Admission and recovery of the original full $w$ | Probability one for ideal initialized, paused, exact transfer and correct validation. At noisy operating points use the joint law of audit and release. |
| Hiding | Honest Alice, trusted service and router, active Bob | Trace distance between complete permitted views at elapsed time $t$ before voluntary disclosure | A pair bound holds over the certified prefix in the ideal game. Include outcomes, refusal flags and retained quantum memory. |
| Admission and forced recovery | Arbitrary Alice, honest Bob and trusted infrastructure | $A\cap N$, acceptance and absence of any valid forced candidate | At most $1/\binom Ka$ with ideal fixed labels, product effects and immutable custody. Alice may remain offline after acceptance. |
| Consistency | Same authenticated validator for all paths | $B$, two distinct validated canonical preimages in one session | Impossible for a unique ideal validator. A successful reduction is needed for a concrete one. Agreement alone is vacuous when both outputs are absent. |
| Physical immutability | Router and custody authority | Substitution, rerouting or renewed access after handoff | Excluded by assumption. Software capabilities model the rule. No bound against compromise of this authority. |
| Availability | Depends on party and phase | Refusal, clock halt, service outage, sabotage or lost readout | No general guarantee. A malicious Alice can block admission. An active receiver can destroy later recovery. Successful admission removes the need for another Alice message under trusted operation. |

Soundness against a dishonest depositor and secrecy against an active receiver are different games. There is no simultaneous malicious-party, colluding service, concurrent composition or device-independent theorem. The physical transport after start is autonomous. The router must still capture and the service must validate. Late capture without stored results can miss the mirror entirely.

### Hiding reduction

For a uniform independent challenge $S$ and independent uniform masks $d_i$, the map from the mask vector to $(y_S,d_{\bar S})$ is a bijection for each fixed $w$, with $y_i=w\oplus d_i$. Couple the two worlds by identical disclosed vectors and independent opaque handles with the same law. This fixes the same sacrificed inputs and gives common public data in actual release order. The receiver may adapt to that data. The common preparations on other registers in each hybrid are conditional products. Count only differing retained symbols after paused admission,

$$
h=\sum_{i\notin S}d_H(c(w\oplus d_i),c(w'\oplus d_i))\le R H_c,\qquad
D_{\rm ideal}\le\min(1,2h(\omega t/\hbar)^d).
$$

Average over the coupled public data, and use the diameter for a uniform bound. The parity of the masks or plaintext code alone would not furnish this coupling. Reusing one mask for an audited and retained position publicly reveals $w=y_i\oplus d_j$. If an independent challenge is unavailable, a receiver can target just the useful positions. If all chains are exposed before the retained set is fixed, a conservative physical count is $K H_c$ with a common-coupling argument and no extra ports. Any early access to retained sources invalidates that argument.

For an event recorded in the output, $2D_{\rm total}\ge\|p\rho-q\sigma\|_1+|p-q|$. This implies $D(\rho,\sigma)\le\min(1,D_{\rm total}/\min(p,q))$ for positive probabilities. Rare acceptance can destroy a useful conditional guarantee. Keep abort paths. The archived assumptions explicitly exclude voluntary disclosure during the protected interval. Define the game for a common externally chosen no-disclosure interval or an identical allowed leakage schedule. Testing the public delivery flag when disclosure occurs in just one world gives perfect distinguishing in [the interface probes](experiment_023_interfaces.csv). Suppressing the opening bytes alone would be insufficient.

For a statistically simulated implementation, compare each real joint transcript and accessible state to its ideal counterpart, at the correct interactive times. Add the two hypothesis-specific errors for each replacement, e.g. $\delta_{{\rm cl},0}+\delta_{{\rm cl},1}+\delta_{{\rm if},0}+\delta_{{\rm if},1}$, plus any uncovered physical perturbation, capped at one. A simulator stated directly for a pair incurs its pair budget once. With computational simulation, the hybrid reductions must be efficient for the actual adversary, including the physical side interface. Only efficient distinguishing advantage in that game could follow. An unbounded trace metric cannot be inferred. No numerical simulation error is known for a replacement here.

### Soundness reduction

Record the following events before adding any probabilities.

| Term | Event or distance paid for | Required justification |
|---|---|---|
| $U$ | $A\cap N$ on a calibrated branch | Whole-register audit and expected-word failure effects, conditional uniform calibration and product measurements or joint domination |
| $\gamma$ | Exceptional shared fault branch | A bound on its mass and preserved premises conditional on the good branch |
| $\delta_{\rm label}$ | Missing or wrong fixed relation, or loss in replacing actual label state by a frozen one | State-preserving realization before the challenge, including purifying systems |
| $\delta_{\rm bind}$ | Distinct validated witnesses in that session | A concrete unique-preimage binding game and any required extraction loss |
| $\delta_{\rm other}$ | Uncovered routing, assignment, authenticity, challenge, clock or availability deviations that cause a relevant failure | Explicit justified budgets or an assumption excluding them |

For the stated branch model the union bound is $\min(1,(1-\gamma)U+\gamma+\delta_{\rm label}+\delta_{\rm bind}+\delta_{\rm other})$. The label and binding expenses may be game-reduction losses instead of literal flags. They require compatible metrics and adversaries. If a concrete verification system can reject a correct authorized candidate, charge that completeness failure too. Likewise a wrong unique output inconsistent with the frozen original requires loss of the fixed relation, validator completeness or binding to the original. A conflict and no candidate are distinct forced output statuses. Do not charge calibrated release error twice, count the same hardware failure both in $\gamma$ and $\delta_{\rm other}$, or multiply separately averaged acceptance and failure without independence. Normal honest abort probability belongs to the completeness game. External failures left unbounded give no useful total implementation number.

## Which component supplies escrow?

| Component | Security job | Unresolved dependency |
|---|---|---|
| Protected Hamiltonian | Bounds how rapidly a local change can affect accessible boundary records and mirrors a symbol at the honest clock | Restricted access, known topology and norms, controlled initialization and dynamics |
| Physical custody and routing | Prevents delayed substitution and exposes only scheduled sacrifices and outputs | Trusted distinct register mapping, switch isolation and destructive or irreversible sacrifice |
| Ideal functionality | Privately stores $w$ and the label relation, issues independent handles, authorizes only one role per register | It knows the entire secret at commitment. Privacy, honesty and availability are substantial trust assumptions. |
| Commitment and binding | Fixes the object compared in both opening paths | Binding to a message alone permits distinct witnesses. The 022 rule compares the full canonical witness. |
| Selective opening and relation proof | Protects undisclosed values and establishes every labeled XOR equation | Quantum side information, maliciously chosen correlations, appropriate zero knowledge and a pre-challenge fixed classical state |
| Authentication | Ties session, configuration, roles, masks, hardware, challenge and results together | No replay, migration or repeated challenges, persistent identity and custody records |
| Forced validator | Tests every authorized recovered candidate at capture, rejects wrong words, reports conflicts | No earlier Bob-chosen equality oracle. A correct candidate must be recognized even if another register is damaged. |

The ideal service can read $w$ directly or form it from **any** private pair. Its permitted API does not return it on demand. In the all-erasure control the API fails despite the stored plaintext. A corrupt service could release it immediately. A trusted classical timed-release service with equal secrecy, custody of plaintext, authenticated clock and availability could simply store $w$ and return it on valid voluntary authorization or at the deadline. That comparator would also avoid the physical deposit's sampling failure. Nothing here proves a trust reduction or efficiency advantage over it. The extra result is a physical channel with an independently bounded propagation rate and a test of the separate physical deposit. The trusted logic must still restrict access to its own knowledge.

### Deterministic public checks

Let $H_s$ denote the actual domain-separated, length-framed session hash. Compute $H_s(w_0)$ and $H_s(w_1)$ and compare the published commitment. When distinct, the two transcript distributions have disjoint supports for that value. Distance and optimal equal-prior guessing probability are both one, with two ordinary hash evaluations. This uses neither inversion nor a collision. Withhold that field and publish a retained masked-value tag together with $d_i$. Compute the tag on $w_b\oplus d_i$ for each candidate. Distinct tags yield the same decision. An audited value and exposed tag of its complementary mask give the dual test. The [replay](experiment_023_interfaces.csv) independently implements the wire format for the first two attacks. Any early public predicate uniquely recognizing a known complete witness has the same structural issue.

For a hidden uniform 256-bit witness the message game compares distributions over witnesses for each message. Neither the known-pair test nor nominal bit length settles that game. Guessable or reused witnesses, correlations, public seeds, receipts, proofs, early physical evidence and quantum side information all matter. Randomness length alone proves no computational hiding. With perfect public unique-message verification and unbounded enumeration even disjoint valid opening sets can identify the message. A future public scheme should target **message hiding** for its specified actual randomized opening algorithm and declared quantum resources. It needs a proof for the entire selectively opened transcript, sound all-register relation, authenticated validation, joint-state-preserving classical fixation and binding to the declared object. If witnesses can vary for one message, change the conflict rule and reduction explicitly. No such post-quantum realization was supplied or established in this audit.

## Timing, calibration and isolation

Use $\hbar=g_{\max}=1$. Start exposure at physical preparation. Transport must be paused through loading and audit for the exact rank-one audit and original schedule. A nonnegative scalar transport rate $s(u)$ multiplying the protected path uses accumulated time $\tau=\int s(u)du$. Any idle-time leakage mechanism still requires its own budget. Advance the release schedule by the elapsed transport, recompute the audit effect at the actual test time and bound the remaining prefix. Noncommuting drifts, misrouting, entangled environments and new external observations cannot be folded into that scalar rule.

At $L=64$ the probability to find one originally loaded symbol still at its source after a fraction $f$ of the mirror is $\cos^{126}(\pi f/2)$. For $an$ independent source checks raise that to $an$. At 1% prestart exposure the ideal source-pass probabilities are $2.112\times10^{-9}$ and $3.533\times10^{-18}$ for A and B. At 10% their base-10 logs are −871.09 and −1752.34. See [clock tails](experiment_023_clock_tails.csv). Elapsed-time subtraction alone cannot rescue the original admission model.

A perfect mirror gives a point of certain occupation transfer. The ideal 95% early readout is statistical and cannot replace that point in the ideal projection proof. The [resource table](experiment_023_resource_review.csv) records both ratios. A revised functionality should promise a certified prefix $[0,T_{\rm hide}]$, explicitly leave $(T_{\rm hide},T_{\rm release})$ without a hiding promise, and schedule capture and authenticated delivery at $T_{\rm release}$ plus stated readout latency. The end of a bound does not locate an attack. Reversible evolution after the mirror requires prompt capture or storage.

For target $\epsilon$, $H_c$ the code diameter, $d=L-1$, $T_h=(\hbar/\omega)(\epsilon/(2RH_c))^{1/d}$, preserving fraction $x$ permits the following sufficient constant device-wide norm,

$$
\kappa_{\rm total}\le \frac{\hbar\epsilon(1-x^d)}{2xT_h}.
$$

The [isolation table](experiment_023_isolation.csv) gives units of the maximum full bond norm. Equal allocation is conservative and assumes an additive decomposition.

| Preserved | A total | A per loaded chain | B total | B per loaded chain |
|---:|---:|---:|---:|---:|
| 25% | 7.4723e−4 | 3.6344e−7 | 7.5554e−4 | 1.8267e−7 |
| 50% | 3.7361e−4 | 1.8172e−7 | 3.7777e−4 | 9.1337e−8 |
| 75% | 2.4908e−4 | 1.2115e−7 | 2.5185e−4 | 6.0891e−8 |
| 90% | 2.0729e−4 | 1.0082e−7 | 2.0960e−4 | 5.0676e−8 |

Sum all relevant terms, including cross-chain links once. Divide by $Kn$ if allocating across loading, by $Rn$ only after justified isolation of sacrifices, or by $RH_c$ only in the changed-chain hybrid when all other perturbed interiors are common spectators without a new coupling to the changed chain. A shortcut within one chain costs its own integrated norm in that hybrid. A link joining protected interiors generally needs a global budget. Global scalar terms can be centered out. For a uniform per-bond allocation divide the per-chain cap by $L-1$. At fixed fraction and normalized link strength the per-loaded-chain allowance scales as $(1-x^d)\epsilon^{1-1/d}(2RH_c)^{1/d}/(xLKn)$ up to constants. Larger payloads, stronger audit budgets, longer paths and smaller secrecy targets can make engineering demanding. These are sufficient worst-case budgets, not measured tolerances or necessary thresholds.

### What calibration would have to cover

* A shared detector inversion can make every retained decoder report a wrong codeword. At a 1% common flag the validated failure can be 1%, even with three registers. Shared preparation inversion can instead reject the entire honest batch at audit. A common inversion of both checks and readout can cancel for an inverted deposit. See [branch controls](experiment_023_common_faults.csv).
* A shared clock offset changes all readout probabilities together. Conditional product models permit averaging after the product. Unknown offsets require a uniform supremum or a charged tail. A fault correlated with the challenge can concentrate the probability of precisely the targeted subset, invalidating a uniform conditional average.
* Whole-register effects must be calibrated on the relevant adversarial subspace, including off-diagonal good/bad coherences, masks and labels. A source-only test has norm error one against a full-state projector on the unrestricted space. Residual coupling during an audit can turn separate tests into a joint instrument. Correlated audit and release faults need an explicit shared-branch model or a direct bound on the joint effect. Honest transfer data calibrate none of these automatically.

## Repetition and physical inventory

Let $B_i$ be acceptance with no valid candidate on attempt $i$. Under immutable fresh deposits, the conditional bound $\Pr(B_i\mid\text{past})\le1/C$ applies even to entangled deposits held across sessions if the new challenge stays independent of all prior records, quantum side information and the new assignment. The proof holds on each conditioned marginal. Summing gives $\min(1,N/C)$ for at most $N$ opportunities, padding unused trials with zero. With independent repetitions of a saturator the exact chance is $1-(1-1/C)^N$. For $K=8,a=5$, $C=56$, the 100-attempt value is **0.8350067228**. Stop on the first acceptance and every delivered acceptance in that strategy fails. Selective refusal can reduce acceptance further. A partially measured or reused deposit has no automatic fresh-session theorem. A second challenge could expose both roles on the same register.

The [budget table](experiment_023_attempt_budgets.csv) gives exact fractions, the independent-only allowance $1-(1-\beta)^{1/N}$, and preparation totals. For adaptive budgets require per-attempt error at most $\beta/N$. Below each cell gives that cap followed by the minimum $K$ using a central binomial coefficient. Either central choice of $a$ maximizes the coefficient. This audit uses $\lfloor K/2\rfloor$ and makes no optimization claim about timing.

| Global target | 1 attempt | 10 | 100 | 1,000 |
|---|---:|---:|---:|---:|
| 1% | 1e−2 / 9 | 1e−3 / 13 | 1e−4 / 16 | 1e−5 / 20 |
| 1e−3 | 1e−3 / 13 | 1e−4 / 16 | 1e−5 / 20 | 1e−6 / 23 |
| 1e−6 | 1e−6 / 23 | 1e−7 / 26 | 1e−8 / 30 | 1e−9 / 33 |
| $2^{-32}$ | $2^{-32}$ / 35 | $2^{-32}/10$ / 39 | $2^{-32}/100$ / 42 | $2^{-32}/1000$ / 46 |
| $2^{-128}$ | $2^{-128}$ / 132 | $2^{-128}/10$ / 136 | $2^{-128}/100$ / 139 | $2^{-128}/1000$ / 142 |

A session identifier prevents neither relaunching a registry nor fresh accounts. Enforce a real application budget through a durable shared registry that atomically consumes an entitlement before a challenge, binds identities and the underlying obligation across devices, counts abandoned challenges and resists rollback and aliasing. A controlled institution could impose a per-obligation quota. An open anonymous system with cheap identities has no demonstrated cap. This calculation covers ideal admission only. It does not compose concurrent early hiding, shared equipment or classical cryptographic errors.

| Quantity | Formula | A | B |
|---|---|---:|---:|
| Prepared chains | $Kn$ | 2,056 | 4,136 |
| Sacrificed chains | $an$ | 1,285 | 2,585 |
| Retained dual-rail interfaces | $Rn$ | 771 | 1,551 |
| Total cells | $KnL$ | 131,584 | 264,704 |
| Complex modes | $2KnL$ | 263,168 | 529,408 |
| Majorana coordinates | $4KnL$ | 526,336 | 1,058,816 |
| Loading / retained inter-cell links | $Kn d$ / $Rn d$ | 129,528 / 48,573 | 260,568 / 97,713 |
| Protected retained modes excluding ports | $2Rn d$ | 97,146 | 195,426 |
| Source / terminal occupation reads | $2an$ / $2Rn$ | 2,570 / 1,542 | 5,170 / 3,102 |
| Optional isolated capture memory | $2Rn$ | 1,542 | 3,102 |
| Prepared chains across 100 baseline attempts | $100Kn$ | 205,600 | 413,600 |

One link denotes a dual-rail bond containing two hopping terms. One two-mode measurement can deliver both occupations. Direct terminal measurement and isolated swaps into memory are alternative capture mechanisms. The table excludes proof generation, identity infrastructure, controller and detector ancillas, vacuum certification, switching, timing distribution, reset and redundancy. Attempts multiply consumption, while peak simultaneous hardware depends on scheduling. At the ideal $2^{-128}$ target over 1,000 attempts, B needs 73,414 chains per attempt and up to 4,698,496,000 cell preparations. These are abstract modes and operations. No material platform, unit conversion, isolation measurement, engineering yield or calibrated joint adversarial test is available. This remains an idealized theoretical architecture.
