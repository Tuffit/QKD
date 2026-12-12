# Experiment 012 — Operator-level consistency and protected-custody timed escrow

**Protected custody blocks post-commitment operations on the deposited rails. It leaves the early voluntary opening vulnerable in both tested encodings.** At preparation the reference verifier accepts pad substitution on the independent system, and a flipped outcome reproduces the opposite bit’s accessible record for the conditioned instrument. Both attacks can use an honestly prepared deposit. The optimized early verifier fails the target at the tested operating point, even with arbitrary accessible measurements. A control that uses the same count readout for both openings at the release clock has zero consistency error under protected custody.

All times are $Jt/\hbar$. Commit to secret $s$ by fixing public mask $c=s\oplus r$, with independent public swaps $d_i$ for composite preparations. Single-copy spectra fix $c=d=0$ and cover both physical claims. The second-copy computation includes both swaps. The amplified honest comparison uses the documented public random swaps, averages over the public transcript, and supplies a lower bound on the worst transcript. Alice can choose a dishonest strategy with the same mask in both alternative branches.

## 1. Reproduction and physical trust models

The experiment reuses the archived seed-7 disorder and Hamiltonian conventions. The 12-Majorana QET rail uses $\eta=0$, $\mu=0.3$, Bob rotation $b45$, and energy-meter access on Majoranas (4,5,6,7,8,9,10,11), including its left support. A encodes physical bit 1 with $G=b02$ and then measures $b01$. D measures $q0123$ and stores physical pad $r\oplus d\oplus m$ on a separate 16-Majorana rail, using $q0123$ or $b03$ on its initial reference state. The pad rail uses $\eta=0.9$, $\mu=0.08719280810474439$, with access to the even algebra on (12,13,14,15). Readout access remains available from commitment. Matched quadratic and decoupled dynamics retain those preparations and the prescribed access.

| Dynamics | Encoding | Sampled lock end | Continuous passive certificate | First fixed decode window | Minimum decoded correctness | Rail preparations |
|---|---|---:|---:|---|---:|---:|
| SYK | A | 0.003440213 | 0.0001433422 | 0.4–15.5 | 0.9532548 | 1,000 |
| SYK | D | 0.575 | 0.5654167 | 4.475–5.575 | 0.9522998 | 2,000 |
| quadratic | A | 0.006749449 | 0.000281227 | 0.75–5.125 | 0.9511086 | 1,000 |
| quadratic | D | 3.4 | 3.286667 | 14.25–14.75 | 0.9601338 | 2,000 |
| decoupled | A | 0.004306717 | 0.0001435572 | 0.45–14.5 | 0.9506941 | 1,000 |
| decoupled | D | 100 | 100 | — | — | 2,000 |

The SYK reference reproduces sampled passive guessing at most 0.5093843 through 0.575, a continuous certificate through 0.5654167, minimum fixed decoding 0.9522998 over 4.475–5.575, and tested active guessing 0.5055873 at the lock endpoint. The reproduced archival delayed-measurement violation is 0.9138775. The 1,000 D trials use 2,000 separately prepared rails. The decoupled D reference remains at chance over the simulated horizon.

The A pairwise verifier at 0.575 accepts a crossed physical bit at 1.26112e-07 for claim 0, compared with 0.9466532 for the QET-conditioned energy readout. Model I allows delayed physical encoding. The replay gives p₀=0.95 and p₁=0.95 on one committed input. These probabilities come from separate executions of the voluntary branch.

| Model | Preparation | Alice’s post-commitment access | Source of any guarantee |
|---|---|---|---|
| I. Unrestricted | Arbitrary | Specified interacting degrees of freedom, external systems, and classical opening | Only restrictions imposed by the modeled operation times and sites |
| II. Protected custody | Arbitrary, including entangled malicious preparations | An external, noninteracting purification and classical announcements | Fixed evolution of the complete deposit and the actual verification effects |
| III. Certified custody | Admission checks the pad and protects the preparation | Allowed classical opening using the authenticated record | Private certification ties the admitted preparation to both paths |

Model II protects the entire deposited Hamiltonian while exposing only the stated algebras to Bob. For D the joint measurement access is the tensor product of the two accessible even algebras, as in Experiment 011. Alice can measure a private external register that never interacts after commitment. No device sees the initial secret or certifies a logical label. The arbitrary-state analysis allows both parity sectors and chooses witnesses of definite parity. It assumes Bob follows the prescribed verification and decoding strategies when evaluating Alice. Active Bob is a separate hiding game.

## 2. Commitment-time effects and exact single-instance certificates

Let $\iota$ embed the accessible even algebra using the signed fermionic mode permutation. Write $U(t)=e^{-iHt}$ and let $V_m$ be Bob’s optional premeasurement rotation. For an accessible test $A_{b,m}$ the commitment-time effect is

$$E_{b,m}=U(t_V)^\dagger\,\iota(V_m^\dagger A_{b,m} V_m)\,U(t_V).$$

The forced effects use the same lift at $t_F$ and a frozen decoder. A uses $F_0=Q$, $F_1=I-Q$. D uses $F_0=Q\otimes P+(I-Q)\otimes(I-P)$ and $F_1=I-F_0$ for the two pulled-back rail projectors $Q,P$. The public swap exchanges which physical result counts as logical 0. The forced reject effect is zero in Model II. An ideal Model III device can reject an input at admission. The probabilities $\operatorname{Tr}(\rho E)$ and $\operatorname{Tr}(\rho F)$ belong to alternative experiments.

For each $b,m$, $\max_\rho\operatorname{Tr}[\rho(E_{b,m}-F_b)]=\lambda_{\max}(E_{b,m}-F_b)$ by the spectral theorem. A highest eigenket attains the value over all deposited density operators and can be chosen within a physical parity sector. The nonnegative consistency parameter is $\epsilon_{b,m}=\max(0,\lambda_{\max})$. For QET-only D, diagonalizing the pad projector gives reducing sectors with QET operators $E-Q_b$ and $E-(I-Q_b)$. Only nonempty pad sectors enter the maximum. This is an exact full-space reduction even for entangled inputs. The honest-span result separately compresses these operators to the span of the four honest branch kets.

| Encoding and verifier, SYK at 0.575 | Full-space maximum ε | Honest-span maximum ε |
|---|---:|---:|
| A / messages | 1 | 0.8368504 |
| A / zero | 1 | 0.8267667 |
| A / qet | 1 | 0.8267667 |
| A / pulse | 1 | 0.8037537 |
| A / povm | 0.9506442 | 0.6696108 |
| A / sdp | 0.7621564 | 0.6764772 |
| D / messages | 1 | 0.5552297 |
| D / zero | 1 | 0.5552297 |
| D / qet | 1 | 0.5552297 |
| D / pulse | 1 | 0.5552297 |
| D / sdp | 0.9015553 | 0.5082575 |

The certificate archive contains both forced projector factors, effective QET effects, and a normalized witness for every positive maximum in the spectral table. A D witness has two factors. The stored witness row evaluates its voluntary and forced probabilities separately. For each effect the experiment checks the adjoint Born rule, Hermiticity, spectral range, parity and the witness expectation. For the tensor decoder, projector normalization on each rail implies positivity and normalization of the three global effects.

## 3. Steering and binding with one fixed deposited state

For each declaration $b$, an external measurement on a purification realizes a decomposition $\sigma_{b,m}\succeq0$, with $\sum_m\sigma_{b,m}=\rho$ including abort. Conversely, all such decompositions can be realized from one purification. Use the transpose of $\rho^{-1/2}\sigma_{b,m}\rho^{-1/2}$ on the occupied support of the purifying register. The attack can use a different instrument for each counterfactual declaration. A direct operation on interacting deposited modes in Model I can change the unconditional deposited state, which falls outside this Model II representation.

Give abort the zero effect. If $E_{b,m}\preceq F_b+\epsilon I$ for every message, then $p_b=\sum_m\operatorname{Tr}(E_{b,m}\sigma_{b,m})\le q_b+\epsilon$. A deterministic message on the maximizing eigenstate attains the positive worst-case gap. Steering cannot increase that maximum. Since $F_0+F_1=I-F_{\mathrm{fail}}$, the same $\rho$ gives $p_0+p_1\le 1-q_{\mathrm{fail}}+2\epsilon\le1+2\epsilon$. For different per-bit bounds, use their sum in place of $2\epsilon$.

The binding SDP maximizes $\sum_{b,m}\operatorname{Tr}(E_{b,m}\sigma_{b,m})-1$ with positivity, trace-one $\rho$ and two common-density equalities. The maximum can be taken on the accessible algebra for binding alone, because both voluntary instruments use that algebra at the same time and every accessible even state has a deposited lift. Its certified dual uses $Y_b\succeq E_{b,m}$ for all messages including abort, with upper bound $\lambda_{\max}(Y_0+Y_1)-1$. The separate inconsistency SDP has objective $\sum_m\operatorname{Tr}((E_{b,m}-F_b)\sigma_{b,m})$. An eigenstate and the scalar bound on all blocks are its exact primal and dual solutions.

| SYK at 0.575 | Steering binding lower | Steering binding upper | 2ε upper, clipped to 1 |
|---|---:|---:|---:|
| A / povm | 0.9757421 | 0.9757442 | 1 |
| A / sdp | 0.9680384 | 0.9680578 | 1 |
| D / qet | 1 | 1 | 1 |
| D / sdp | 0.9883438 | 0.9883455 | 1 |

These are optimized attacks and bounds under Model II. The primal archive stores both decompositions and the common density. The dual archive stores the two dominating operators after spectral repair, so a solver status is insufficient by itself to establish a bound.

## 4. Consistency-aware verification and dual bounds

At each declared bit minimize $\epsilon$ over compact parity-even effects $A_m$ with $0\preceq A_m\preceq I$, $\sum_m\operatorname{Tr}(A_m S_m)\ge\alpha$, and $\iota(A_m)\preceq F_b(t_V)+\epsilon I$. The $S_m$ are subnormalized honest conditional states in the voluntary frame and retain their Born weights. The two declarations have independent effects and the larger optimum sets the joint budget. For D restricted to the QET meter the constraint is imposed in both pad projector sectors.

For dual multipliers $y\ge0$, $Z_{m,j}\succeq0$ with $\sum_{m,j}\operatorname{Tr}Z_{m,j}\le1$, a valid lower bound is $y\alpha-\sum_{m,j}\operatorname{Tr}(Z_{m,j}F_j)-\sum_m\operatorname{Tr}[(yS_m-\sum_j\iota^*(Z_{m,j}))_+]$. Minimizing the Lagrangian over boxed effects gives the positive-part term. The code projects and rescales the dual and repairs primal completeness with an identity mixture before evaluating their objectives. The interval width is the certified primal-dual gap.

Two direct obstructions complement the numerical dual. Applying the pointwise inequality to the honest ensemble gives $\epsilon\ge\alpha-q_b(\rho_b)$, so a weak single-copy forced decoder already limits achievable consistency. For the independent D verifier that uses only the QET rail, when both pad sectors are nonempty, compress $E\preceq Q_b+\epsilon I$ to $\ker Q_b$ and $E\preceq I-Q_b+\epsilon I$ to $\operatorname{ran} Q_b$. Both diagonal blocks of $E$ are at most $\epsilon I$. Positivity bounds the off-diagonal block by $\epsilon$ in operator norm, giving $E\preceq2\epsilon I$ and $\epsilon\ge\alpha/2$. This obstruction applies regardless of the QET rotation or spectral resolution.

| Dynamics | Encoding and measurement access | ε lower at 95% | ε upper at 95% | Interval width |
|---|---|---:|---:|---:|
| SYK | A, QET support | 0.7394899 | 0.7621564 | 0.02266651 |
| SYK | D, QET support | 0.9000952 | 0.9015553 | 0.001460089 |
| SYK | D, both rails | 0.476083 | 0.95 | 0.473917 |
| quadratic | A, QET support | 0.7844728 | 0.7851235 | 0.0006506652 |
| quadratic | D, QET support | 0.9496737 | 0.9497578 | 8.416288e-05 |
| quadratic | D, both rails | 0.4778478 | 0.95 | 0.4721522 |
| decoupled | A, QET support | 0.8487258 | 0.8517216 | 0.002995853 |
| decoupled | D, QET support | 0.8984107 | 0.8999775 | 0.001566826 |
| decoupled | D, both rails | 0.4584257 | 0.95 | 0.4915743 |

Completeness itself is feasible, as the constant acceptance effect demonstrates. The infeasibility concerns the joint target $\epsilon\le0.025$. The solver status is recorded separately from the certified interval. The both-rails D consistency SDP is bracketed without materializing its 16,384-dimensional inequalities. Its lower certificate sets $y=1$ and uses the subnormalized crossed honest deposited states as $Z_m$, with total trace one. The dual objective is $\alpha-q_b(\rho_{1-b})-D_{\rm cq}$, where the trace-distance term sums the positive-part traces. A constant acceptance POVM gives the upper bound. The pairwise accessible Neyman–Pearson SDP has separate compact primal-dual values.

## 5. Hiding and the physical information supplied by m

For every acceptance effect $0\preceq A\preceq I$ on the same observable algebra, $|\operatorname{Tr}(A(\rho_0-\rho_1))|\le D(\rho_0,\rho_1)$. If message-independent verification accepts each honest bit with probability at least $\alpha$, an honest deposit can use a crossed declaration with acceptance at least $\alpha-D$. This gives binding violation at least $\max(0,2\alpha-D-1)$ when both hypotheses share the public transcript and the crossed declaration uses the same permitted interface. At $D\le0.02$ and $\alpha=0.95$, crossed acceptance is at least 0.93 and binding violation at least 0.88. A genuine new message changes the experiment. The bound then needs the distance of the message-conditioned ensembles under an allowed announcement strategy.

For A at preparation, $G=b02$ anticommutes with the measured $b01$ and commutes with every early Bob observable. Thus $P_mG=GP_{1-m}$, and the subnormalized accessible state for bit 1 with label $m$ equals that for bit 0 with label $1-m$. Alice can keep her genuine private outcome and flip its announced label only on the crossed declaration. The equality is exact for the cq state and all product preparations of it. At $t>0$, the calculation uses the cq trace distance and product fidelity of the relabeled records. For D, the entire QET record has an exactly pad-independent marginal at any time after tracing away the independent pad. Granting the verifier the pad algebra brings the quantitative cq distance into the same argument.

For D each cq block is $\sigma_m\otimes\rho_{b\oplus m}$. The trace norm factorizes and $\sum_m\operatorname{Tr}\sigma_m=1$, so the full single-copy cq distance equals the accessible pad distance. The root fidelity has the same reduction. For 1,000 honest product inputs these root fidelities multiply, and the trace-distance bound applies to any collective verification on the stipulated access. Guessing the hidden outcome $m$ alone addresses a different discrimination problem from distinguishing the secret.

At 1,000 trials A gives binding violation at least 0.9 at preparation. At its sampled lock endpoint 0.003440213, the relabeled-record distance is bounded by 0.03671588 and the binding violation is at least 0.8632841. D with QET-only verification gives ε at least 0.9022998 at 0.575. D with arbitrary joint accessible measurement and the complete genuine opening record gives ε at least 0.8835313 and binding violation at least 0.8812315 at the same time and preparation budget. This uses the crossed honest input as an explicit certificate, so a failed search for a verifier is unnecessary.

The continuous pad certificate also bounds the D cq distance by 0.02 for all opening times through 0.5654167. With the release clock fixed, this gives continuous lower bounds of 0.88 on binding violation and 0.8822998 on consistency error wherever completeness is at least 0.95 in that prefix.

The passive certificates concern snapshot access to honest inputs, with the public swaps included. The observer receives neither early interventions nor the eventual private QET outcomes. For D the continuous proof grants Bob those outcomes as a conservative relaxation and bounds discrimination on the pad rail alone. The active-attack table reuses explicit strategies and lower bounds. A finite-intervention SDP varies a coherent pointer attached to one accessible mode’s occupation at half the A lock time, then optimizes its readout conditioned on the terminal occupation. For each terminal value the pointer effects satisfy 0≤X≤G with G a positive unit-diagonal Gram matrix. The table reports a primal lower bound and a dual upper bound within this probe class. An upper bound for arbitrary active Bob would require his full algebra, arbitrary interventions and memory in the corresponding process-discrimination game.

## 6. Two and 1,000 preparations

For local yes effects $L_i$, define operator coefficients by $\bigotimes_i[(I-L_i)+zL_i]$. The randomized count effect sums coefficients above threshold $k$ and adds the coefficient at $k$ with its prescribed coin weight. The force decoder uses the same construction with majority and fair ties. This defines the measurement on arbitrary correlated or entangled preparations. The iid binomial calculation evaluates it on the honest product distribution with swaps included. A collective measurement can instead choose a different effect inside the product of the accessible algebras.

At two instances the 95% honest calibration gives threshold one and tie weight one half. A fair-tie majority also gives the arithmetic mean of the local effects. The spectrum maximum of the difference is therefore the mean of the two single-instance maxima. Product eigenvectors witness this optimum against arbitrary inputs including entangled ones. Partial tracing the two alternative steering ensembles proves the corresponding average bound on binding. Independent optimal steering strategies achieve it. Any local abort mass can first be reassigned to an admissible message since every acceptance effect is positive. This avoids an abort of the entire two-copy opening. The table includes both swap patterns and all opening messages.

For 1,000, the count is nonlinear. A bound on the mean of single-instance effects supplies neither domination of the two threshold operators nor a general security bound against arbitrary correlated strategies. The unresolved computation is the largest eigenvalue of the difference between the full count and majority effects for each message string and public swap pattern, or a dual certificate exploiting their structure. Optimizing new collective effects would add a constraint for each announced string. The product cq bounds above are valid large-budget attack certificates for the stated verifier classes. They are not an extrapolated one-instance upper bound on cheating.

## 7. Controls and research decision

Zero rotation and the calibrated QET pulse give the same consistency results to numerical precision here, at a feedback angle of order $10^{-17}$. The larger π/8 pulse changes the meter distribution and can change its mean without supplying the missing authentication. The energy record is a diagnostic for the matched quadratic and decoupled Hamiltonians. In the decoupled A control, the locked instrument can still release through within-left dynamics because the meter has left support. The POVM comparison uses the same modes and may require a more general accessible measurement than energy spectroscopy. Gate or instrument costs for these POVMs are outside the simulation. The controls show no QET binding advantage and no physical extraction advantage from the calibrated pulse.

Model III gives voluntary probabilities (0.95, 0) and forced correctness 0.9522998 on the admitted SYK input. Its private preparation record supplies the link and the mismatched input is refused. Model II plus a real randomized Pedersen commitment accepts the valid voluntary value with probability 0.95 and returns the opposite value with probability 0.9522998 in the alternate autonomous branch. This classical control assumes discrete-log binding. Forced recovery has no access to the commitment randomness. A proof would have to link the physical input to the classical commitment, in addition to establishing a valid classical opening.

A positive protected-custody timing control uses the fixed forced decoder itself as the voluntary verification operator at the release clock. Then E equals F for every announcement, so ε=0 and the binding bound holds against arbitrary deposited states and external purifications, including at 1,000 copies. With the SYK reference this gives the reported ≥0.95 late correctness while retaining the earlier passive lock. The control provides no distinct early voluntary opening. For that feature, the minimal mathematical condition for the target is a link between accepted early effects and the later forced effects on the allowed preparation space. A physically verifiable preparation relation or certified custody can supply such a link. The tested failure does not establish that an apparatus must know the secret in every possible construction.

### Answers to the nine research questions

1. Protected custody suffices for the identical-readout control at release. The tested genuinely early opening architectures fail.
2. The operator inequalities give exact single-copy inconsistency and explicit two-copy bounds over the full allowed state space for the fixed spectral cases.
3. Steering keeps the unconditional deposit fixed and can give high same-strategy binding violation. It cannot evade a valid pointwise operator inequality.
4. A consistency-aware POVM can attain honest completeness. The certificates exclude the 0.025 target at the tested early operating point.
5. Accessible trace distance gives a completeness-binding obstruction when the opposite declaration uses an indistinguishable message-conditioned record. The record must include the message actually available to Alice.
6. The reference QET outcome helps pairwise discrimination in A, while relabeling and steering leave the consistency target unmet. D has exactly pad-blind QET marginals.
7. The two-instance affine-count result composes exactly. At 1,000 copies the early architectures have explicit product lower bounds on cheating, and the same-readout control has an exact guarantee.
8. A distinct early opening needs a verifiable relation between accepted evidence and the future physical pad. Ideal certification supplies it in this experiment. Protected custody supplies fixed evolution.
9. The failures are structural for D with QET-only access and for A at preparation under label flipping. The trace-distance argument extends to the stated class of record-indistinguishable protocols. It leaves protocols with additional verifiable opening resources open.

## Reproduction and references

Install the existing scientific dependencies and CVXPY with SCS, then run `python -m experiments.experiment_012_operator_consistency` and `python -m unittest discover -q`. The metadata lists the row counts and reference clocks. The spectra, steering and frontier keys locate the relevant arrays in `experiment_012_certificates.npz`. Fresh Pedersen randomness changes public commitment values on reruns.

The largest general physical validation residual was 7.327472e-15. For the numerical inequalities use the per-row solver status and repaired primal-dual values. These are finite-precision certificates evaluated on the assembled operators.

The purification construction follows Hughston, Jozsa and Wootters. The finite probe is a restricted strategy-discrimination calculation in the sense of Gutoski and Watrous. [Ensemble decompositions](https://doi.org/10.1016/0375-9601(93)90880-9) · [Quantum strategies](https://arxiv.org/abs/quant-ph/0611234)
