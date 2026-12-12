# Experiment 013 — Preparation-key opening and direct escrow verification

**The local-key construction meets the honest milestones at seed 7. It fails both adversarial targets.** Revealing the key lets Bob test the deposit before release. The tested measurements do not authenticate which bit the later decoder will produce.

## Phase 0 — Experiment 012 audit

The standalone clarification derives the original collective lower bound of 0.883531287170025. At 1,000 preparations the cq trace distance has upper bound 0.018768517187031, the crossed acceptance has lower bound 0.931231482812969, and the fixed decoder recognizes the opposite physical preparation with probability 0.952299804357056. The old one-copy SDP primal and dual were also re-evaluated from the archive. The largest discrepancy was 3.33e-16 against the original 1e-8 validation tolerance.

## Protocol and physical access

Alice fixes public mask $c$ and independent public swaps $d_i$. A claimed secret $m$ means logical pad $b=m\oplus c$. On each composite trial she measures the QET rail, keeps outcome $k$, independently draws a uniform unitary key $j$, and prepares physical pad $x=b\oplus d_i\oplus k$. The opening key byte is $2j+k$. Protected custody prevents late operations on the deposited rails. Alice can still choose a classical opening after commitment and measure an external purification.

At $Jt/\hbar=0.575$ Bob uses the claimed secret and key to select a measurement on the deposit. At forced release the same original deposit evolves under the public Hamiltonian, with no new message. Bob uses frozen local votes, takes their parity, corrects $d_i$, and computes a majority with fair ties. He uses the public mask to recover the secret. Alternative branch probabilities are evaluated on the same initial state and transcript.

All cases use one 12-Majorana QET rail and one 16-Majorana pad rail per trial. At 1,000 trials the cost is 2,000 rail preparations. QET energy support comprises indices (4,5,6,7,8,9,10,11). Pad region I is (12,13,14,15), and region II in the access comparison grants the full right pad side. Collective verification uses the product of the indicated even algebras. The key does not grant additional modes or a global inverse evolution. The direct and expected-state measurements use the simulator to calculate a model effect and apply only its accessible embedding.

| Encoding | Preparation family | Frozen release vote |
|---|---|---|
| Existing (A) | Matched-support q0123 and b03, with the QET outcome as the preparation information | Reference parity decoder |
| Local keys (B) | Identity, b12 bilinear rotation, q0123 quartic rotation, or a noncommuting b12–b02 pair. Angle magnitude π/64 | Each local vote maximizes its minimum key or outcome score at the first release clock |
| Masked keys (B) | A π/4 rotation on the pad bilinear (12,14), with sign determined by physical pad XOR unitary key | Same key-blind minimax fit |
| Hash overlay (D) | Existing preparation and a salted commitment to the claimed secret and key bytes | Reference measurement with no salt or key |

The reference uses seed 7 in both rails. The 12-Majorana system uses η=0 and μ=0.3. The release rail uses η=0.9 and μ=0.08719280810474439. Matched quadratic and decoupled controls use the same initial state recipes and access. The SYK and decoupled release window is 4.475–5.575, and the quadratic window is 14.25–14.75.

## Honest operation and direct measurements

| Dynamics | Encoding | Passive upper through 0.575 | Worst voluntary | Forced, IID | Forced, worst full key |
|---|---|---:|---:|---:|---:|
| SYK | reference | 50.727% | 95.000% | 95.230% | 94.173% |
| SYK | local_keys | 50.768% | 95.000% | 95.272% | 95.051% |
| SYK | masked_keys | 50.592% | 95.000% | 91.270% | 90.651% |
| quadratic | reference | 50.004% | 95.000% | 96.013% | 96.013% |
| quadratic | local_keys | 50.004% | 95.000% | 96.064% | 95.906% |
| quadratic | masked_keys | 50.004% | 95.000% | 95.266% | 95.266% |
| decoupled | reference | 50.000% | 95.000% | 50.000% | 50.000% |
| decoupled | local_keys | 50.000% | 95.000% | 50.000% | 50.000% |
| decoupled | masked_keys | 50.000% | 95.000% | 50.000% | 50.000% |

The results distinguish IID honest keys, a fixed unitary key with the Born-weighted QET outcome averaged, and the stronger minimum over the full key including that outcome. All forced minima include both bits and every sampled point in the declared release window. The minimum single-trial vote gives a stochastic-domination bound on the majority for honest product preparations with any key string fixed independently of the public swap draws. This guarantee averages those draws. The worst key and clock are saved in the operating and held-out tables. The early-opening and fixed-release times are shared by these tests.

The verifier comparison (C) includes an expected-state eigenbasis test, a one-occupation measurement, the accessible Neyman–Pearson POVM, and a joint test that checks the QET outcome by energy spectroscopy and requires a pad test to pass. For a fixed outcome key, both honest and crossed bit hypotheses share the same normalized QET factor. Weighted partial trace of any joint effect gives an accessible pad effect with the same probabilities, so the optimal pad POVM reaches the joint pairwise optimum for those hypotheses. The QET check can distinguish some alternative outcome labels.

At 0.575 the existing pad-optimal verifier accepts a crossed physical bit with the same key at up to 0.9499375. After searching all valid substituted keys the opposite claim reaches 0.95. The joint energy check leaves a worst opposite acceptance of 0.9499692. Replacing the calibrated QET rotation with zero changes this comparison by at most 0. The ablation uses the same energy spectrum, same modes and identical completeness. No security-relevant QET advantage was measured.

## Full-space consistency and retained-reference attacks

For a fixed key $r$ let $E_{b,r}=U(t_{\rm open})^\dagger\iota(A_{b,r})U(t_{\rm open})$ and $F_b=U(t_{\rm release})^\dagger\iota(B_b)U(t_{\rm release})$. Both effects act at commitment. For the forced parity vote $F_0=Q\otimes P+(I-Q)\otimes(I-P)$, $F_1=I-F_0$, and the reject effect is zero. For an arbitrary fixed density, the gap is $[p_b-q_b]_+$. Maximizing it over all states and a fixed key gives $[\lambda_{\max}(E_{b,r}-F_b)]_+$. These are alternative experiments, with no assertion of jointly measurable outcomes.

For pad-only verification, a QET forced eigenvalue $a$ gives the pad block $E_P-[aP_b+(1-a)(I-P_b)]$. Its largest eigenvalue is convex in $a$, so the two extreme QET eigenvalues give the exact full-space maximum. This works for projective and fractional local votes and empty projector sectors. The spectral table includes witnesses on the entire 16,384-dimensional space. It allows states outside the honest span. The archive stores compact voluntary effects with a unitary and access specification for their pullback, plus forced rail factors and definite-parity eigenstates.

Alice can prepare an arbitrary density and retain a purification. For each claimed bit her instruments have subnormalized outputs $\sigma_{b,r}$ summing to that same density, including an abort outcome. Any pointwise inequality $E_{b,r}\preceq F_b+\epsilon I$ remains valid after steering. A deterministic message attains the maximum single-claim gap on its eigenstate. Binding uses two instruments and the same $\rho$, maximizing $p_0+p_1-1$. The saved SDP primal and dual bracket this optimum for the pad-only verifier family.

Flipping both the claimed bit and the QET outcome key leaves the expected pad state exactly unchanged, for every unitary key and time. The pad-only check therefore accepts this substituted key at the same probability as genuine opening. If Bob checks the outcome jointly, the crossed strategy can keep the genuine outcome instead. For masked rotations the cq calculation also tests a permutation of the unitary key that preserves its distribution and aligns the signed rotations.

At 1,000 composite trials, the independent-rail reference has consistency error at least **0.8835313** and binding violation at least **0.8812315**, even for arbitrary collective verification on both allowed algebras at 95% completeness. This is the fidelity bound of the actual announced-key record under a concrete opposite-bit strategy. Constant acceptance provides a feasible upper bound on the optimal consistency parameter. The interval does not locate the exact collective optimum.

| SYK encoding | Collective ε lower at 1,000 | Collective binding lower at 1,000 | One-copy steering binding interval, pad-only |
|---|---:|---:|---:|
| reference | 0.8835313 | 0.8812315 | [0.9999999972, 1.0000000000] |
| local_keys | 0.8827313 | 0.8800083 | [0.9999999963, 1.0000000000] |
| masked_keys | 0.8520088 | 0.8799108 | [0.9999999990, 1.0000000000] |

For two copies the 95%-calibrated count acceptance and the forced fair-tie majority are arithmetic means of local effects. The exact full-space spectral maximum composes for this fixed rule. The binding SDP composes by using the reduced instruments on each marginal for an upper bound. Independent optimal instruments attain that bound, with any abort mass reassigned to a permitted message. The dataset also fits genuinely collective two-copy Neyman–Pearson effects for selected key strings and evaluates a coherent two-pad deposit. The general 1,000-copy consistency optimization over correlated deposits and message strings remains unresolved. The product-fidelity impossibility and repeated-eigenstate attacks at that budget are separate valid lower bounds.

## Classical commitment, access and robustness

The hash overlay uses SHA3-256 with a fixed application domain, one bit byte, a two-byte big-endian key count, the fixed-width key bytes and 256 bits of fresh private salt. Classical binding assumes collision resistance. Hiding of this low-entropy message with a hidden salt uses a computational random-oracle-style assumption. The digest is a public transcript element under that assumption. With IID public swaps, an authentic hash to bit 0 accompanies an opposite physical preparation and gives voluntary acceptance 0.9487104 and forced opposite probability 0.9451753. The fixed-zero swap witness gives 0.9483943 and 0.984247. The alternate opening string fails the digest check. The forced branch has no salt and checks no commitment relation. [NIST SHA-3 standard](https://csrc.nist.gov/pubs/fips/202/final)

Passive hiding is computed from the mixture over all private outcomes and unitary keys with the public swaps included. Single-copy values are optimal on the specified even algebras. At 1,000 copies the reported passive fidelity upper bounds apply at sampled opening times. The standalone audit separately reproduces the earlier continuous reference certificate. At 0.575 the tested active pad pulse achieves guessing 0.5066567. The archived active controls remain in the table. Complete access to the actual deposit permits single-copy guessing 1 at preparation. The active tests give lower bounds only, and no general security against arbitrary interventions or access enlargement follows.

Both rails are regenerated for each of 20 held-out seeds (1301–1320). Preparation recipes and clocks remain fixed. Frozen effects are transplanted in the same Majorana basis, and recalibrated effects are re-fitted from the known Hamiltonian. No further clock or generator search is conducted. The existing and local-key families are compared under regions I and II. The masked family failed the reference SYK forced-key target and was excluded from the transfer sweep.

| Encoding | Pad access | Calibration | Passive passes | Worst-key forced passes | All honest passes |
|---|---|---|---:|---:|---:|
| reference | I | frozen | 8/20 | 0/20 | 0/20 |
| reference | I | recalibrated | 8/20 | 1/20 | 0/20 |
| reference | II | frozen | 0/20 | 0/20 | 0/20 |
| reference | II | recalibrated | 0/20 | 20/20 | 0/20 |
| local_keys | I | frozen | 8/20 | 0/20 | 0/20 |
| local_keys | I | recalibrated | 8/20 | 1/20 | 0/20 |
| local_keys | II | frozen | 0/20 | 0/20 | 0/20 |
| local_keys | II | recalibrated | 0/20 | 20/20 | 0/20 |

## Decision

A preparation key is enough to choose a direct early physical test. For the tested encodings its verification power is insufficient to certify the future output, and the local-key success on honest inputs coexists with large certified errors. Matched quadratic dynamics also permit honest autonomous release. The decoupled control has no useful release in the stated window. These observations do not establish resistance to fast-forwarding.

A distinct early opening requires a test or preparation certificate that links admissible early evidence to the later decoder. Protected custody fixes post-deposit evolution. A classical commitment authenticates the declared bytes under its computational assumptions. Neither feature establishes this physical link by itself. Proceed to cut-and-choose only with a concrete test of this relation whose soundness can be analyzed against correlated inputs. The current key checks do not supply such a test.

Regenerate the audit with `python -m experiments.experiment_013_audit` and the experiment with `python -m experiments.experiment_013_preparation_key`. Run `python -m unittest discover -q` for tests. The numerical outputs record solver gaps, exact spectral witnesses, access and resource limits. Digest values change because salts are fresh.
