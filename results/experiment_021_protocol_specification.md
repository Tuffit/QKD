# Experiment 021 — Masked admission protocol specification

## Properties and security games

| Property | Experiment 021 claim |
|---|---|
| Honest completeness | Probability one for exact prepared words, paused loading, ideal readout and honest execution. |
| Forced recoverability | Candidate search by an honest receiver at the physical mirror clock, with a bound on joint acceptance and absence of a valid candidate under the stated model. |
| Voluntary/forced consistency | Both routes validate against the same authenticated preimage commitment. Distinct validated preimages are a binding event. Voluntary disclosure here is classical and leaves QET integration to Experiment 022. |
| Early hiding | Pairwise physical certificate for honest Alice, against a malicious Bob with joint adaptive even boundary access, composed with an ideal or independently justified classical layer. |
| Physical immutability | An assumption on authenticated routing, custody, link control and access after deposit. |
| Admission soundness | Per-batch joint probability bound for malicious Alice and honest receiver, including classical aborts. |

The threat games treat the other party as honest. A Bob who destroys his outputs can prevent his own later forced recovery.

## Hardware and timing

Use the independent number-conserving PST chains of Experiments 018 and 020, with two rails per cell, nearest-neighbor protected hopping and an even occupation readout. Primary architectures are the uncoded 257-bit preimage and Experiment 020's shortened extended Hamming encoding at length 64. Reuse its coupling, code, payload and decoder conventions.

1. The router securely initializes or verifies protected vacuum away from each designated source. Load the candidate deposits with the transport links inactive. Alice can supply arbitrary quantum inputs to her source interfaces in the soundness game.
2. Create batch and register identifiers, bind the physical routes to them, lock all receipts and the common-preimage relation, and transfer custody of all deposits. After transfer Alice has no quantum or physical access to any retained register. No inter-register interior links or secret-dependent side interfaces are available.
3. Draw a single authenticated uniform size-$a$ subset, independently of all deposits and classical information. The challenge supervisor enforces one draw and one role per identifier, including against a malicious receiver. Challenge randomness is outside Alice's control. An aborted batch cannot be rechallenged.
4. Sacrificial source access is gated by that challenge. Perform both-rail source readout for each expected symbol, verify its exact expected value and check trusted vacuum or perform the separate full vacuum verification. Correct total particle parity follows from the exact pattern. Detach or destroy the audited registers.
5. Deliver and check the allowed openings before accepting. Set the protected clock after acceptance in the paused model. If a receiver is allowed to begin observing earlier, all subsequent boundaries, memory, classical messages and permitted observations belong to its transcript.
6. At the authenticated clock, the honest receiver measures terminal occupations and runs the fixed Experiment 020 decoder. Independent output interfaces and the product-effect assumption enter the noisy soundness game. The early-hiding game permits Bob arbitrary joint and adaptive even controls over output boundaries, constrained by the protected link norms.

For scalar residual transport $H(t)=s(t)H_0$, $0\le s(t)\le1$, the elapsed effective clock is $u(t)=\int s(t')\,dt'$. The normal load, audit and hold windows all contribute. The certificate's origin is the actual protected preparation. A later local register time label cannot remove accrued transport. The certificate for a nonuniform or parasitic coupling requires independently certified interaction envelopes. The numerical loading sweep reports leakage and undisturbed honest survival for the scalar model. If coupling is active before the audit, the original source projector and forced clock require separate calibration or must be applied to the appropriate evolved state. The ideal soundness statement uses paused transport during admission.

## Receipts, openings and decoding

Let $w=m\parallel r$ be the complete preimage. For each identifier $i$, draw $d_i$ uniformly and independently and set $y_i=w\oplus d_i$. Load the public physical codeword $c(y_i)$. Fix the main commitment $C$, both labels for every identifier and a verified all-register statement before the challenge. The relation asserts $y_i\oplus d_i=w$ for every $i$ and validity of $w$ against $C$. The challenge follows after the physical lock and after this classical freeze. Learning the challenge may not alter the effect associated with any identifier.

| Audit role | Public opening | Physical access |
|---|---|---|
| Sacrificed | Authenticated $y_i$ only | Expected-codeword source audit, then removal. |
| Retained | Authenticated $d_i$ only | Output boundary only, with protected source and interior. |

Absent, false or swapped required openings prevent completion. The guard denies conflicting or repeated requests, and sacrificial register failures abort. The router enforces physical identifier integrity. The Python transcript guard authenticates the classical fixture. The admission verifier accepts when every required opening and physical check passes. Bob then holds every mask required for forced decoding. The voluntary path verifies an intentional Alice disclosure of $w$ against the same $C$.

At forced opening, decode each retained terminal word to a candidate $\widehat y_i$ or mark it an erasure. Form $w_i=\widehat y_i\oplus d_i$ and verify it against $C$. Search every retained candidate. One distinct validated preimage is a success, zero means failed recovery, and two or more distinct validated preimages signal a binding failure. A concrete verifier must be able to validate using the candidate and already available public data, including any opening witness required by its verification algorithm. If needed, encode that witness in the recovered preimage and count its physical cost. The budget here uses 257 bits in total.

The SHA-256 fixture uses a versioned protocol domain, separate role domains, batch and identifier strings with explicit length framing, and Experiment 020's canonical bit-length-prefixed payload. It exposes deterministic digests and verifies the plaintext all-label relation offline. The relation verdict supplied to the public guard is a simulation input. The fixture checks integrity and failure paths. Its deterministic digests reveal information about the inputs, and its offline relation check supplies no cryptographic proof.

The ideal classical functionality privately fixes one globally consistent classical tuple before releasing the challenge, including its association with the quantum deposit, and exposes only secret-independent handles, the validity result and the allowed openings. Preimage validation is supplied through the permitted voluntary and forced opening interfaces. Giving Bob unrestricted public verification queries before release would distinguish two known candidate preimages whenever exactly one validates. Perfect transcript hiding for the *entire preimage*, including its opening witness, cannot coexist with that query interface and unique acceptance. For a concrete construction targeting message hiding, explicitly model the random opening witness, the early verification interface, the target preimage distribution and any computational restriction. Deterministic hashing with an unspecified “high-entropy” nonce supplies no hiding proof here.

A concrete replacement needs quantum binding to the authenticated claim, selective-opening hiding for the vector of correlated commitments and the relation proof with quantum side information, a quantum-sound proof with the necessary zero-knowledge property, and a fixed-label or extraction argument that preserves the joint depot state up to a quantified error. Concrete implementations would also have to account for unique validated preimages, or adjust the conflict rule and theorem to binding at the message level. Ordinary binding alone does not justify a quantum rewinding or extraction step. Collapsing or extractable constructions can be examined against a precise ideal interface. Their security properties must imply the full composition. [Watrous, Zero-Knowledge against Quantum Attacks](https://arxiv.org/abs/quant-ph/0511020) · [Zhandry, New Constructions of Collapsing Hashes](https://eprint.iacr.org/2022/678)

## Complete transcript and physical distance

Fix an authenticated $S$. The vector $(y_S,d_{\bar S})$ is uniform independently of $w$, by an XOR bijection on the independently sampled masks. In the ideal model the accompanying public information is independent given these messages. Conditional on this transcript and an honest preimage, all input chains on sacrificed registers have the same initial state between the two hypotheses. The other chains are products at fixed retained mask values. Logical symbols and words can be correlated through the shared preimage. The hybrid uses conditional physical preparation and does not assume logical independence.

For two hypotheses $w,w'$, let

$$
h=\sum_{j\notin S}d_H\big(c(w\oplus d_j),c(w'\oplus d_j)\big)\le (K-a)H_c ,
$$

where $H_c$ is the code diameter. Apply the Experiment 020 hybrid uniformly over common Bob strategies arising from the complete permitted transcript. The sacrificed devices and private memory can be included in the hybrid environment. The retained interiors and output link constraints still apply. Equivalently, the initial transcript can be sampled independently of $w$ as side information and its disclosures deferred to the prescribed times. Full physical and classical distance in this ideal model is at most $\min(1,h\,\delta_{L-1}(t))$, averaged over masks or bounded uniformly by the diameter. For identical engineered rails $\delta_{L-1}(t)=\min(1,2(\omega t)^{L-1})$ in the archived units. For the passive endpoints alone the exact pair distance is $1-(1-p(t))^h$ with $p(t)=\sin^{2(L-1)}(\omega t)$. In a binary equal-prior comparison the guessing advantage is half the trace distance. Before challenge, a conservative certificate uses $K H_c$ if none of the eventual reveals is used. Unopened ideal masks make the ensemble independent of the preimage before disclosures. The conservative bound accounts for earlier boundary history when later masks or a selected transcript become available. Results at a fixed effective clock count earlier evolution inclusive of loading.

If a concrete classical simulator gives a quantum distinguishing error $\delta_{\mathrm{cl}}$, compose it with the physical guarantee using a hybrid reduction in the same distinguishing metric. A simulator error specified per hypothesis may contribute twice that error to a pairwise comparison. Absence of an early opening, authentic challenge selection and valid scheduling are part of this analysis. Include an abort flag in the unconditioned transcript if acceptance depends on Bob's early observations. Postselection on acceptance can amplify distinguishability and requires a separate analysis using acceptance probabilities. An unmasked audit reveals $w$ directly. The deterministic SHA fixture can distinguish two known preimages at classical total variation one. The numerical physical curves describe a separate, ideal-disclosure or incremental physical analysis.

See the [soundness proof](experiment_021_soundness_theorem.md) for the fixed-label quantum bound and noisy-effect assumptions, and the [Experiment 020 hiding proof](experiment_020_theorem.md) for the retained-chain hybrid.
