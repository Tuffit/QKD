# Experiment 024 | What transfers to Experiment 022

## Start of the guarantee

For the archived paused schedule, the first stage using the **retained-register** budget is after the authenticated challenge, authorized selective openings and audit, once the audited registers are retired, the retained set is fixed and protected transport starts. Initial exposure is zero. Earlier privacy depends on the ideal classical interface, honest preparations, protected custody and the pause. The shorter proof for $R=3$ does not cover an earlier period of transport while all eight registers may still matter. Count any actual exposure from preparation. An unknown pre-start channel has no numerical budget here.

## Substitution in the ideal theorem

Use the [022 theorem](experiment_022_security_theorem.md) with its [assumptions](experiment_022_assumptions.md). For each fixed challenge $S$ couple the public openings $(y_S,d_{\bar S})$ identically between the two hypotheses. For $y_i=w\oplus d_i$ this vector is uniform under independent uniform masks. The authenticated ideal handles reveal no extra information. Challenge randomness and label assignments are fixed consistently with the protocol. Coupling the authorized data in advance does not permit early delivery. Do not identify arbitrary strategy-generated observations across the two hypotheses.

Given the coupled data and a complete hypothesis, the sacrificed source labels coincide. Treat any authorized access to those registers, their residual records and the entire receiver lab as common auxiliary input and common processing. Each retained register is a product over known encoded symbols with vacuum elsewhere. Across retained registers this product holds **conditional** on the hypothesis and reveal data. The code need not have independent bits. For each changed chain all other chains are a common initial exterior in the corresponding hybrid. Bob can address them jointly at every allowed time.

For code diameter $H_c$, the number of differing factors is at most $M=(K-a)H_c$. The uncoded length and diameter are both 257. For a four-bit block the four checks are the XORs of triples. The all-ones difference gives eight differing positions. The one-bit tail pads three zeros for parity computation, transmits one data position and four checks, and a difference flips four positions. Thus the Hamming code has length $64\cdot8+5=517$ and diameter $64\cdot8+4=516$. Linearity makes this diameter attainable with the same preimage difference for every common mask. The three retained Hamming registers contain 1,551 chains of which at most 1,548 change.

Insert the [024 theorem](experiment_024_theorem.md) for the physical step of each conditional comparison. Convexity, or direct sums over the coupled data, preserve any uniform bound. In particular each of $2ME_L$, $2M\sinh^2(2E_L)$ and $4ME_L^2$ capped at one can replace the 018 term. The strongest of these gives
$$
D_{\rm ideal\ view}(t)\le\min\{1,4(K-a)H_c E_L(t)^2\}
$$
up to an intentional valid voluntary disclosure, with the entire allowed early transcript and accept-or-abort flag retained. At target 0.02 this implies equal-prior guessing probability at most 0.51. For an event with positive probabilities $p,q$, a conditional guarantee may cost a factor $1/\min(p,q)$ by block trace norm and the triangle inequality. No lower bound on acceptance against a malicious receiver is automatic.

A concrete interactive implementation needs its own joint-view simulation error for each hypothesis, including timing, side information and any real early verification interface. Sum both errors with the physical term for statistical composition, counting an already pairwise error once. A computational simulation would support only the corresponding efficient distinguishing statement under its own hypotheses. New physical couplings, unknown initial environments, interior access, noisy links, a forward-running preparation clock or unverified custody require a separate analysis.

## Guaranteed physical time

All percentages below use $T_{\rm release}=32\pi$. Values are truncated downward for guaranteed durations. The [integrated intervals](experiment_024_integrated.csv) contain the full directed endpoints.

| Configuration | Old time | Integral time | Dyson time | Fixed-occupation time | Fixed-occupation coverage |
|---|---:|---:|---:|---:|---:|
| A, uncoded | 53.531286 | 63.360218 | 72.230890 | 72.980427 | 72.594974% |
| B, Hamming | 52.942282 | 62.303263 | 71.498950 | 72.226757 | 71.845284% |

The [probe](experiment_024_adversarial_model.md) uses the ordered candidate rail labels on the differing chains. In the ideal full-preimage pair game these are inferable from the two candidate preimages and the retained masks when disclosed before transport. The all-ones difference attains the tabulated budgets. Thus the upper limits on the hiding window apply to those pairs under this access schedule. They should not be exported to a game with unknown candidate randomizers or late mask delivery. The upper **distance** bounds remain valid with less receiver information.

## Unchanged conclusions

| Property | Effect of this work |
|---|---|
| Honest-deposit physical hiding | Longer certified exposure at fixed distance and unchanged access. |
| Honest scheduled recovery | Same mirror at $32\pi$ and same decoder. The guarantee does not force a disruptive receiver to recover. |
| Admission soundness | Same joint accept-and-failed-recovery bound $1/\binom85=1/56$ in the separate malicious-depositor game. Conditional failure can still reach one. |
| Voluntary versus forced consistency | Still depends on authenticated unique complete preimages, custody and verification. |
| Cryptographic transcript hiding | No change to the classical assumptions, simulator requirements or actual public interface. |
| Computational time-lock security | No new hardness or sequential-work statement. Timing depends on a protected physical interface. |

The improvement is a theorem about the same device. The release schedule, archived implementation and archived results remain unchanged.
