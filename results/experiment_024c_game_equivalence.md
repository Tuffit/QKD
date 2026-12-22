# 024C D | Decision games under a fixed physical interface

**VERIFIED for the ideal finite games as specified. CONDITIONALLY VERIFIED for their operational closure.** The value is the supremum of the decision bias for equal priors. This audit matches probabilities of a final decision, without assuming equality of intermediate lab states. The value of each optimum remains unknown.

## Assumptions

There are finitely many independent open rails with the same nearest-neighbor exchange couplings in the spin and hopping descriptions. Every free interval conserves total occupation on each rail. At the start each hypothesis is a classical occupation input with terminal vacuum, or a classical mixture of such inputs. The same private state and side information are available in each comparison, with no initial coherent entanglement to the protected system. Protected modes precede the terminal modes in Q, and the terminals are ordered by rail. The laboratory can use arbitrarily large finite additional memory and instantaneous controls at the allowed times. Measurements may be dilated. All final tests may deposit a classical result into a neutral register. F allows all physically even joint lab operations and a private fermion initially in a definite parity state. Q and S allow the entire ordinary terminal tensor algebra.

## F and Q

For F to Q order all protected modes first. Every even lab product cancels the protected parity strings, leaving identity on the protected factors. Mixed physical states and joint instruments can be dilated with parity labels. The accessible marginal of an even global density operator commutes with accessible parity, so its optimal binary sign test can be taken even. Thus Q can reproduce F's decisions.

For the other direction include Q's memory among neutral factors. Let $P$ be parity of all transport modes. Adjoin one private fermion with parity $Z$ in $|0\rangle$. For a matrix $A$ write $A_e=(A+PAP)/2$, $A_o=(A-PAP)/2$. The map
$$
A\longmapsto A_e\otimes I + A_o\otimes X
$$
preserves adjoints and products by the even/odd multiplication table. The image commutes with $P\otimes Z$ and unitaries remain unitary. On a terminal operation grading by $P$ reduces to terminal grading. The image is identity on all protected factors, with even total lab parity, so is an allowed local fermionic matrix in protected-first order. No isolated odd physical gate is invoked. Drift is unchanged. Purify the rule and include its final decision in the circuit. A neutral outcome effect $C$ is unchanged. For the complete circuit $V$, contracting the private vacuum in the lifted Heisenberg effect gives $(V^* C V)_e$. Its expectation equals that of $V^* C V$ against the initial parity-invariant state. This proves both inequalities for the decision bias, including outcome-dependent protocols.

## Q and S by accounting at the lab operations

This derivation tracks changes **at the lab gates**. The archive accounts for the boundary wires at the free drifts. Let $e$ be a protected occupation string, $p$ its vector of rail parities and $x$ the bit vector on the terminals. Moving from order by complete rail to all protected modes followed by terminals gives a diagonal sign at fixed physical site labels,
$$
D(e,x)=d(e)(-1)^{\phi(x,p)},\qquad
\phi(x,p)=\sum_{i<j}x_i p_j\pmod 2.
$$
Every inversion with two occupied modes contributes a minus sign. Protected-protected inversions give $d(e)$. A terminal on rail $i$ crosses all later protected rails, giving $\phi$. In complete-rail order a hop is adjacent, so $U_Q=D U_S D$ on each free interval. This identity by itself says nothing about the terminal control algebra.

Conjugate the entire Q circuit by $D$. Initial density and a final neutral decision effect are unchanged. In the new frame the drift is S. A lab transition $x\to y$ at fixed $e$ acquires sign $(-1)^{\phi(x\oplus y,p)}$, since $d(e)^2=1$. This sign appears to require protected information.

For one fixed input component let $p_0$ be its initial protected charge. Let $w$ be the accumulated XOR of all *previous lab changes* $x\oplus y$, initialized to zero. The wire conservation law before a gate gives $p\oplus x=p_0\oplus w$. Thus its extra exponent splits into
$$
\phi(x\oplus y,p_0)+\phi(x\oplus y,w\oplus x).
$$
The first parts sum to $\phi(w_{\rm end},p_0)$. At fixed final protected and terminal basis strings $w_{\rm end}=p_{\rm end}\oplus x_{\rm end}\oplus p_0$. This phase cancels between the two amplitudes of every contribution to the final neutral reduced density matrix. The controller never needs to know $p_0$.

The second part is implemented on a private coherent bit vector. In each gate, change basis from $w$ to $c=w\oplus x$, apply the diagonal sign $(-1)^{\phi(x,c)}$, apply the original lab matrix without touching $c$, reapply the sign using the output $y$, and undo the basis change. The new register is $w\oplus x\oplus y$. The two signs supply exactly the second exponent. This conjugation preserves unitary or instrument normalization. The extra register has a unique value for every fixed pair of final transport strings and input component. Discarding it after the neutral decision therefore removes no contributing interference. Nothing needs to be inserted between lab operations. The reverse simulation is identical because $D^2=I$ and both free dynamics conserve the same charges.

This proves equality for each fixed finite schedule with the same opportunities for initial and final actions. A final arbitrary effect can be written to a neutral bit before tracing the terminals. In a schedule without an initial action no such action is required by this argument. Intermediate classical histories can be kept coherently and copied, then dephased in the same way at the end. The construction works simultaneously for all basis components, hence for classical mixtures and both alternatives. It need not reproduce coherences between different initial charge vectors.

## Independent checks and limitations

[Independent trials](experiment_024c_circuits.csv) construct both physical matrices by occupation transitions and direct sparse exponential action. They compare neutral density matrices separately in every history, in both directions. For F the private mode is evaluated in the two $X$-eigenbasis components, without imposing parity restrictions on Q's raw instruments. The largest sum of half trace-norm discrepancies was below $4.4\times10^{-16}$. The equality proof, not that tolerance, establishes the optimized identity.

Apply the [pulse approximation](experiment_024c_physical_certificate.md) separately to each finite-dimensional strategy, then take limits of decision probabilities. This step uses unrestricted extra memory and the stipulated class of well-defined controls. It does not require uniform convergence over all controls. Fixed gate speeds, pre-existing coherent protected correlations, drift that changes individual rail charge, or a different terminal algebra require new arguments. **A–C are independent of D.** Each model admits its own physical reduction.
