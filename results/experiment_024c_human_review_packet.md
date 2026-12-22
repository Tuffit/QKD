# Human review packet | Experiment 024C

**Review decision.** The following mathematical core is ready for independent review. The tighter early-opening endpoint claim is outside the verified packet. The requested human decision is whether the hypotheses below are both sufficient mathematically and faithful to the intended apparatus. This document assumes no familiarity with the experiment numbering.

## Setting and dependencies

Two classical alternatives have equal priors. The distinguishing bias is $D=\|\sigma_0-\sigma_1\|_1/2$, with $\sigma$ the complete terminal, private-memory and record state at deadline $t$. Maximizing over common receiver rules gives $D_*(t)$. An earlier decision may be retained. Restrict the inputs to honest occupation products, possibly conditioned on common classical data. The only exposed physical qubits are the terminal pair on each chain. Private initial data are independent of the choice. Controls may be adaptive, joint and non-number-conserving, with unbounded finite memory and arbitrarily many finite intervention times. Assume finite-dimensional dynamics with integrable generators on each interval, including operational limits of attainable decision probabilities.

The chain result B uses the abstract result A. Composition C uses B. Model equivalence D has a separate proof. The duration guarantee uses B and C plus integral arithmetic. The scaling result additionally uses passive readout. The fixed-schedule SDP is an independent finite experiment.

## A. Reduced change from a fixed source

**Claim.** Put $Bv=|a\rangle\otimes v$, with $\|a\|=1$ and arbitrary exterior density $\rho$. In a common reference picture let $iU'=G U$, $U(0)=1$, $G=G^*$ norm-integrable and $B^*GB=0$ almost everywhere. Set $F=\int\|GB\|$. After discarding the source and applying a common exterior channel the distance to the unperturbed output is at most $F^2$.

**Proof.** Unitarity follows by differentiating $U^*U$. Integrating $\partial_s U(t,s)=iU(t,s)G(s)$ puts the input column next to $G$ and gives $\|(U-I)B\|\le F$. With $K=B^*UB$ we have $iK'=B^*G(U-I)B$, so $\|K-I\|\le\int F\,dF=F^2/2$ by Hermiticity. The reduced state is $K\rho K^*+Q$ with $Q$ the sum of the other orthogonal source-output blocks, hence positive. Contractivity of $K$ bounds $\|K\rho K^*-\rho\|_1$ by $2\|K-I\|$. Trace conservation bounds $\operatorname{Tr}Q$ by the same quantity. Adding, halving and applying channel contractivity proves the result. The argument already includes mixed states and spectators.

**Check.** An arbitrary isometry can rotate the exterior at time zero. Zero residual interaction cannot then bound distance to the original exterior. Is the comparison channel specified on the entire complement, with the fixed tensor embedding stated explicitly?

## B. One chain

**Claim.** Two uncoupled XY rails of length $L\ge2$ have bonds $J_j=\omega\sqrt{j(L-j)}$ multiplying the excitation exchange. Only $|10\rangle,|01\rangle$ at cell one change, with vacuum elsewhere. For $d=L-1$, let $h$ be the one-rail hopping matrix on $1,\ldots,d$ and $E=|J_d|\int_0^t|[e^{-ihs/\hbar}]_{d1}|ds/\hbar$. Then $D_*\le\min(1,4E^2)$.

**Proof.** Each rail bond has eigenvalues $0,0,\pm J_j$ and both extrema add. Remove the last bridge and transform by the isolated protected evolution. It commutes with the whole lab. Separately on each rail define $a_j=(\prod_{k=j+1}^d Z_k)|0\rangle\langle1|_j$ with $Z=I-2n$. The single crossing yields CAR on the rail, different rails commute, and neighboring strings cancel in hopping. The bare endpoint $a_d$ evolves by the last row of $e^{-ihs/\hbar}$ from the annihilator commutator. Every $a_j$ for $j>1$ omits cell one. Removing the two source terms and their adjoints therefore leaves $I_A\otimes H_R(s)$ including all lab controls. A source term can only remove the occupied rail or fill the other. The orthogonal outputs $|00\rangle,|11\rangle$ imply zero source diagonal and column norm at most $\sqrt2|J_df|/\hbar$. Apply A to both hypotheses. Restore the exterior reference before reducing to Bob. Each reference distance is at most $2E^2$.

In the protected-first CAR representation, source strings occur in pairs in each nonsource hopping and cancel. The source column has the same norm. Even fermionic lab operations extend by identity, as do ordinary terminal tensor operations in the corresponding qubit matrix model. No parity rule was imposed on the physical XY receiver.

**Check.** A source-controlled reference can commute with source parity yet distinguish the inputs even when the residual is zero. Is any source occupation present in the real device's control or timing channel?

## C. Joint access and closure

**Claim.** For physically independent protected chains with conditional product inputs the bound is $\min(1,4\sum_{i\in\mathcal D} E_i^2)$ for the set of differing symbols.

**Proof.** Fix common data and the entire strategy. Change one symbol at a time. In each comparison the rest of the preparation is common and belongs to the reference of B, including all other devices and joint lab memory. Triangle inequality, then convexity over coupled classical data, then the supremum prove the claim. Dilate instruments by stacking their Kraus maps with orthogonal labels and copying outcomes into retained records. Feedback is then one common controlled unitary. Reference pulses cancel in the residual evolution. For integrable local drives approximate in integrated norm by step functions and alternate short drifts and lab pulses on each constant piece. Duhamel controls the first error. The second vanishes with the mesh by the unitary product formula. Uniform inequalities survive convergent decision probabilities.

**Check.** Single-site marginals can all agree when joint classical supports are disjoint. Can the complete public transcript really be coupled without postselection? Does every modeled continuous control arise as a local conjugation or such an operational limit?

## D. Decision equality

**Claim.** For the independent nearest-neighbor exchange rails of B and their equivalent hopping matrices in whole-rail order, the optimum agrees across F (even fermionic lab), Q (protected-first CAR matrices with ordinary terminal lab), and S (local spins). Require a basis preparation or a classical mixture, vacuum terminals, the same intervention times, arbitrary finite private memory, a private fermion available in F and a final neutral decision.

**Proof.** F embeds in Q by the cancellation of the protected strings on even lab products. Conversely grade by total transport parity and replace each Q matrix $V$ by $V_e\otimes I+V_o\otimes X$ with an additional private fermion. This even representation preserves products, adjoints, localized gates and free drifts. Contracting its vacuum keeps the even part of the final neutral decision effect. The initial state is parity invariant, so probabilities agree.

Reordering complete rails to protected-first multiplies occupation states by $d(e)(-1)^{\phi(x,p)}$ with protected string $e$, protected rail parities $p$, terminal bits $x$, and $\phi(x,p)=\sum_{i<j}x_i p_j\bmod2$. The protected-only sign $d$ cancels across a lab gate. In the reordered frame a transition $x\to y$ requires exponent $\phi(x\oplus y,p)$. Write $p=p_0\oplus w\oplus x$ where $w$ accumulates lab bit changes and $p_0$ is initial protected charge. The known part is implemented coherently by conjugating the gate with the label change $w\mapsto w\oplus x$ and diagonal sign $\phi(x,w\oplus x)$, undoing both on the output. The remaining sum $\phi(w_{\rm end},p_0)$ depends only on the final transport string for fixed input. It cancels after tracing transport, and the extra register has a unique value on those same paths. Signs are self-inverse, giving both directions. Include the final test before discarding transport. Extend by C's limit argument.

**Check.** The assertion concerns decision probabilities after simulation. Using the same untransformed gate in each model can give different results. Which rail charges are conserved in each free interval? Are arbitrary new memory and coherent outcome dilation truly allowed? Initial charge superpositions need a separate argument.

## Fixed-size scaling

**Claim and proof.** Fix $L\ge2$, $M\ge1$ actual differences in an ordered pair of product inputs, and $\omega\ne0$. The full one-body generator is $2\omega S_x$ by its ladder coefficients. Each of $d$ spins flips with amplitude $-i\sin x$ for $x=|\omega|t/\hbar$ up to a harmless sign. At each differing terminal the vacuum probabilities coincide and the two occupied outputs are orthogonal. The probability of at least one occupied output gives the exact passive distance $1-(1-\sin^{2d}x)^M$. The shortest cut path has $d-1$ steps and the next possible terms require at least two more. Integrating with $\prod_j |J_j|=|\omega|^d d!$ gives $E=x^d+O(x^{d+2})$. By B and C the ratio $D_*/x^{2d}$ has liminf at least $M$ and limsup at most $4M$. This establishes $\Theta(t^{2d})$.

**Check.** An upper budget alone cannot justify the lower estimate. Are all counted differences fixed in the pair being compared? A limiting coefficient and uniformity in either size parameter are unknown.

## One-sided duration guarantees

**Claim.** For $L=64,\hbar=g_{\max}=1$ the complete link norm gives $\omega=1/64$. The certified distance-0.02 prefixes are **72.9804279007** and **72.2267578226** for budgets 771 and 1548. The application assumes three retained registers with respective per-register diameters 257 and 516, a protected start time, retired audit systems and common disclosures. These are inputs to the physical calculation.

**Proof and check.** Strip the hopping phase from the forward amplitude. Duhamel at the last bridge gives the full transfer amplitude $a=\sin^d x$ as the convolution of the stripped cut flux $y$ with the full return amplitude $c=\cos^d x$. Differentiating gives $y=a'+(-c')*y$. Through $32\pi$ the forcing and kernel are nonnegative. The iterated series converges by the factorial bound on ordered integration volumes. Hence $E=\int y$. The cut Hamiltonian norm is at most one by row sums. Termwise integration of its degree-384 exponential series has error at most $t^{386}/386!$ by the unitary Taylor remainder. At the two displayed times upper enclosures for $E$ are respectively 0.00254658286849076445 and 0.00179721288672389888 by monotonicity and rational evaluation just above each time. Squaring and multiplying by $4M$ proves the two inequalities. Does the device preserve the same coupling normalization and clock? The sign proof stops at the first mirror. A failure of the sufficient inequality at a later time would leave the true optimum open.

## Fixed-schedule certificate

**Claim.** With $L=2,\omega=1/2,\hbar=1$, terminal vacuum, no initial action, one midpoint operation and a final decision, the independently tested dual caps rounded up are 0.0880430, 0.3181612 and 0.8474253 at deadlines 0.5, 1 and 2. These are independent of A–C.

**Proof and check.** Order the unnormalized process wires as final output $Y$, returned input $X$ and initial output $I$. Each has dimension four. A positive binary tester effect $T$ is bounded by $1_Y\otimes H$ with $H\ge0$ and $\operatorname{Tr}_X H=1_I$ by isometric normalization. Write $\Delta$ for the difference of the two process matrices. If $Z\ge0$, $Z\ge\Delta$ and $\operatorname{Tr}_Y Z\le 1_X\otimes W$, pairing in sequence gives
$$
\operatorname{Tr}(\Delta T)\le\operatorname{Tr}(ZT)\le\operatorname{Tr}[(\operatorname{Tr}_Y Z)H]\le\operatorname{Tr}W.
$$
The true process uses two exchange rotations with angle $t/4$. Rounding the difference to units of $2^{-42}$ after evaluating trigonometric functions to within $2^{-89}$ costs under 65 such units in spectral norm by entrywise bounds in dimension 64. Subtract that reserve times identity in the domination test. Integer leading principal minors then certify the displayed caps. Newly constructed primal points pass exact checks despite solver warnings. Raw archived primal arrays are absent. Two negative floating gaps contradict exact joint feasibility if taken literally. Are the input wire, schedule and reserve consistent with the intended optimization? Additional intervention times enlarge the feasible set and require separate upper bounds.

**Decisions for reviewers.** Check the tensor reference, rail-charge assumptions, schedule and integer reserves. Keep the tighter upper limits on hiding duration out of the independently established claims until separately reviewed. The results do not establish security of a classical transcript, a physical implementation or the complete commitment protocol.
