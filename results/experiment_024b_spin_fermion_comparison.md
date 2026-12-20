# Experiment 024B | Which comparisons are exact?

The common upper bound and passive law follow from the [fixed-source theorem](experiment_024b_theorem.md). Equality of the optimized games needs another argument. It holds here for the ideal independent rails, a known vacuum outside the source, classical occupation inputs, the specified terminal factors and unrestricted finite private memory. The numerical optimum itself remains unknown.

| Model | Transport | Receiver algebra |
|---|---|---|
| F | Two hopping rails per chain in a common CAR algebra | Even operations on the combined terminal and private fermionic lab, with neutral systems |
| Q | Exact occupation matrices for F with every protected mode first, then every terminal, then private systems | Arbitrary operations on the terminal tensor factors and memory |
| S | Local XY exchange on each rail, ordinary tensor product between rails | Arbitrary operations on the terminal tensor factors and memory |

In Q the ordering within each protected chain is by cell then rail. A hop between positions $i<j$ has a product of $Z$ on every position strictly between them. In S this string is absent. For example, a single two-cell device ordered source 0, source 1, terminal 0, terminal 1 has a spectator $Z$ on source 1 for Q's rail-zero bridge. The [matrix check](experiment_024b_ordering.csv) explicitly tests the reordering signs. The protected-only reverse transformation used in the proof for S leaves the receiver's algebra unchanged. It is a different construction from Q.

## Proposition. Equality of decision games

For any common schedule of free independent drifts separated by instantaneous lab operations, the attainable binary decision probabilities coincide for F, Q and S, allowing arbitrary finite extra private memory. Initial actions, if permitted, are part of the schedule. The same conclusion holds on taking the operational closure for unrestricted deadlines. In particular the three optimal distances coincide on this domain. The construction preserves **decision statistics**. Identical named gates need not have identical effects.

### From the even lab to ordinary terminal qubits and back

In protected-first order every even lab operation is an ordinary identity extension on the protected space. Physical accessible states are even and an optimal sign test can be even. Q therefore includes F.

Conversely dilate any Q strategy including its decision. Use neutral qubits for freely chosen private registers and a single additional private fermion in vacuum after all transport modes. Let $P$ be the total transport parity acting trivially on neutral memory. For any matrix $A$ on transport and neutral systems write $A_\pm=(A\pm PAP)/2$. Define
$$
\mathcal L(A)=A_+\otimes I + A_-\otimes X .
$$
The last $X$ acts on the extra fermion's occupation factor. This map respects multiplication and adjoints because the two parities multiply and $X^2=I$. A lifted unitary is unitary and commutes with $P\otimes Z$. For a boundary gate its grading uses only terminal parity. Its lift is supported within the enlarged lab and belongs to the physical even algebra there. In particular this expression does not require a physical isolated odd operation. Free transport commutes with $P$ and is unchanged. Arbitrary neutral decisions are unchanged.

For the complete circuit $U$ and a neutral decision effect $F$, the final probability is the expectation of $\mathcal L(U^\dagger F U)$. Contracting the extra vacuum gives $(U^\dagger F U)_+$. Its expectation agrees with the unrestricted one since the initial transport state commutes with total parity. A general final test can first be copied to a neutral register by dilation. The argument applies for both inputs with a single common rule. No coherent parity reference is supplied initially.

### From graded reordering to the spin game

Index all rails across all devices by $r=1,\ldots,k$. Within each independent rail order the protected sites spatially, then its terminal. In this grouped ordering every hop is adjacent and the occupation matrix is S. Reordering to Q multiplies basis vectors by one minus sign per inversion of two occupied modes. At fixed physical site labels this gives
$$
U_Q=D U_S D,\qquad
D(e,x)=d_P(e)(-1)^{\phi(x,p(e))},\qquad
\phi(x,p)=\sum_{r<s} x_r p_s \pmod 2 .
$$
Here $e$ is the protected occupation string, $x$ the terminal bits at a wire endpoint, $p_s(e)$ the protected parity in rail $s$, and $d_P$ the sign for reordering the protected modes among themselves. Terminal order agrees with rail order. The cross sign is precisely the sign of moving each terminal past subsequent protected rails. In a sequence of drifts the protected-only factors cancel at intermediate boundaries since lab operations leave $e$ fixed. Initial and final protected signs have no effect on the lab marginal for a basis input.

To see why the cross signs can also be handled locally, expand a circuit in occupation histories. During one free drift the terminal changes from $x$ to $y$. Conservation of number on **each** rail fixes $p'=p\oplus x\oplus y$. Write $p=p_0\oplus q$ and $p'=p_0\oplus q'$, where $q$ is a cumulative bit vector initialized to zero. The initial protected parity $p_0$ may depend on the hypothesis. By bilinearity,
$$
\phi(x,p)+\phi(y,p')=
\phi(x,q)+\phi(y,q')+\phi(x\oplus y,p_0)\pmod 2 .
$$
The last terms sum over the history to $\phi(q_{\rm end},p_0)$. Since $q_{\rm end}=p_{\rm end}\oplus p_0$, this phase depends only on the final protected string for a fixed input. It cancels in the partial trace. The first two terms depend only on the boundary wires and the running parity changes.

A coherent private $k$-bit register can keep $q$. At the input of each drift phase by $(-1)^{\phi(x,q)}$ and XOR $x$ into the register. At the output XOR $y$ into it, then phase by $(-1)^{\phi(y,q')}$. These are local unitaries. They never read the protected occupancy. Intermediate operations act on the original lab. After all drifts, tracing this register loses no interference contributing to the lab marginal, because for a fixed final $e$ it has one definite value independent of the path. The simulated lab state therefore agrees exactly after this reduction. The sign is self-inverse, so the simulation runs in either direction.

The reasoning applies separately to each classical hypothesis without preparing an input-dependent controller. Classical mixtures follow by linearity. If there is no initial intervention the first terminal input is vacuum, so the first operation is trivial. The end operations can be absorbed into the final test and adjacent corrections into the same allowed intervention. This includes the single-midpoint schedule.

### Continuous controls and scope

For finite-dimensional integrable local generators approximate in $L^1$ by piecewise constants. The propagator error is at most the integrated generator error in angular units by Duhamel. On constant pieces a product formula approximates the sum by alternating lab and drift factors while retaining the same total drift time. Equivalently, in the local control picture approximate the boundary conjugations by step functions in integrated dressed-link norm. Finite pulse schedules therefore approximate all stipulated continuous tests. Finite adaptive dilations and convergent decision probabilities preserve the equality. An equality of suprema follows without requiring either strategy set to attain its supremum.

This argument depends on free drift with conserved rail charges, a fixed initial protected parity per rail in each basis component, complete common laboratory control and the ability to add memory. It does not identify the games for arbitrary Jordan–Wigner partitions, coherent protected inputs spanning rail parities, additional cross-rail dynamics, bounded memory or finite gate-speed hardware. The fixed-source upper bound has its own proof independent of this proposition.

## Validation and finite strategy comparison

[Three-drift simulations](experiment_024b_equivalence.csv) include an initial unrestricted lab gate, distinct complex joint gates, and a final neutral decision. They compare the whole simulated Q lab after the parity register is discarded and test the even lift on the same circuits. Across four devices the Frobenius lab residual was below $4.9\times10^{-16}$, the decision error below $1.7\times10^{-16}$ and the lifted parity commutator zero. A separate regression exhausts the two-rail, two-drift sign identity for all initial protected charges and terminal wires.

The [024 schedule](experiment_024_adversarial_model.md) starts with vacuum terminals, permits one midpoint intervention and ends with a decision. The wire dimensions are $1,4,4,4$. For the unnormalized Choi difference $\Delta$ on $Y_2 X_2 Y_1$, maximize $\operatorname{Tr}(\Delta T)$ under $0\preceq T\preceq I\otimes X$, $\operatorname{Tr}_{X_2}X=I$. A feasible dual has $Z\succeq0$, $Z\succeq\Delta$, $I\otimes Y\succeq\operatorname{Tr}_{Y_2}Z$. Its cap is $\operatorname{Tr}Y$.

We rebuilt the spin process directly from the Pauli exchange matrix. The terminal gauge $i^{N_{\rm term}}$ makes twice the real skew generator integer with row sums at most two. This permits the same degree-32, 96-bit drift calculation and $128/2^{42}$ process allowance as in the [024 error analysis](experiment_024_numerical_certification.md). For wires $(o,x,i)$ use charge $b=o\oplus x\oplus i$. Keep archived $Z$ entries within equal-charge blocks and conjugate by the diagonal sign with exponent $\phi(i,i)+\phi(x,i)+\phi(o,b)$. Use the diagonal of $Y$. This proposes a candidate dual. **Both** the archived and transformed dual are then tested directly against their respective processes by the integer Gram and diagonal-dominance verifier. Thus feasibility does not rely on a floating solver or the game-equivalence claim. The signed process differences agree within one grid unit. Maximum floating causality and positivity residual is below $2.28\times10^{-12}$.

| Deadline | Midpoint | Sampled S bias estimate, same schedule | 024 relaxed primal estimate | Verified cap, rounded up | Continuous theorem cap |
|---:|---:|---:|---:|---:|---:|
|0.5|0.25|0.073644|0.088043|0.0880430|0.25|
|1|0.5|0.273706|0.318161|0.3181612|1|
|2|1|0.801890|0.847425|0.8474253|1|

[Exact numerators](experiment_024b_duals.csv) reproduce the three caps. Archived solver residuals remain in the [original table](experiment_024_strategy.csv). No new floating primal optimum is claimed. A fixed-schedule cap cannot limit a game with extra interventions, especially at time zero.

## The archived shared-memory control

At a fixed known pair, signs on differing chains orient the same rail alternative positively. In S this number-diagonal circuit stays within each rail's original particle sector. A neutral qubit starts in $|+\rangle$. The phase at $s=rt$ couples its $Z$ to the signed terminal occupation differences. Write $x=\omega t/\hbar$, $a=\sin^d x$, $b=\sin^d(rx)$, $c=\cos^d((1-r)x)$, $z=e^{i\theta}$. Inserting the terminal projector at the pulse gives amplitude $(-i)^d u$ with $u=a+bc(z-1)$. The return factor $c$ follows from the one-spin rotation diagonal. The opposite memory branch conjugates $u$. Hence $q=|u|^2$ on either branch.

Unitarity after the pulse gives the preselection overlap $1-b^2+b^2z^2$. The terminal part contributes $u^2$, leaving $R=1-b^2+b^2z^2-u^2$. Conditioned on a memory branch, chain amplitudes factor. Different terminal occupation patterns leave orthogonal protected number sectors. In the all-empty block the two memory states have identical diagonals $(1-q)^M/2$ and conjugate off-diagonals $R^M/2$. A $Y$ measurement resolves the imaginary difference. Nonempty patterns are conclusive for the known alternatives. The total distance is therefore
$$
D_{\rm probe}=1-(1-q)^M+|\operatorname{Im}(R^M)|.
$$
[Direct spin checks](experiment_024b_memory.csv) used $r=1/2,63/64$, $\theta=\pi/4$, including opposite physical rail orientations on two chains. They compare the specified readout and full trace distance with the analytic expression. Its identity with 024 justifies the [directed witness replay](experiment_024b_integrated.csv). This is discrimination for a known pair, with no inference about reconstruction of an unknown random preimage.
