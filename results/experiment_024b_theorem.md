# Experiment 024B | A fixed-source theorem for local XY rails

## Receiver and preparation

Let $d=L-1\ge 1$. Use two independent qubits per cell. Write $\sigma^-=|0\rangle\langle1|$, $\sigma^+=(\sigma^-)^\dagger$, $Z=I-2n$, $n=\sigma^+\sigma^-$. Between interventions the physical spin Hamiltonian in model S is
$$
H_S=\sum_{r=0}^1\sum_{j=1}^{d}J_j
(\sigma^+_{j,r}\sigma^-_{j+1,r}+\sigma^-_{j,r}\sigma^+_{j+1,r}),
\qquad J_j=\omega\sqrt{j(L-j)}.
$$
The secret is a classical choice of $|10\rangle$ or $|01\rangle$ at cell one, with the rest in vacuum. In a multi-device comparison, condition on the complete classical preparation and common public data. The honest symbols form a product. Any coincident factors are common. Only the two terminal qubits per device and Bob's private laboratory are exposed. There is no access to the protected prefix, changed bridge, extra coupling between interiors or accelerated transport clock.

A receiver rule $\mathcal S$ can apply any qubit gates, continuous local Hamiltonians, arbitrary finite-dimensional ancillas, non-number-conserving operations, adaptive measurements, coherent feedback and joint operations across all terminals. Include arbitrarily many finite interventions and arbitrarily large finite memory. Private inputs and external resources are common to the hypotheses. Dilate each instrument by the isometry $\psi\mapsto\sum_{xk}K_{xk}\psi\otimes|x,k\rangle$. Complete to a unitary on a larger lab. Copy the outcome into a second register to implement dephasing when that copy is discarded. Store all records, control later choices by them and pad unused finite slots by identity. This is one common strategy even if the outcomes differ. Arbitrary terminal rotations and superpositions of occupation sectors are allowed.

As in [017](experiment_017_theorem.md), include well-defined continuous controls with integrable generators, or well-defined local propagators with norm-integrable dressed links, and operational limits where final test probabilities converge. The uniform estimates below survive this closure. For a given deadline let $\sigma_b^{\mathcal S}$ include the entire accessible lab, terminal modes and classical history. Set
$$
D_{\rm active}(t)=\sup_{\mathcal S}\tfrac12\|\sigma_0^{\mathcal S}(t)-\sigma_1^{\mathcal S}(t)\|_1,\qquad
P_{\rm guess}=(1+D_{\rm active})/2
$$
for equal priors. Storing an earlier decision ensures that the optimized value cannot decrease. A passive snapshot can decrease.

## Theorem 1. Fixed-source compression

On finite-dimensional $A\otimes R$ let $Bv=|a\rangle\otimes v$ for a fixed unit vector. Begin with $B\rho B^\dagger$, $\rho$ a density matrix. Suppose that in the interaction picture of a common reference $I_A\otimes R(t)$ the evolution obeys $i\dot U=G(t)U$, $U(0)=I$, with norm-integrable Hermitian $G$ and $B^\dagger G B=0$ almost everywhere. Put $g(t)=\|G(t)B\|$ and $F(t)=\int_0^t g(s)\,ds$. Operator norms are spectral unless marked otherwise. After tracing $A$, restoring the common reference on the whole remainder and applying any common channel to that remainder,
$$
D(\sigma_a,\sigma_{\rm ref})\le \min(1,F(t)^2).
$$
For two such source vectors with common $\rho$ and reference, the pair bound is $\min(1,F_0^2+F_1^2)$. An untouched spectator can be included in $R$. There is no superselection premise.

**Proof.** For the two-time propagator $\partial_s U(t,s)=i U(t,s)G(s)$ almost everywhere. Integrating from zero to $t$ places the first generator directly on the known input,
$$
(U(t,0)-I)B=-i\int_0^t U(t,s)G(s)B\,ds,\qquad \|(U-I)B\|\le F(t).
$$
For $K=B^\dagger UB$, subtract the vanishing diagonal from its upper-end derivative. Hermiticity implies $\|B^\dagger G\|=g$, so
$$
\|K-I\|\le\int_0^t\|B^\dagger G(s)(U(s,0)-I)B\|\,ds
\le\int_0^t g(s)F(s)\,ds=F(t)^2/2 .
$$
Absolute continuity suffices for the last equality. Neither integral requires commuting generators. A common instantaneous reference pulse cancels against its inverse in this picture.

In a source basis extending $|a\rangle$, the return block is $K$ and the other output blocks are $K_j$. Unitarity gives $\|K\|\le1$ and $\sum_j K_j^\dagger K_j=I-K^\dagger K$. The source trace is $K\rho K^\dagger+Q$ with $Q=\sum_jK_j\rho K_j^\dagger\ge0$. Thus
$$
\|K\rho K^\dagger-\rho\|_1
\le(\|K\|+1)\|K-I\|\le F^2,\qquad
\|Q\|_1=1-\operatorname{Tr}(K\rho K^\dagger)\le F^2 .
$$
The trace-distance half gives $F^2$. Unitary restoration and common final reductions preserve or contract this bound. Triangle inequality through the common reference proves the pair claim.

The proof needs source-independent reference **action on the relevant remainder**. Literal tensor identity suffices. A source-only unitary can also be absorbed by choosing its frame. A scalar diagonal on the exterior can be removed by a phase. Vanishing diagonal as stated is a sufficient condition. A parity symmetry is unnecessary.

## Theorem 2. Spin implementation

Let $h_c$ be the $d$-site matrix with zero diagonal and off-diagonal $J_1,\ldots,J_{d-1}$ in ascending spatial order, with the original $L$ in every coupling. Define
$$
F_{jk}(s)=[e^{-ih_c s/\hbar}]_{jk},\quad f_L(s)=F_{d1}(s),\quad
\lambda(s)=|J_d f_L(s)|/\hbar,\quad E_L(t)=\int_0^t\lambda(s)ds .
$$
For the receiver defined above, if $\mathcal D$ is the set of differing independent chains,
$$
\boxed{D_{\rm active,S}(t)\le \min\left(1,4\sum_{i\in\mathcal D} E_i(t)^2\right).}
$$
For $M$ identical differing chains this is $\min(1,4M E_L(t)^2)$.

**Protected transformation.** Cut both bridges and let $V_c$ evolve only the protected cells. Transform the physical state by $V_c^\dagger$. All lab unitaries commute with $V_c$, including those that flip parity. This transformation cancels the protected Hamiltonian and leaves every accessible expectation unchanged. On each rail separately, put the protected site next to the terminal first in the Jordan–Wigner order,
$$
a_{j,r}=\left(\prod_{k=j+1}^{d}Z_{k,r}\right)\sigma^-_{j,r},
\qquad j=d,d-1,\ldots,1 .
$$
The empty product gives $a_{d,r}=\sigma^-_{d,r}$. For $j>1$ both source qubits are absent. For $j=1$ the string $S_r=\prod_{k=2}^d Z_{k,r}$ acts entirely outside the source. There are CAR on each rail by anticommutation with $Z$ on the single crossing. Different rails **commute**. No fermionic identification is made on Bob's qubits.

In a nearest-neighbor product the longer string leaves $Z_{j+1}\sigma^-_{j+1}=\sigma^-_{j+1}$. Therefore $a_j^\dagger a_{j+1}=\sigma_j^+\sigma_{j+1}^-$ and the cut Hamiltonian is $\sum_r a_r^\dagger h_c a_r$. Using $[a_i^\dagger a_j,a_k]=-\delta_{ik}a_j$ gives $\dot a=-ih_c a/\hbar$ for the Heisenberg column. In particular,
$$
V_c^\dagger\sigma^-_{d,r}V_c=\sum_{k=1}^d F_{dk}a_{k,r}.
$$
The coefficient is $f_L$ on the lowering term and $\bar f_L$ on its adjoint. At $L=3$, $\hbar=1$, $J_1=1/2$ this gives $-i\sin(s/2)$.

**Reference.** With $b_r=\sigma^-_{L,r}$ the transformed Hamiltonian splits as
$$
\begin{aligned}
H_{\rm ref}&=H_{\rm lab+other}+J_d\sum_{r,k>1}
       (F_{dk}a_{k,r} b_r^\dagger+\bar F_{dk} a_{k,r}^\dagger b_r),\\
W&=J_d\sum_r(f_L\sigma^-_{1,r} S_r b_r^\dagger+
                 \bar f_L\sigma^+_{1,r} S_r b_r).
\end{aligned}
$$
The first sum ranges over both rails and $2\le k\le d$. Every protected factor there has support disjoint from cell one. Thus $H_{\rm ref}=I_A\otimes H_R$, including all joint receiver controls, records and other devices. It cannot condition any exterior action on either source occupation. This is an ordinary spin tensor identity.

**Compression.** Write $G=(I\otimes R)^\dagger W(I\otimes R)/\hbar$. On $B_b$, removing the occupied rail leads to $|00\rangle$, while filling the other leads to $|11\rangle$. Both are orthogonal to the input and to one another. Each exterior factor has norm at most one after conjugation. For any exterior vector $\psi$,
$$
B_b^\dagger G B_b=0,\qquad
\|G B_b\psi\|^2\le2\lambda^2\|\psi\|^2 .
$$
The norm is attained before conjugation by choosing the terminal of the occupied source rail empty and the opposite terminal filled. Conjugation is onto. This argument covers arbitrary superpositions in the exterior. Apply Theorem 1 with $F_b=\sqrt2 E_L$. It gives displacement $\sqrt2E_L$, return error $E_L^2$, each of the two trace-norm terms at most $2E_L^2$, and reference distance at most $2E_L^2$.

Keep the full complement of the source when restoring $R$. It can mix the remainder of the protected prefix with the terminals. Only then trace inaccessible modes and reduce records. The original cut transformation acts wholly on protected modes and drops out of the final lab marginal. The two reference outputs coincide. This proves $4E_L^2$ for one change.

**Composition.** For fixed coupled classical data and one common strategy, interpolate between honest product inputs by changing one symbol at a time. The exterior input is common in that comparison, including all the other devices. Intermediate strings need not be codewords. Joint boundary actions and their entire histories remain in the reference. Sum the pair bounds, take the supremum, then pass to operational limits. Convexity extends the bound to common classical mixtures. Arbitrary correlated deposits are outside the claim.

## Corollaries and clocks

In [model F](experiment_024_theorem.md) use a protected-first ordering with the changed source first. Even lab operations extend by identity on the protected modes. The cut hopping has the same $h_c$. Outside-source strings in the source column preserve norms, and the other bilinears have no source support. The same two orthogonal source outputs give Theorem 1 with $F_b=\sqrt2 E_L$. In model Q the terminal qubits are ordinary last factors in that ordering. Even when their gates are unrestricted they extend by identity on the protected factors. The cut transformation and reference decomposition still hold. A protected-only graded permutation can put the changed chain first. The [model comparison](experiment_024b_spin_fermion_comparison.md) gives a separate argument about optimal values.

For S, each bond per rail exchanges $|01\rangle,|10\rangle$ and annihilates the other two basis vectors. Its eigenvalues are $-J,0,0,J$. The two independent rail bonds commute and attain the sum of their maxima together. Hence $g_j=2|J_j|$, $g_{\max}=2|\omega|\sqrt{\lfloor L^2/4\rfloor}$. The single-excitation rail is $2\omega S_x$ in the symmetric subspace of $d$ spin halves. A one-spin rotation contributes $-i\sin(\omega t/\hbar)$ to an endpoint flip and $\cos(\omega t/\hbar)$ to staying. Thus the terminal probability is $p=\sin^{2d}(\omega t/\hbar)$, the first mirror is $T_*=\pi\hbar/(2|\omega|)$ and the source revives at $2T_*$. For even $L$ the normalized mirror time is $\pi L/2$.

The honest terminal states commute, with a common vacuum erasure and orthogonal conclusive states. Therefore $D_{\rm passive}=1-(1-p)^M$ for the product comparison. The shortest path in the cut column has $d-1$ hops and subsequent terms start two powers later. Integrating its magnitude and using $\prod_{j=1}^d |J_j|=|\omega|^d d!$ gives $E_L=x^d+O(x^{d+2})$ for $x=|\omega|t/\hbar$. For fixed $L,M>0$ and nonzero coupling,
$$
M\le\liminf_{t\downarrow0} D_{\rm active}/x^{2d}
\le\limsup_{t\downarrow0} D_{\rm active}/x^{2d}\le4M.
$$
The exponent $2(L-1)$ follows. An exact leading coefficient or even its limiting existence needs a separate argument.
