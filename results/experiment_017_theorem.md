# Continuous active hiding on a protected nearest-neighbor chain

Let $L\ge 2$ and $d=L-1$. Region $A$ is site 1 and Bob can operate on site $L$ and private memory. For equal-prior density operators $\rho_0,\rho_1$, suppose that their restrictions outside $A$ agree. The density operators may be correlated across sites. In finite tensor-product systems the hypothesis is $\operatorname{Tr}_1\rho_0=\operatorname{Tr}_1\rho_1$.

The chain and Bob's devices carry finite-dimensional quantum systems. Admissible strategies can have any finite number of interventions and arbitrarily large finite private memory. Their operational limits are included when output distinguishing probabilities converge. Common piecewise evolutions may equivalently be specified by norm-integrable link generators after the local controls have been absorbed. This formulation requires a well-defined physical evolution.

## Theorem and scope

Assume that the only physical generators coupling different sites are the nearest-neighbor links $V_{j,j+1}(u)$. For almost every $u$, let $\lVert V_{j,j+1}(u)\rVert_\infty\le g_j$. The protected generators are common to the two bit hypotheses. Bob may apply any operations on the boundary and his memory, including joint controls, adaptivity, and local coherent feedback. His ancillary inputs and any external signals are independent of the secret, except for correlations generated through the allowed boundary interface. Boundary control may dress the last link by unitary conjugation, preserving its norm. A separately specified bounded generator on the last protected site and the enlarged boundary also satisfies the argument if it remains the only bridge from that site to the boundary. There is no new interface to the protected interior.

Let $\sigma_b(t)$ be the complete accessible state at time $t$ for a given strategy. It includes all private memory and classical records. Write $D=\frac12\lVert\sigma_0-\sigma_1\rVert_1$ and let $D_{\rm act}(t)$ be the supremum over admissible strategies. Then

$$
D_{\rm act}(t)\le\delta_d(t)
=\min\!\left\{1,\frac{(2t/\hbar)^d}{d!}\prod_{j=1}^d g_j\right\},
\qquad P_{\rm guess}^{\rm act}(t)\le\frac12+\frac12\delta_d(t).
$$

If the available envelopes are functions $g_j(u)$, a stronger option when appropriate is to replace the constant-envelope expression by the ordered integral of $(2/\hbar)^d\prod_j g_j(u_j)$ over $0<u_1<\dots<u_d<t$, clipped at 1. The theorem concerns the output state at an elapsed-time deadline, including stored information from earlier times. Bob may disrupt subsequent honest readout.

## Why the reduction includes active strategies

A finite local instrument has a Stinespring isometry into the boundary and an unused private register. Extend it to a unitary by enlarging that register and purify a mixed private state locally. An outcome can be copied into an orthogonal record. Subsequent choices can be controlled by that record. Keeping the dilation registers until the final time describes the instrument and all its feed-forward choices, with the original visible output obtained by partial trace and, when needed, dephasing. For example, duplicating the classical control record into an unreleased private register implements the required dephasing after that register is forgotten. No intervening operation acts on the protected sites. Enlarging the accessible state this way only increases the upper bound needed, by trace-distance contractivity under the final reduction.

Absorb all onsite unitaries, including continuous controls on the enlarged boundary and the instantaneous dilated interventions, into a local interaction picture. Between and across pulses the transformed links keep their support and their norms, since they are conjugated by a product of site-local unitaries with memory included at the last site. The terminal observable is absorbed into the same picture and still has norm at most one and boundary support. Equivalently, the common local pulse cancels on the two sides of each interpolating Duhamel expression. Thus no bound on purely local control strength or memory size enters the estimate. It is the coupling across the protected cuts that carries the norm assumption. Finite instruments admit arbitrarily fine timing and arbitrarily many slots. Taking the stipulated operational closure preserves the inequality because it already holds uniformly in these choices.

## Ordered Duhamel comparison

Take a Hermitian $O$ supported on the enlarged boundary with $\lVert O\rVert_\infty\le1$. In the common interaction picture, let $U_j(t,s)$ evolve the suffix $j,\ldots,L$ forward from $s$ to $t$, extended by identity to other sites. Its generator $H^{[j]}(u)$ contains only links wholly in that suffix, with the same time dependence and physical strengths. One can retain the onsite terms for this step, provided they are common on the retained suffix. Set

$$
O_j(s,t)=U_j(t,s)^\dagger O U_j(t,s),\quad
q_j(s,t)=\lVert O_j(s,t)-O_{j+1}(s,t)\rVert_\infty
\quad (1\le j<L),\qquad q_L(s,t)=1.
$$

For fixed $s,t$ differentiate $U_j(u,s)^\dagger O_{j+1}(u,t)U_j(u,s)$ with respect to $u$. The derivative of $O_{j+1}(u,t)$ in its **lower** time is $-i[H^{[j+1]}(u),O_{j+1}(u,t)]/\hbar$. The two outer derivatives add the commutator with $H^{[j]}(u)$. Since $H^{[j]}-H^{[j+1]}$ is the removed link plus at most an onsite term at $j$, the latter commutes with $O_{j+1}$. Evaluating the interpolator at its endpoints gives

$$
O_j(s,t)-O_{j+1}(s,t)=\frac{i}{\hbar}\int_s^t
 U_j(u,s)^\dagger [V_{j,j+1}(u),O_{j+1}(u,t)]\,U_j(u,s)\,du.
$$

For $j<L-1$, $O_{j+2}(u,t)$ is supported on $j+2,\ldots,L$, so it commutes with the removed link. Subtract it inside the commutator. For $j=L-1$ use $\lVert O_L(u,t)\rVert_\infty=\lVert O\rVert_\infty\le1$. Thus for all $j<L$

$$
q_j(s,t)\le \frac{2}{\hbar}\int_s^t g_j(u) q_{j+1}(u,t)\,du .
$$

For removed links $q_j(t,t)=0$. The terminal majorant $q_L=1$ supplies the only nonzero boundary value in this recursion. Iteration orders the removal times increasingly from the input link to the output link. With constant bounds the simplex volume is $(t-s)^d/d!$. This derivation compares observables evolved in consecutive suffixes. Comparing the original full-chain evolution to a different one-link deletion at each recursion without preserving those suffixes would not provide the required disjoint support.

The trace against $\Delta=\rho_0-\rho_1$, tensored with the common private input state, vanishes for $O_2(0,t)$, because its support excludes site 1. Therefore

$$
\left|\operatorname{Tr}\bigl(\Delta\,O_1(0,t)\bigr)\right|
\le\|\Delta\|_1 q_1(0,t)\le 2q_1(0,t).
$$

Trace-norm duality on the output divides the supremum by two. This gives the stated factor in $D_{\rm act}$, with the separate upper bound one. It also gives the variant with an extra factor $\|\rho_0-\rho_1\|_1/2$ in the unclipped expression when the global input hypotheses are nonorthogonal. All comparisons are independent of the strategy. Passive trace distance is the result of a particular strategy and does not replace this proof.

## Joint and adaptive use of multiple preparations

Suppose Bob receives $M$ independent encoded registers conditional on the same bit. The protected interiors have no inter-register interactions. All accessible boundaries may be coupled to each other and to ancillary memory with arbitrary local operations on that joint interface. For a fixed strategy replace the inputs one register at a time, from $\rho_0^{\otimes M}$ to $\rho_1^{\otimes M}$. Each adjacent hybrid has identical initial reductions away from the input site of the changed register. Within such a hybrid all other registers have common states, although they can be dynamically correlated with the changed register later.

For that hybrid, enlarge the proof’s **last subsystem** to contain the output of the changed register, the entire other registers and Bob's memory. Allowing terminal observables even on this enlarged subsystem is a relaxation for the proof. Interactions within the other registers and Bob's joint boundary operations lie entirely inside it. The changed register has no coupling to those other registers except via its own output boundary. The renumbered chain therefore still has its original $d$ protected links and no shorter path into the enlarged subsystem. Duhamel comparison applies with the same $\delta_d(t)$. Sum the $M$ adjacent trace distances by the triangle inequality, then take the supremum over the common strategy. For nonidentical chains sum their individual bounds.

$$
D_{\rm act}^{(M)}(t)\le \min\{1,M\delta_d(t)\},\qquad
T_{\rm cert}=\frac{\hbar}{2g}\left(\frac{0.02\,d!}{M}\right)^{1/d}
\quad(g_j=g>0).
$$

The time is the continuous 51% guarantee, inclusive at its endpoint. A link with zero norm separates the protected halves and gives exact hiding at all times in the ideal model. For fixed distance, multiplying the copy budget by ten reduces the certified time by $10^{-1/d}$. At fixed budget and large $d$, Stirling's expression yields leading growth $\hbar d/(2eg)$. This describes the certificate and does not assert a sharp propagation velocity. Correlated preparations need a separate hybrid with the required equal reductions for each step. Interactions between protected bulks would require a new graph argument.

## Fermionic cells

The extension uses finite CAR algebras on disjoint sets of complete local fermionic modes. All Hamiltonian terms and the terminal observable are even. Disjoint even supports commute, the suffix evolutions preserve their even support, and the commutator and operator-norm estimates above apply directly in a faithful representation. Bob's parity-preserving physical operations must admit local even dilations on the boundary together with neutral memory or locally supplied fermionic modes of definite initial parity. This is the allowed class for the fermionic statement. Global hypotheses and every hybrid agree as functionals on the even complement of the changed input, with common ancillary states. One may use the even-algebra dual norm directly. For the tested fixed-parity hypotheses the physical reduced densities are parity-block diagonal, so an optimal effect is even and their block trace distance gives that dual norm. A Jordan–Wigner site cut that separates the two Majoranas of a physical mode is outside this tensor-cell formulation.

## Off-graph perturbations

With the same strategy in the ideal and actual devices and additive, secret-independent $K(u)$, a second Duhamel comparison gives a difference in terminal Heisenberg observables of at most $(2/\hbar)\int_0^t\|K(u)\|_\infty du$ for norm-one terminal observables. Local control frames may conjugate $K$ without increasing its norm. Applying the trace duality argument to the same global $\Delta$ and then taking the supremum gives

$$
D_{\rm act}^{\rm actual}(t)\le
\min\!\left\{1,D_{\rm act}^{\rm ideal}(t)+\frac{2}{\hbar}
 \int_0^t\lVert K(u)\rVert_\infty\,du\right\}.
$$

This also applies to complete multi-register devices with a norm bound on their **total** perturbation. For independent per-register perturbations their summed operator norms supply a conservative bound. Extra physical access, new secret-dependent systems delivered to Bob, or an incorrect start-time assumption changes the interface and needs a different comparison.

## Limitations and context

The proof establishes hiding for a protected interaction graph and a common laboratory clock. It does not guarantee continued operation under hostile control, eventual honest release, implementation in relativistic spacetime, or a computational lower bound. It leaves the tightness of the factorial coefficient and stronger composition under extra physical structure open. Applying it to coupled SYK requires a spatial partition into genuine local cells, calibrated protected link norms and control over off-graph couplings. Interactions spanning the proposed cells must be accounted for in the graph or perturbation estimate. [Bravyi, Hastings and Verstraete](https://doi.org/10.1103/PhysRevLett.97.050401) · [Nachtergaele, Sims and Young](https://arxiv.org/abs/1705.08553) · [Gutoski](https://arxiv.org/abs/1008.4636)
