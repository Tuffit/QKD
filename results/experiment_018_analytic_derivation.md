# Perfect transfer and active hiding for a quadratic protected bulk

## Physical link norm and exact transfer

There are two complete complex fermionic modes per cell. Each edge couples equal rails with $J_j=\omega\sqrt{j(L-j)}$. On one rail, change the two adjacent modes to bonding and antibonding combinations. Its hopping is $J_j(n_+-n_-)$, with full two-mode eigenvalues $0,J_j,-J_j,0$. The two rails commute and can simultaneously realize the extreme eigenvalues. Thus

$$
g_j=\|V_{j,j+1}\|_\infty=2|J_j|,\qquad
\omega=\frac{g_{\max}}{2\sqrt{\lfloor L^2/4\rfloor}}.
$$

This is a full two-cell norm. The receiver can access sectors beyond the initial one-particle sector. Physical time is expressed as $\tau=g_{\max}t/\hbar$. The simulations set $g_{\max}=\hbar=1$.

In each rail's one-particle sector set $d=L-1$, $S=d/2$, and identify site $j$ with $|S,m=-S+j-1\rangle$. The dimensionless angular-momentum matrix element is $(S_x)_{m+1,m}=\sqrt{(S-m)(S+m+1)}/2$, so the one-particle Hamiltonian is $2\omega S_x$. In its realization as $d$ symmetric spin-$1/2$ degrees of freedom, the endpoint basis vectors are all-down and all-up. The rotation at time $t$ is the product of $d$ identical one-spin rotations. Each contributes amplitude $-i\sin(\omega t/\hbar)$ between the extremes. Hence

$$
\langle L|U(t)|1\rangle=(-i\sin(\omega t/\hbar))^d,\qquad
p(t)=\sin^{2d}(\omega t/\hbar),\qquad
T_{\rm PST}=\frac{\pi\hbar}{2\omega}.
$$

The validation uses an independent tridiagonal eigensolver at every length, a full CAR construction for small chains, and direct exponential-action checks. [Christandl, Datta, Ekert and Landahl](https://arxiv.org/abs/quant-ph/0309131)

## Passive decoding

The two codewords have odd global parity, identical vacuum outside Alice’s cell, and differ by a local even rail exchange. Honest evolution gives the output density $(1-p)|\mathrm{vac}\rangle\langle\mathrm{vac}|+p|b_{\rm rail}\rangle\langle b_{\rm rail}|$. The doubly occupied output has zero honest weight. The densities commute in the measured occupation basis, with a common erasure. Thus their distance is $p$ and the fixed parity-preserving occupation measurement is sufficient for optimal discrimination.

For $M$ independent physical preparations, first conclusive readout succeeds on a fraction $1-(1-p)^M$ of trials. The unconditional correct decoding probability, with erasures counted as failures, is the same quantity. Conditional accuracy is one when this fraction is positive. On an all-erasure record the optimal guess is fair, so $P_{\rm guess}^{(M)}=1-\frac12(1-p)^M$. This is also optimal for a collective passive measurement, since the product states commute. It follows that

$$
p_q(M)=1-[2(1-q)]^{1/M},\qquad
t_q(M)=\frac{\hbar}{\omega}\arcsin\!\big[p_q(M)^{1/(2d)}\big],\qquad
W_{95}=2(T_{\rm PST}-t_{.95}).
$$

Stable exponential and logarithmic difference functions are used to evaluate small probabilities and large budgets.

## General locality certificate

The Experiment 017 theorem allows arbitrary admissible boundary instruments, coherent memory and joint controls on the output boundaries of independently prepared registers. The intercell graph, full edge-norm caps, common clock, secret-independent complement and absence of inter-register bulk couplings are required. Its ordered suffix comparisons and one-register-at-a-time hybrid give the bound with prefactor $M/d!$. For the engineered profile,

$$
\prod_{j=1}^{d}g_j=(2\omega)^d d!,\qquad
D_{\mathrm{act}}^{(M)}(t)\le\min\{1,M(4\omega t/\hbar)^d\},\qquad
T_{\mathrm{edge}}=\frac{\hbar}{4\omega}\left(\frac{0.02}{M}\right)^{1/d}.
$$

This improves on using the maximum link norm for every edge. [Experiment 017 theorem](experiment_017_theorem.md)

## Sharper certificate with the same active receiver

The new assumption is on the protected device. Its bulk evolution is quadratic and number conserving, its bridge to the boundary is the declared quadratic hopping, and the deposited bit is one rail excitation over vacuum. Bob can still use arbitrary even operations, including nonlinear controls, adaptive instruments and joint private memory. The same local even Stinespring dilation as in Experiment 017 incorporates all these operations. The proof uses one-particle evolution only for a comparison operator confined to the protected bulk.

Let $U(t,s)$ be the full propagator in the dilated system and $U_0(t,s)$ the propagator with the final edge removed. The actual forward-transported creator is $C_b^\dagger(t)=U(t,0)c_b^\dagger U(t,0)^\dagger$. The cut creator $C_{0,b}^\dagger(s)$ evolves as a linear combination of protected bulk creators. Arbitrary even dynamics on the disconnected boundary commute with these operators. Write $v_b(s)$ for the two-component coefficient on site $L-1$ in that linear combination. CAR imply

$$
\|[V_{d,d+1},C_{0,b}^\dagger(s)]\|_\infty
\le |J_d|\|v_b(s)\|_2 .
$$

The commutator is exactly a boundary creation operator with the indicated coefficient norm. Differentiate $U(t,s)C_{0,b}^\dagger(s)U(t,s)^\dagger$ in its lower time $s$. Only the omitted link contributes to the commutator in the integrand. The boundary drives can be arbitrary. A common instantaneous even pulse commutes with the cut creator and cancels at that intermediate time. Integration gives

$$
\|C_b^\dagger(t)-C_{0,b}^\dagger(t)\|_\infty
\le e_b(t)=\frac{|J_d|}{\hbar}\int_0^t\|v_b(s)\|_2\,ds .
$$

Take a norm-one even terminal observable $O$ supported on the boundary and all memory. Let $|\beta(t)\rangle$ be the actual evolution of the common hypothetical empty device with Bob's same private input. A mixed private input can be purified. The bit state is $C_b^\dagger(t)|\beta(t)\rangle$ and $C_b(t)|\beta(t)\rangle=0$. Therefore

$$
\langle O\rangle_b-\langle O\rangle_\mathrm{vac}
=\langle\beta|[C_b(t),O]C_b^\dagger(t)|\beta\rangle .
$$

By disjoint even locality $[C_{0,b}(t),O]=0$. The right-hand side has magnitude at most $2e_b(t)$. Subtract the two bit expectations and divide by two in the trace-distance dual formula to obtain $D_{\mathrm{act}}(t)\le\min(1,e_0(t)+e_1(t))$. Even observables suffice because the physical output retains the even algebra. This proof does not restrict the actual state to the vacuum or one-particle sector.

To bound $e_b$ analytically, compare successively longer one-particle prefixes in the cut bulk. For each prefix ending at $k$, remove its last link and compare the two propagators by Duhamel. The cut process has zero amplitude on site $k$. The full process's output coefficient norm at $k$ is bounded by $|J_{k-1}|/\hbar$ times the integral of the corresponding norm in the prefix ending at $k-1$, because the interposed full propagator has norm one. The base norm at the input cell is one. Integrating successively gives

$$
e_b(t)\le \frac{(t/\hbar)^d}{d!}\prod_{j=1}^d |J_j|.
$$

The same proof works with quadratic number-conserving onsite rail mixing because it acts within the two-component cell and preserves the propagator norm. The factor $|J_j|$ in this comparison is the one-particle hopping matrix norm. The independent general theorem still uses the full $g_j$. An exact cut-amplitude integral could sharpen this result further. Adaptive numerical quadrature without verified error is a diagnostic only.

For multiple preparations, group the other registers and all private memory with the boundary of the changed register in the Experiment 017 hybrid. In each step only that register's preparation changes, and its hypothetical baseline is vacuum there with all other inputs fixed. The cut operator and its support are unchanged. Triangle inequality therefore gives

$$
D_{\mathrm{act}}^{(M)}(t)\le\min\{1,2M(\omega t/\hbar)^d\},
\qquad T_{\mathrm{quad}}=\frac{\hbar}{\omega}\left(\frac{0.01}{M}\right)^{1/d}.
$$

The known initial vacuum outside the input is essential to this proof. The 017 bound continues to apply to the tested interacting cells. Off-graph generators require the additive norm-integral correction from 017, under unchanged access. Open environments that supply side information require a separate physical model.

## Scaling and memory

At fixed budget define $a_q=-\log p_q(M)$. Then $t_q=(\hbar/\omega)[\pi/2-\sqrt{a_q/d}+O(d^{-3/2})]$. With $\omega\sim g_{\max}/L$, the perfect-transfer time and active certified times grow linearly in distance. The absolute first 95% window grows as $\sqrt L$ and its fractional width shrinks as $1/\sqrt L$. The passive lock ratio tends to one, the edge-certificate ratio tends to $1/(2\pi)$, and the quadratic-bulk ratio tends to $2/\pi$. These limits are at fixed preparation budget. At fixed distance the active intervals scale as $M^{-1/d}$ while at large $M$ the two passive threshold clocks scale as $M^{-1/(2d)}$.

At the desired physical clock, an even local fermionic swap can transfer the two output modes into initialized, isolated private memory. Memory then retains the captured readout probability. The evolving device can lose the excitation from its output again even when the captured copy remains available.
