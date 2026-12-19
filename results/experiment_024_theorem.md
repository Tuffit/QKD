# Experiment 024 | Active hiding for two protected rails

## Statement

Use the [receiver game](experiment_024_adversarial_model.md). Each changed chain has two identical, independently hopping complex fermion rails, with a protected source in $|10\rangle$ or $|01\rangle$, all its other cells initially vacuum and a common exterior preparation. Only the last cell is exposed. Other chains, nonlinear controls, instruments, private fermions and coherent records can form a single enlarged exterior. Dynamics on every changed protected interior and its only bridge are exactly those below. Times are physical exposure times.

Write $d=L-1$, $J_j=\omega\sqrt{j(L-j)}$, $H_{\rm cut}$ for the one-rail single-particle restriction to cells $1,\ldots,d$ and

$$
f_L(s)=[e^{-iH_{\rm cut}s/\hbar}]_{d1},\qquad
E_L(t)=\int_0^t \lambda(s)\,ds,\qquad
\lambda(s)=|J_d f_L(s)|/\hbar.
$$

For $M$ differences on identical chains the following are simultaneous upper bounds, clipped at one,

$$
D_{\rm active}^{(M)}(t)
\le \min\left\{1,\ 2M E_L(t),\ 2M\sinh^2(2E_L(t)),\ 4M E_L(t)^2\right\}.
$$

In particular $D_{\rm active}^{(M)}\le\min(1,4M E_L^2)$. Indeed $4E^2\le2E$ up to $E=1/2$, beyond which clipping suffices, and $\sinh(2E)\ge2E$. For unequal chains sum the applicable single-chain bounds and cap the sum at one. Equal priors give $P_{\rm guess}=(1+D_{\rm active})/2$.

## Physical normalization and earlier bounds

For each edge, the bonding and antibonding modes have energies $+J_j,-J_j$ on each rail. Zero or double occupation on one rail contributes zero. The two independent rails attain both extreme sums, so the full edge norm is $g_j=2|J_j|$. The peak is $2|\omega|\sqrt{\lfloor L^2/4\rfloor}$. The sweep fixes $\hbar=g_{\max}=1$ and even $L$, hence $\omega=1/L$. Only the odd three-cell check uses $\omega=1/(2\sqrt2)$.

The [017 ordered comparison](experiment_017_theorem.md) bounds a normalized observable difference by iterating the removal of one link on successively shorter suffixes. Each commutator costs $2g_j/\hbar$ and the ordered simplex has volume $t^d/d!$. The trace dual factor cancels the norm bound two on the difference of inputs. Since $\prod_j|J_j|=|\omega|^d d!$, the resulting distance bound is $M(4|\omega|t/\hbar)^d$ before clipping. For the cut amplitude, remove the last edge of a protected prefix ending at site $k$. Duhamel acting on the source gives the previous prefix endpoint amplitude integrated against $|J_{k-1}|/\hbar$, since the newly appended cell is empty in the comparison and the remaining propagator is unitary. Iterating from site one gives $E_L\le(|\omega|t/\hbar)^d$. The linear result below therefore recovers the [018 factorial bound](experiment_018_analytic_derivation.md).

## Exact-coefficient Duhamel proof

Fix a common dilated strategy. Suppress the rail index $r$ when unambiguous. Let $U$ be full evolution and $U_c$ the same evolution with only the last edge absent. Transport the source creator forward by $C^\dagger=Uc_{1r}^\dagger U^\dagger$, and likewise $C_c^\dagger$. Quadratic protected hopping makes the latter a linear combination of protected creators. All exterior operations are even, so they commute with it. With $b_r=c_{Lr}$ the omitted link is $V=J_d\sum_r(b_r^\dagger c_{dr}+c_{dr}^\dagger b_r)$. The CAR give $[a_i^\dagger a_j,a_k^\dagger]=\delta_{jk}a_i^\dagger$, hence
$[V,C_c^\dagger(s)]=J_d f_L(s)b_r^\dagger$ with norm $|J_d f_L(s)|$.

Differentiate $U(t,s) C_c^\dagger(s) U(t,s)^\dagger$ in $s$. The full lower-end derivative contributes $+i[H,\cdot]/\hbar$ inside the conjugation and the cut derivative subtracts the cut term. The endpoints are the transported creators. Common instantaneous exterior pulses drop out at each jump. Integrating and using unitary invariance yields $\|C^\dagger-C_c^\dagger\|\le E_L$.

Evolve a hypothetical empty changed chain with the same exterior input and strategy to $|\beta\rangle$, purifying as needed. The actual input gives output $C^\dagger|\beta\rangle$ with $C|\beta\rangle=0$. For every even accessible Hermitian contraction $O$,
$$
\langle O\rangle_r-\langle O\rangle_{\beta}
=\langle\beta|[C,O]C^\dagger|\beta\rangle .
$$
Indeed $CC^\dagger|\beta\rangle=|\beta\rangle$. Disjointness gives $[C_c,O]=0$. The commutator costs at most $2E_L$ per rail. Subtract both expectations and divide by two in trace duality to get $2E_L$. No particle-number assumption entered the full evolution.

## Protected picture and parity

Order the two logical source modes first, then the rest of the protected modes, then the exterior, with any neutral records included. Odd outside operators carry the source Jordan–Wigner parity string $P=(-1)^{n_{10}+n_{11}}$, where the subscripts are cell and rail. Even outside operators carry identity on the source. Graded mode reorderings implement this convention also in a hybrid with other chains.

Let $V_c(s)$ be the isolated protected many-body evolution. Changing the state by $V_c^\dagger$ has no effect on Bob's observables. It cancels the protected generator. Writing $F=e^{-iH_{\rm cut}s/\hbar}$, CAR give $V_c^\dagger c_{dr}V_c=\sum_{k=1}^d F_{dk}c_{kr}$. Thus $H'=H_{\rm ref}+W$ with

$$
W=J_d\sum_r\big(f_L b_r^\dagger c_{1r}+\overline{f_L}c_{1r}^\dagger b_r\big).
$$

All terms with $k>1$, the other devices and **all** exterior drives and records belong to $H_{\rm ref}$. Each remaining hopping has two outside fermionic factors. The strings cancel and $H_{\rm ref}=I_{\rm src}\otimes H_R$. Common dilated pulses are also of this form. In particular $[P,H_{\rm ref}]=0$, $\{P,W\}=0$. Discarding $W$ gives a common accessible output since the two preparations have identical remainder. The complex phase in $W$ is removable on the two terminals for evaluating its norm. The full two-rail calculation gives $\|W\|/\hbar=2\lambda$.

Let $R$ propagate $H_{\rm ref}$ including pulses. In its interaction picture the residual unitary $U_I$ starts at identity with generator $G=R^\dagger W R/\hbar$ in $i\dot U_I=G U_I$. Common pulses cancel. $G$ still reverses source parity and $A(t)=\int_0^t\|G\|=2E_L(t)$. Undoing $R$ **can** mix protected and accessible exterior modes. We compare on the whole complement after tracing only the source, then apply $R$ and the common final reduction. Undoing the isolated bulk picture need never be done on this reduced state because the physical terminal observables commute with $V_c$.

## Dyson bound

The norm of the $n$-insertion term is at most $A^n/n!$ by submultiplicativity and symmetry of the product of scalar norms on the ordered simplex. This needs no commutation of operators at different times. Absolute convergence and $PGP=-G$ give
$$
U_e=(U_I+PU_IP)/2,\quad U_o=(U_I-PU_IP)/2,\quad
\|U_e-I\|\le\cosh A-1,\quad \|U_o\|\le\sinh A .
$$
For either input $\rho$ of definite source parity, $U_e\rho U_o^\dagger$ changes sign under conjugation by $P$. Its source partial trace is unchanged by that conjugation, so it vanishes. The adjoint vanishes as well. This equality holds as an operator on **every** remaining degree of freedom. Physical even effects on that complement have the ordinary source-first representation, including with private fermions.

Use $\|X\rho Y\|_1\le\|X\|\|Y\|$ for normalized $\rho$. Writing the even difference as $(U_e-I)\rho U_e^\dagger+\rho(U_e^\dagger-I)$ and using $\|U_e\|\le\cosh A$ gives
$$
D(\sigma_b,\sigma_{\rm ref})
\le \tfrac12[(\cosh A-1)(\cosh A+1)+\sinh^2 A]
=\sinh^2 A .
$$
Source trace contracts each Hermitian difference, and the remaining common channel contracts distance. Triangle inequality proves the proposed $2\sinh^2(2E_L)$.

## Stronger bound from a fixed source column

Write $B_b|\psi\rangle=|b_L\rangle\otimes|\psi\rangle$. On this column, $W$ can only remove the occupied source rail or fill the empty one. These contributions end in orthogonal source states $|00\rangle,|11\rangle$. Each exterior annihilator or creator is a contraction, including its sign. Since $R$ acts on the complement alone,
$$
B_b^\dagger G B_b=0,\qquad
\|G B_b\|=\|B_b^\dagger G\|\le\sqrt2\,\lambda .
$$
The norm holds uniformly over the whole exterior, regardless of particle injection. Differentiate $U_I(t,s)B_b$ in its lower endpoint, placing the first perturbation directly on the input. Unitarity gives $\|(U_I(t)-I)B_b\|\le\sqrt2 E_L(t)$. Compress the equation of motion to $K_b=B_b^\dagger U_I B_b$. The zero diagonal lets us subtract identity in the integrand, whence
$$
\|K_b-I\|\le\int_0^t \sqrt2\,\lambda(s)\sqrt2\,E_L(s)\,ds=E_L(t)^2 .
$$

After tracing the source the exterior state is $K_b\rho_R K_b^\dagger+Q_b$ with $Q_b\ge0$ the sum from the other three orthogonal source outputs. $K_b$ is a contraction, so $\|K_b\rho_R K_b^\dagger-\rho_R\|_1\le2E_L^2$. Conservation of trace implies $\|Q_b\|_1=1-\operatorname{Tr}(K_b\rho_R K_b^\dagger)\le2E_L^2$. The reference distance is at most $2E_L^2$ after the factor one half. Comparing both inputs proves $4E_L^2$.

## Composition, closure and leading power

For a fixed strategy and fixed classical data change one differing input at a time. Conditional product preparation ensures a common exterior in each comparison. Joint boundary operations are retained unchanged throughout. Sum by triangle inequality, cap at one, then take the supremum and the operational closure as defined in the game. There is no assumption that the output remains a product.

The unique shortest path to the cut endpoint has $d-1$ hops. The next paths have at least two more. Integrating its absolute leading coefficient gives $E_L=(|\omega|t/\hbar)^d+O(t^{d+2})$ for fixed nonzero couplings. The exact passive terminal probability is $p=\sin^{2d}(|\omega|t/\hbar)$ by the spin-$d/2$ rotation. The two commuting terminal alternatives share precisely the erasure outcome. Thus $1-(1-p)^M$ is achievable. With $x=|\omega|t/\hbar$ and fixed $M,L$,
$$
M x^{2d}(1+O(x^2))\le D_{\rm active}^{(M)}
\le 4M x^{2d}(1+O(x^2)).
$$
The lower expansion denotes the passive distance. This proves order $\Theta(t^{2d})$ for the optimum, without identifying its leading coefficient. The linear and proposed Dyson envelopes have leading terms $2Mx^d$ and $8Mx^{2d}$ respectively. The fixed-$M$ expansion has no uniform large-budget interpretation beyond its small-signal regime.
