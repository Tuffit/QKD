# Experiment 023 — Mathematical reconstruction

The statements below concern finite systems and their specified operational limits. They are independent arguments for the pinned [017](experiment_017_theorem.md), [018](experiment_018_analytic_derivation.md), [020](experiment_020_theorem.md), [021](experiment_021_soundness_theorem.md) and [022](experiment_022_security_theorem.md) claims. The [scope review](experiment_023_assumptions_review.md) states what must hold to use them. Norms without a subscript are operator norms. Distance means $D=\|\rho-\sigma\|_1/2$.

## 1. Propagation under active observation (017)

Take $L=d+1$ cells. Enlarge cell $L$ by Bob's entire lab. Hypotheses differ only in the sense that their restrictions to **the whole complement of cell 1** agree at time zero. Correlations across the first cut are allowed. Equal separate one-site marginals would be insufficient. For example, two complement bits can have opposite XOR and identical uniform marginals. Even the lab's individual subsystems could encode that distinction at time zero.

A finite boundary instrument with Kraus maps $K_{xj}$ has isometry $v\mapsto\sum_{xj}K_{xj}v\otimes|x,j\rangle$, since the squared maps sum to identity. Store each outcome and a copy used for dephasing. Control subsequent dilated operations on the stored outcome. Extend isometries by extra local space, retain the entire environment and delay partial trace until the end. This is one common strategy with different possible histories. Conditioning separately on favorite histories would change the distance. A finite adaptive schedule can use identity slots on inactive branches. Timing choices must themselves be boundary-local. Arbitrary finite private memory is allowed. Discarding registers or classicalizing them contracts distance.

Use even Hamiltonians and parity-respecting dilations for fermions. A Kraus operator of odd parity requires a compensating environmental parity change in the dilation. References are included in the lab. Even operators on disjoint physical regions commute in the CAR algebra. Jordan–Wigner strings do not give a new physical interface. Physical output states are parity invariant, so averaging a distinguishing observable with its parity conjugate retains its bias and cannot increase its norm. Equivalently use the operational dual on the even algebra. This convention matters for the odd auxiliary creator used below.

Remove all common onsite terms and local pulses in an interaction picture. The product of local unitaries conjugates each remaining link without enlarging its two-cell support or changing its norm. The boundary includes the entire lab in this statement. A controller acting directly on a protected site would break the reduction. Write $V_j(u)$ for the transformed links, $\|V_j(u)\|\le g_j(u)$ a.e. The common suffix generator is $H_j=\sum_{k=j}^d V_k$. Set $U_j(s,s)=I$ and $i\hbar\partial_t U_j(t,s)=H_j(t)U_j(t,s)$. Then $\partial_s U_j(t,s)=i U_j(t,s)H_j(s)/\hbar$.

For terminal Hermitian contraction $O$ on the enlarged lab let $X_j(s)=U_j(t,s)^\dagger O U_j(t,s)$. Its lower-time derivative is $-i[H_j(s),X_j(s)]/\hbar$. Compare $X_{j+1}(s)$ with $X_j(s)$ by transporting $X_{j+1}(u)$ back to $s$ with the larger suffix. The endpoint difference is

$$
X_j(s)-X_{j+1}(s)=\frac{i}{\hbar}\int_s^t
U_j(u,s)^\dagger [V_j(u),X_{j+1}(u)] U_j(u,s)\,du .
$$

For $j<d$ subtract $X_{j+2}(u)$ inside the commutator by disjoint support. For $j=d$, use $\|X_L\|\le1$. Thus $q_j=\|X_j-X_{j+1}\|$ satisfies $q_j(s)\le(2/\hbar)\int_s^t g_j(u)q_{j+1}(u)du$, with terminal majorant $q_L=1$. The factor two is the commutator inequality. Because $X_2(0)$ is supported on the complement, its pairing with the initial difference $\Delta$ vanishes. Taking the dual supremum gives $D\le\|\Delta\|_1 q_1(0)/2\le q_1(0)$. Hence

$$
D_{\rm act}(t)\le \min\left\{1,
(2/\hbar)^d\!\int_{0<u_1<\cdots<u_d<t}\prod_{j=1}^d g_j(u_j)\,d^d u\right\}
\le \min\left\{1,\frac{(2t/\hbar)^d}{d!}\prod_j\bar g_j\right\},
$$

where $\bar g_j$ are constant envelopes. The first link acts earliest. The comparison is uniform in strategies, hence survives a supremum and limits of attainable distinguishing probabilities. This gives no prescription for singular dynamics without a well-defined operational limit. Equal priors give $P_{\rm guess}=(1+D)/2$.

For $M$ conditional product preparations replace one input at a time. In each comparison absorb all unchanged apparatus into the enlarged boundary, with no cross-interior generator reaching the changed chain. The same joint adaptive map applies to all intermediate inputs. Sum distances and clip at one. Arbitrary entanglement between preparations with only marginal agreement need not admit this hybrid.

**Stress tests.** With units $\hbar=1$, take $H=ZXI+IYX$ on three spins, each link of norm one, initial states $|000\rangle,|100\rangle$. Since $H^2=2I$, tracing the first two spins gives $D=\sin^2(\sqrt2 t)$. At $t=10^{-3}$ the ratio to $2t^2$ is 0.99999933. Thus reducing the leading constant would already fail at depth two. Nonoverlapping edge pulses in the [tests](experiment_023_strategies.csv) also distinguish the two time orderings.

## 2. Engineered quadratic bulk (018)

Use two independent fermionic rails. One link on one rail has eigenvalues $0,0,J_j,-J_j$ in its two-mode Fock space. The two even rail terms commute, and their positive extrema occur simultaneously by occupying the two corresponding one-particle eigenmodes. The full link norm is $2|J_j|$. The chain uses $J_j=\omega\sqrt{j(L-j)}$ and $\omega=1/(2\max_j\sqrt{j(L-j)})$ in archive units. The one-body hopping norm on each cut is $|J_j|$.

In the symmetric subspace of $d$ two-level systems, $\omega\sum_{\ell}X_\ell=2\omega S_x$ connects the normalized weight $j-1$ and weight $j$ vectors with matrix element $\omega\sqrt{j(d-j+1)}$. This follows by counting single flips between the two uniform sums. Independent rotations give end amplitude $(-i\sin(\omega t/\hbar))^d$, probability $p=\sin^{2d}(\omega t/\hbar)$ and perfect mirror at $T=\pi\hbar/(2\omega)$. At $T$ every weight maps to its complement with the same phase $(-i)^d$. Number-conserving second quantization maps creators linearly by this one-body unitary because $[c_i^\dagger c_j,c_k^\dagger]=\delta_{jk}c_i^\dagger$. Products may acquire exchange signs. Occupation projectors mirror exactly on **all** number sectors. This ideal transfer calculation assumes undisturbed evolution.

### A boundary with pairing or feedback

Use the forward creator $C_b^\dagger(t)=U(t,0)c_{1b}^\dagger U(t,0)^\dagger$. Its derivative has sign $-i/\hbar$ times the generator commutator. Remove only $V_d$ to form $U_0$ and creator $C_{0b}^\dagger$. Its expansion is confined to protected cells, independently of even operations in the disconnected lab. Let $v(s)$ be its two rail coefficients in cell $d$. CAR give

$$
[V_d,C_{0b}^\dagger(s)]=J_d\sum_{\ell=0}^1 v_\ell(s)c_{L\ell}^\dagger,\qquad
\|[V_d,C_{0b}^\dagger(s)]\|=|J_d|\|v(s)\|_2 .
$$

The norm identity follows by rotating to one normalized fermionic mode. Differentiate $U(t,s)C_{0b}^\dagger(s)U(t,s)^\dagger$ in $s$. The cut generator cancels, leaving $i/\hbar$ times the transported commutator above. A simultaneous boundary pulse commutes with the cut creator and contributes no jump. Thus the true creator differs in norm by at most $e_b=|J_d|\int_0^t\|v(s)\|_2 ds/\hbar$. The true dynamics can leave every low-particle sector used to compute the comparison.

For the isolated one-body prefix ending at $k$, denote the end coefficient norm by $a_k$. Comparing to its last-link deletion, the amplitude at $k$ starts at zero for $k>1$. In the Duhamel integral the deleted-link propagator acts first and the longer-prefix propagator has norm one. Hence $a_k(t)\le |J_{k-1}|\int_0^t a_{k-1}(s)ds/\hbar$, with $a_1\le1$. Including the last step gives $e_b\le(t/\hbar)^d\prod_j|J_j|/d!=(\omega t/\hbar)^d$.

Evolve the common empty comparison input with the **actual** dynamics to $|\beta\rangle$, purifying any private state. Then $C_b|\beta\rangle=0$, and $C_b^\dagger|\beta\rangle$ is the normalized bit state. CAR imply

$$
\langle O\rangle_b-\langle O\rangle_\beta
=\langle\beta|[C_b,O]C_b^\dagger|\beta\rangle .
$$

The cut annihilator commutes with the even terminal $O$. For contractions each difference is at most $2e_b$. Subtracting both and applying trace duality gives $D\le e_0+e_1$. The conditional product hybrid gives $D^{(M)}\le\min(1,2M(\omega t/\hbar)^d)$. Beam splitters, parity-even local pair creation, non-Gaussian drives and reference modes at the boundary are allowed. Number-conserving quadratic onsite mixing preserves the prefix argument but generally changes the mirror. Protected pairing, quartic bulk dynamics, a general controlled bridge or uncontrolled bath invalidate the use of this particular creator calculation. A protected onsite pairing term can still fit 017.

An uncoupled, secret-independent spectator causes no change. Algebraically the comparison vector only needs to be a common state annihilated by both input modes, with both preparations obtained by the indicated creations. The archived vacuum suffices. A general filled, secret-correlated or misprepared background supplies no such guarantee. We retain the stated initialization for the combined protocol. Exact occupation mirroring alone does not certify initialization.

### Endpoint checks

Since $\prod_j g_j=(2\omega)^d d!$, the general bound becomes $M(4\omega t/\hbar)^d$. For pair distance 0.02 the general and quadratic endpoints are $\hbar(0.02/M)^{1/d}/(4\omega)$ and $\hbar(0.01/M)^{1/d}/\omega$. For $M$ repeats of **one** uniform bit, passive guessing is $1-(1-p)^M/2$. Solve $p=1-0.1^{1/M}$ for the first 95% guess. These results use one normalized bond and $\hbar=1$.

| Cells | General, M=1 | Quadratic, M=1 | First 95% guess | Mirror |
|---:|---:|---:|---:|---:|
| 8 | 1.143721 | 4.143580 | 11.586125 | 12.566371 |
| 16 | 3.081735 | 11.770276 | 23.792574 | 25.132741 |
| 32 | 7.051549 | 27.582514 | 48.400456 | 50.265482 |
| 64 | 15.036689 | 59.488627 | 97.914059 | 100.530965 |

At fixed budget, $\omega\sim 1/L$ and the mirror time grows linearly. General and quadratic fractions of the mirror approach $1/(2\pi)$ and $2/\pi$. For fixed passive threshold $p_*$ the advance before mirror is asymptotic to $(\hbar/\omega)\sqrt{-\log(p_*)/d}$. At fixed distance and large $M$ the active endpoints scale as $M^{-1/d}$ and the passive time as $M^{-1/(2d)}$. These limits cannot justify ignoring a budget exponential in distance.

## 3. Classical payloads (020)

Condition on each classical word and all public randomness. Physical chains are a product conditional on these values. Logical symbols can be perfectly correlated. For a fixed decoder-independent joint strategy, use intermediate preparations differing on exactly one of the $h=d_H(c(w),c(w'))$ changed coordinates. They need not be codewords. The comparison requires a physical strategy defined on those inputs. Each step costs at most $\delta_d(t)$ from the relevant theorem, so $D_{ww'}\le\min(1,h\delta_d)$. If the classical transcript itself distinguishes the inputs, that cost is separate.

For prior $\pi$, let $\bar\rho=\sum_w\pi_w\rho_w$. Block trace norm and convexity give

$$
D(\rho_{WB},\rho_W\otimes\bar\rho)
=\sum_w\pi_w D(\rho_w,\bar\rho)
\le\sum_{w,w'}\pi_w\pi_{w'}D_{ww'}
\le (1-\sum_w\pi_w^2)\epsilon_{\rm pair}.
$$

Alternatively average Hamming distance over independent words to get $\delta_d\sum_i2p_i(1-p_i)\le n\delta_d/2$, with $p_i$ the marginal probability of symbol one. A guess-and-compare measurement gives $P_{\rm guess}(W|B)\le\max_w\pi_w+D_{\rm cq}$. These are classical-input statements. They give no diamond-norm guarantee for a coherent message oracle or secrecy against pre-existing side information that already determines the word.

Passive outputs commute. Each symbol yields its value with probability $p$ or a common erasure otherwise. The pairwise common mass is $(1-p)^h$. For uniform uncoded $k$ bits, complete conclusive recovery is $p^k$, optimal guessing with guesses on erasures is $((1+p)/2)^k$, and cq distance is $1-(1-p/2)^k$. For surviving linear observations of rank $s$, posterior support has size $2^{k-s}$ for a uniform input. Its distance from prior is $1-2^{-s}$. Unique erasure recovery by solving all equations needs rank $k$. These formulas separate reliable recovery, receiver information and unconditional guessing.

### Independent coding reconstruction

Pad the last data block $(a,b,c,d)$ on the right with zeros. Append the four XORs $abc,abd,acd,bcd$ (here juxtaposition denotes XOR) to the **unpadded** data. Enumerating all nonzero differences gives minimum weight four at all widths and diameters $4,4,4,8$. For 257 bits, 64 complete blocks and one shortened block give length 517 and diameter 516. Uncoded both are 257. The bounded decoder accepts a unique center with $2e+s<4$ for $e$ wrong surviving symbols and $s$ erasures. Two centers meeting this test would differ in at most $s+e_1+e_2<4$ positions. The [exhaustive comparison](experiment_023_coding.csv) includes all $3^5+3^6+3^7+3^8=9,720$ observations. At width four, 149 survivor masks have full rank, including 56 outside the declared radius. A rank decoder could exploit those masks, while the archived decoder refuses them. We used the archived decision rule.

Under pure erasures the per-block success is $\sum_{s=0}^3\binom ns(1-p)^s p^{n-s}$. For symmetric errors and erasures use linearity to send zero and sum ternary pattern probabilities by output type. For independent blocks with probabilities $(g_i,b_i,f_i)$ of correct, wrong and refused, success is $\prod g_i$, wrong is $\prod(g_i+b_i)-\prod g_i$, and refusal is $1-\prod(g_i+b_i)$. The implementation accumulates disjoint events directly for small tails. A common inversion sends the full zero block to the all-ones codeword. For the one-bit shortened block, all ones is one error from the nonzero codeword. Thus the complete 257-bit word can be wrong without decoder refusal. Widths two and three do refuse that particular pattern.

Conditional on a shared draw $z$, let $(G_z,B_z,F_z)$ be whole-word masses. With $r$ conditionally independent identical registers, unique correct validation misses all candidates with probability $\mathbb E_z[(B_z+F_z)^r]$. Taking the first non-refusal without validation gives wrong mass $\mathbb E_z[B_z\sum_{j=0}^{r-1}F_z^j]$. For independent fresh symbol draws mix the single-symbol channels before computing word probabilities. A common deterministic fault is one branch of the outer expectation. None of these computations supplies a worst-case effect calibration.

## 4. Admission and recovery (021–022)

Fix the entire authenticated classical assignment before the independent uniform challenge. Let $P_i$ be the exact expected preparation projector for register $i$, $Q_i=I-P_i$ and $C=\binom Ka$. For each subset $S$ use the original register order, with $P_i$ on $S$ and $Q_i$ elsewhere. Each product $A_S$ is a projection. Distinct subsets differ at a factor where $P_iQ_i=0$, so $\sum_S A_S$ is a projection. The mean has norm $1/C$ when any pattern is nonzero, as here. The argument is unchanged after tensoring identity on a private reference or averaging over fixed classical assignments. Even local effects on disjoint fermionic registers have the requisite product representation.

A challenge-dependent instrument on a purification can select an accepting response. Summing over **all** responses leaves the original deposit marginal $\rho$ unchanged. Hence the subnormalized responding state $\rho_S^{\rm yes}$ is bounded above by $\rho$ for each challenge, even when the choices differ across challenges. Inserting a positive effect preserves this trace inequality. Refusing after a test can only delete accepted paths. This needs immutability, a unique common label test for all valid responses, and no renewed access to unmeasured registers. Unconditional averaging gives at most $1/C$. Renormalizing after response would invalidate the proof.

Let $F_i$ denote failure to recover the expected label from **that** register with the specified honest measurement. At mirror time the output occupation pair on every chain pulls back to its source pair. The prescribed decoded word is certain on $P_i$, so $P_i F_i P_i=0$. Positivity gives $\sqrt{F_i}P_i=0$, whence $F_i=Q_iF_iQ_i\le Q_i$. The statement holds for the complete decoder because the codeword has a unique radius-zero center. A correct label combined with the correct pre-opened mask supplies $w$. Searching every retained candidate makes the no-valid-candidate effect at most the product of the $F_i$ on retained factors. This requires product instruments or a justified joint domination, even if the input state is entangled. It also needs a validator that accepts the fixed witness. Thus $\Pr(\mathrm{accept}\land\mathrm{no\ valid\ candidate})\le1/C$.

A source occupation test is a larger projector than the full preparation projector. Its rank on a single unconstrained chain is $2^{2(L-1)}$. At exact mirror the terminal success effect for that pattern pulls back to **this larger projector**, even with extra particles. Thus a wrong background alone cannot defeat ideal occupation recovery on a source-correct state. The source test implements the rank-one preparation test only on the initialized subspace. Without initialization their norm difference is one. A source-projector recovery proof is possible at exact mirror, but substituting it for the full preparation in a calibration, hiding or perturbed-timing claim demands a separate argument.

Choose $a$ named positions to contain correct words and all other positions to contain different valid codewords. Exactly one challenge accepts and then every forced candidate is wrong. A superposition of distinct such product patterns also saturates since the audited factors select one pattern at a time. This gives tightness for a unique validator with wrong words available. At $p_A>0$ the conditional bound is $\min(1,1/(Cp_A))$. Equality to **one** occurs precisely when the accepted mass with at least one valid candidate is zero. Thus $p_A\le1/C$ is necessary and alone insufficient. For any $0<p_A\le1/C$ a saturator with extra random refusal realizes one. For zero acceptance the conditional probability is undefined. Support on the correct pattern count alone need not cause failure since $Q_i$ includes decodable states.

## 5. Coherent noise

Assume positive contractions $E_i,F_i$ on the assigned factors, uniformly $\|E_i-P_i\|\le\alpha_i$, $P_iF_iP_i\le\eta_iP_i$. Use $Jx=(\sqrt F x,\sqrt{I-F}x)$, $R=\mathrm{diag}(I,0)$ and $P'=JPJ^\dagger$. Then $J$ is isometric, $J^\dagger RJ=F$ and $P'RP'\le\eta P'$. For $X=R+P'-I$, direct expansion gives $X^2=I-R-P'+RP'+P'R$, commuting with $P'$, and $P'X^2P'=P'RP'$. Any eigenvector with positive eigenvalue $\lambda$ must have a nonzero $P'$ component because $R-I\le0$. That component is an $X^2$ eigenvector, so $\lambda^2\le\eta$. Compress to obtain $F\le Q+\sqrt\eta I$. This shift is sharp for $P=|0\rangle\langle0|$ and $F$ projecting onto $(\sqrt\eta,\sqrt{1-\eta})$. The largest eigenvalue of $F-Q$ is $\sqrt\eta$, excluding a general additive $\eta$ correction.

Alternatively split $\sqrt F x$ using $P+Q=I$. Bound twice the cross product by $v^{-1}\|\sqrt F Px\|^2+v\|\sqrt F Qx\|^2$ for any $v>0$. This gives $F\le\eta(1+1/v)P+(1+v)Q$. Also $E\le(1+\alpha)P+\alpha Q$. For the additive comparison telescope the actual contraction factors against the ideal contractions. Each replacement difference is bounded **above** by its scalar error times identity. Tensoring with the other positive contractions preserves this upper inequality. Averaging gives

$$
C^{-1}+\frac aK\sum_i\alpha_i+\frac{K-a}K\sum_i\sqrt{\eta_i}.
$$

For uniform maxima choose $(u,w)=(\sqrt\eta,1+\sqrt\eta)$ or $(\eta(1+1/v),1+v)$ on good and bad failure subspaces. At $\eta=0$ use $(0,1)$. Products of the positive diagonal majorants preserve order even if their norms exceed one. In a sector with $g$ good positions the mean is bounded by

$$
\sum_{j=\max(0,a+g-K)}^{\min(a,g)}
\frac{\binom gj\binom{K-g}{a-j}}{C}
(1+\alpha)^j\alpha^{a-j}u^{g-j} w^{K-a-g+j}.
$$

Use $0^0=1$. Maximize over $g$ for each comparison, then minimize over the symmetric, 81 positive trial weights, additive and trivial bounds. Each is valid separately in exact arithmetic. No global optimality or directed rounding follows from the grid. Random coherent tests and local optimizations in the [effect table](experiment_023_effects.csv) are lower witnesses for the true worst case.

A common flag of probability $\gamma$ gives $(1-\gamma)U+\gamma$ if the good branch satisfies all premises including challenge independence. More general conditioning works with valid conditional bounds and a preserved challenge law. A shared draw typically gives an average of products, not a product of averages. A correlated device without conditional product structure or a direct joint bound remains uncalibrated.

## 6. Off-graph perturbations

Compare the fully dilated common strategy under $H$ and $H+K$. The derivative of the relative propagator has norm at most $\|K(s)\|/\hbar$. All common local pulses cancel. Purifying either input, its output trace distance is at most the vector difference norm, bounded by the same integrated norm. Apply triangle inequality to the two hypotheses to get

$$
D_{\rm actual}(t)\le \min\left(1,D_{\rm ideal}(t)+\frac{2}{\hbar}\int_0^t\|K(s)\|ds\right).
$$

A scalar multiple of the full identity is a global phase and can be subtracted at each time. For a Hermitian generator the optimal scalar is the midpoint of the extreme eigenvalues. A control-dependent phase on a coherent branch need not be global. The factor two can be approached by a direct unit-norm $ZIX$ bypass of an otherwise idle chain with the spin inputs above. The observed distance is $|\sin(2t)|$ while the unperturbed distance is zero. This is a perturbation example outside the original nearest-neighbor premise. A newly readable port is a different channel, with no automatic Hamiltonian norm budget.
