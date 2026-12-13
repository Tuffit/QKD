# Composable classical payload hiding in physical PST rails

Let $w$ be a classical label with any distribution on $\{0,1\}^k$. A deterministic, publicly specified injective code maps $w$ to $c(w)\in\{0,1\}^n$. Each symbol is prepared as the corresponding one-particle rail excitation at the first cell of a separate Experiment 018 chain, with vacuum elsewhere. The physical state is a product **conditional on that entire codeword**. The classical code symbols can be correlated. The full device has no uncontrolled interactions between separate protected interiors in the ideal model.

Bob may jointly operate on all output boundaries and his private memory, including adaptivity and every even intervention allowed in Experiment 018. Each operation has the same rule for all hypotheses. The retained output includes the whole classical and quantum record at the deadline. Private inputs and external side information are independent of the label. A public secret-dependent transcript requires a separate treatment. The proof is for a classical payload and does not guarantee hiding for arbitrary coherent quantum encodings.

## Hybrid over differing physical symbols

Write $h=d_H(c(w),c(w'))$. Replace the states of the $h$ differing chains in order, using conditional product preparation to make each adjacent pair identical on all other input chains. For the changed chain, regard every other physical chain, Bob's memory and its own output cell as a single enlarged output subsystem. All dynamics or controls on the other chains live inside that subsystem. Any coupling of the changed chain to it follows the original output interface. The protected cells of the changed chain and the norms of their original links remain unchanged. There is no path into its protected interior through another register.

The ideal reference creator of Experiment 018 evolves in the isolated quadratic bulk of the changed register when its last link is cut. Even controls confined to the enlarged boundary commute with that cut creator. The inputs on the other chains are arbitrary fixed common states in that hybrid. They contain no information about which input state is used on the changed chain. Thus the exact same one-register creator comparison applies to the fixed joint strategy, with all enlarged outputs included in the bound. Tracing the extra degrees of freedom out of the enlarged output can only decrease its trace distance. The result also holds in the operational closure of finite admissible strategies. [Experiment 018 creator-operator proof](experiment_018_analytic_derivation.md)

Let $\delta_d(t)=\min\{1,2(\omega t/\hbar)^d\}$, with $d=L-1$. Triangle inequality over adjacent hybrids gives $D(w,w';t)\le \min\{1,h\delta_d(t)\}$. This holds uniformly in the common strategy before taking its supremum. For nonidentical physical rails, sum their individual bounds over differing indices. With $H_c=\max_{w,w'}d_H(c(w),c(w'))$, the maximum pairwise upper bound is

$$D_{\rm payload}(t)\le \min\{1,H_c\delta_d(t)\}.$$

Since $H_c\le n$, the chain-count formula follows by substitution. For the uniform engineered rail the diameter-based certificate is

$$T_{\rm cert}=\frac{\hbar}{\omega}\left(\frac{\epsilon_{\rm pair}}{2H_c}\right)^{1/d}.$$

A trace-distance bound of $0.02$ gives equal-prior distinguishing probability at most $0.51$ and advantage over chance at most $0.01$. Guessing the entire string can be difficult even while individual bits are accessible, so it is not the primary privacy metric. The same hybrid applies to the general Experiment 017 bound with full $\|V_j\|=2|J_j|$ and its product of link norms. The specialized creator proof requires the vacuum-plus-excitation preparation and a protected number-conserving quadratic bulk. [Experiment 017 locality theorem](experiment_017_theorem.md)

## Arbitrary classical input distributions

For a fixed strategy let $\sigma=\sum_{w'}p(w')\sigma_{w'}$. The trace norm of a classical block-diagonal state is the sum of its block norms, so

$$
\epsilon_{\rm cq}
=\sum_w p(w)D(\sigma_w,\sigma)
\le\sum_{w,w'}p(w)p(w')D(\sigma_w,\sigma_{w'}).
$$

Thus an all-pairs bound $\epsilon_{\rm pair}$ implies $\epsilon_{\rm cq}\le (1-\sum_w p(w)^2)\epsilon_{\rm pair}$, and in particular $\epsilon_{\rm cq}\le\epsilon_{\rm pair}$ for any classical distribution. Before clipping each pair bound, the expected Hamming distance gives a second bound,

$$
\epsilon_{\rm cq}
\le\delta_d(t)\sum_{i=1}^n 2p_i(1-p_i)
\le\frac{n}{2}\delta_d(t),\qquad p_i=\Pr(c_i(W)=1).
$$

Use the minimum of valid bounds. This argument does not require independent logical bits. For uniform payloads the collision factor is $1-2^{-k}$. It does not remove the need to model any secret-dependent side information Bob was given at preparation.

## Exact passive evidence and reliable release

In ideal passive evolution the occupation outcomes are commuting. A differing symbol distinguishes a given codeword pair if it is conclusive. The probability that every differing symbol erases is $(1-p)^h$, where $p=\sin^{2d}(\omega t/\hbar)$. Thus their exact passive trace distance is $1-(1-p)^h$. For a uniform uncoded payload, an erasure record revealing $s$ bits has posterior trace distance $1-2^{-s}$ from the uniform prior. Averaging the binomial count of revealed bits gives the exact passive $\epsilon_{\rm cq}=1-(1-p/2)^k$. For linear codes the analogous conditional expression uses the rank of the surviving columns in place of $s$.

Uncoded recovery with declared failure on any erasure succeeds with probability $p^k$. Filling every missing bit by a fair guess yields $[(1+p)/2]^k$ for the uniform uncoded case. These are different experiments. From $p^k=q$ the first unconditional recovery time is $(\hbar/\omega)\arcsin(q^{1/(2dk)})$. The first ideal window is symmetric about $T_{\rm PST}$. Coding uses the conditional probabilities of the actual decoder, with erasures and wrong conclusive outcomes tracked separately. Nothing in the hiding derivation assumes an honest decoder, a low bit error rate, or a sustained release plateau.

## Off-graph perturbations

For the same receiver strategy and same two inputs, a secret-independent Hamiltonian perturbation of the complete device with norm bound $K_{\rm tot}(u)$ adds at most $(2/\hbar)\int_0^t K_{\rm tot}(u)du$ to the ideal pair-distance bound. This is the operator-norm comparison from Experiment 017. A sum of separate supported perturbations of norms bounded by $\kappa_i(u)$ gives the valid global choice $K_{\rm tot}\le\sum_i\kappa_i$. The sum protects against a worst coherent norm and is not replaced by a root-mean-square across chains.

There is a sharper hybrid when the off-graph terms act only within their own chain. In each adjacent hybrid, delete **only** the perturbation on the changed chain and leave it in place everywhere else. All unchanged dynamics, including perturbations on other chains, lie in the enlarged output subsystem used in the one-chain proof. The hybrid's ideal comparison still satisfies the creator bound. Duhamel costs $(2/\hbar)\int\kappa_i$ only once for that hybrid, as an upper bound on the difference of the two-input distinguishing value through the norm-one terminal effect. Therefore

$$
D_{\rm actual}(w,w';t)\le
\min\!\left\{1,\sum_{i:c_i(w)\ne c_i(w')}
\left[\delta_d(t)+\frac{2}{\hbar}\int_0^t\kappa_i(u)du\right]\right\}.
$$

For a uniform static cap $\kappa$, this replaces the additive $2n\kappa t/\hbar$ by $2H_c\kappa t/\hbar$. The changed-chain argument requires the absence of cross-chain parasitic terms. With cross-chain terms of unknown support, use the **device-wide** additive correction and a bound on its total operator norm. At a chosen deadline with ideal upper bound $\delta_{\rm ideal}<\epsilon_{\rm pair}$, a uniform static per-chain cap for the global form is $(\epsilon_{\rm pair}-\delta_{\rm ideal})\hbar/(2nt)$, or the corresponding formula with $H_c$ for the chain-local hybrid. Phase-coherent transfer at release can remain good even when the allowed early-time perturbation budget is extremely small.

Local preparation or readout errors are modeled separately. Secret-independent input flips can be conditioned on without increasing the worst Hamming distance in the modeled bit-symmetric channels. Noise coupled to an environment needs an explicit access model before a closed-system certificate can be extended. The theorem does not authenticate an encoded preimage or link it to a voluntary opening.
