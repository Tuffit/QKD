# Experiment 021 — Quantum cut-and-choose soundness

## Model and statement

Fix integers $K>a>0$, a preimage $w$, and authenticated labels $(y_i,d_i)$ with $y_i\oplus d_i=w$. The labels and their assignment to physical registers are fixed before a uniform, independent challenge $S$ of size $a$. Let $\mathcal H_i$ be the protected register spaces. A malicious source may deposit any density operator on $\bigotimes_i\mathcal H_i$ entangled with its private memory. Put $P_i=|\Psi_i(y_i)\rangle\langle\Psi_i(y_i)|$, where $\Psi_i$ is the exact physical encoding, and $Q_i=I_i-P_i$. Classical verification and honest receiver behavior follow the [protocol specification](experiment_021_protocol_specification.md).

In the ideal model, the probability of accepting and recovering no validated preimage is at most $1/\binom{K}{a}$ per independently challenged batch. The statement also bounds the joint probability of a pass and all retained registers failing their expected-label readout. If one includes inconsistency in the definition of forced failure, add the probability of a distinct preimage passing validation. The theorem assumes a consistent, physical tensor register assignment and the prechallenge fixed-label property.

## Quantum proof and tightness

For one subset define

$$
A_S=\bigotimes_{i\in S}P_i\;\otimes\!\bigotimes_{j\notin S}Q_j,
\qquad A=\binom{K}{a}^{-1}\sum_{|S|=a}A_S .
$$

Tensor factors are written in their authenticated order. Each $A_S$ is a projection. For $S\ne S'$, a site in their symmetric difference contributes $P_iQ_i=0$, so $A_S A_{S'}=0$. Consequently $A^2=A/\binom{K}{a}$ and $\|A\|_\infty=1/\binom{K}{a}$ if at least one pattern has nonzero rank. For an arbitrary joint deposit and private memory $\rho_{DA}$, the event is bounded by $\operatorname{Tr}[(A\otimes I_A)\rho_{DA}]$.

For a fixed challenge, Alice can measure her private system, steer the physical marginal and selectively reply or refuse. The sum of subnormalized depot states for the replies that could lead to acceptance is positive and is bounded in positive semidefinite order by the unchanged depot marginal. This follows by summing all branches of Alice's local trace-preserving instrument, including refusal, with the partial trace over her memory. The same effects apply to every correct reply since the labels and physical assignment are fixed. Bob's verifier can schedule any public, premeasurement challenge messages first. If Alice replies after an audit outcome, only the all-pass outcome can contribute, and on that branch refusal can only decrease the joint event. A protocol that can change the projectors or physical assignment after the challenge needs a separate argument.

A state prepared in one pattern with exactly the $a$ named registers good passes exactly when that pattern is challenged. The joint *preparation* bound is attained. The joint *recovery* bound is also attained in ideal PST by replacing each other register with a different valid physical codeword that decodes to an invalid candidate under the fixed mask. Entangled superpositions of two saturating patterns attain the same norm. Conditional failure is at most $\min(1,\epsilon/p_{\rm accept})$ when $p_{\rm accept}>0$. It can be one for these states. At zero acceptance it is undefined.

## Physical link to forced recovery

An engineered number-conserving nearest-neighbor PST chain sends each source rail creation operator to its terminal counterpart times a known phase at $T=\pi/(2\omega)$. This follows from the single-particle mirror and second quantization. The phase cancels in each occupation projector. One particle in the specified source rail with vacuum background produces the correct terminal occupations. Since each symbol obeys this property, the fixed Experiment 020 diagnostic decoder returns the encoded masked value at $T$. All local readouts are even fermionic observables.

If $R_i$ is the sum of output effects yielding the expected $y_i$, then the pulled back failure effect is $F_i=U_i^\dagger(I-R_i)U_i$. It satisfies $0\le F_i\le I$ and $P_iF_iP_i=0$. Positivity gives $F_i^{1/2}P_i=0$, and thus $F_i=Q_iF_iQ_i\le Q_i$. No validated preimage implies failure of every retained expected-label decoder, because any correct masked value reconstructs $w$ with the retained mask. Independent register dynamics and separate readouts give the tensor effect $\bigotimes_{j\notin S}F_j$ even on entangled deposits. Tensor order and the preceding proof give the bound.

At the exact mirror time, checking source occupations of both rails suffices for these same output occupations even when other cells contain particles: the operator identity is a mirror of occupation observables on the entire Fock space. The source-only projector can nevertheless have high rank and does not authenticate bulk vacuum. Trusted initialization or independent vacuum verification is needed for equality with the full preparation projector, to control extra early signals, and for the noisy guarantee as calibrated here. The theorem excludes inter-register coupling and unprotected interior access. Pausing and starting transport at authenticated times fixes the audit and forced effects used above.

## Noisy quantum bounds

Assume product conditional effects on the fixed tensor registers, $0\le E_i,F_i\le I_i$, with

$$
\|E_i-P_i\|_\infty\le\alpha_i,\qquad P_iF_iP_i\le\eta_iP_i .
$$

These are uniform calibration constraints for every committed label. Empirical honest accuracy is insufficient. The norm assumption upper-bounds false acceptance anywhere in the bad subspace and false rejection on the good subspace.

**Coherent failure.** The map $Jx=(\sqrt F x,\sqrt{I-F}x)$ is an isometry, with $F=J^\dagger RJ$ for the first-block projection $R$. Put $\tilde P=JPJ^\dagger$ and $D=R+\tilde P-I$. Its square commutes with $\tilde P$ and $\tilde P D^2\tilde P=\tilde P R\tilde P\le\eta\tilde P$. A positive eigenvector of $D$ must have a nonzero component in $\tilde P$, since $R-I\le0$. Its eigenvalue is at most $\sqrt\eta$. Compressing $D\le\sqrt\eta I$ by $J$ yields $F\le Q+\sqrt\eta I$. The rank-one effect with unit ket $(\sqrt\eta,\sqrt{1-\eta})$ in a good/bad basis attains this shift. Also, for any $v>0$, Cauchy–Schwarz and $2xy\le x^2/v+vy^2$ applied to the two components of $\sqrt F\,x$ give

$$
F\le \eta(1+1/v)P+(1+v)Q .
$$

**Tensor comparison.** Replace one physical effect at a time with its ideal comparison $P_i$ or $Q_i$. Each difference is multiplied by positive contractions on the remaining factors. The resulting term is upper bounded by $\alpha_i I$ or $\sqrt{\eta_i}I$ on the full tensor product. Averaging over $S$ gives the bound

$$
\epsilon_{\rm local}\le \min\bigl(1,\binom{K}{a}^{-1}
   +\tfrac{a}{K}\textstyle\sum_i\alpha_i+
    \tfrac{K-a}{K}\textstyle\sum_i\sqrt{\eta_i}\bigr).
$$

No lower-order bound on $F_i-Q_i$ is needed. For common maxima $\alpha,\eta$, a tighter computable comparison first uses $E\le(1+\alpha)P+\alpha Q$ and either of the diagonal failure bounds above. For audit upper weights $e_g,e_b$ and release failure upper weights $f_g,f_b$, the norm of the averaged positive diagonal comparison is

$$
\max_{g=0,\ldots,K}\;
\sum_{j=\max(0,a-K+g)}^{\min(a,g)}
 \frac{\binom gj\binom{K-g}{a-j}}{\binom{K}{a}}\;
 e_g^{j}e_b^{a-j} f_g^{g-j} f_b^{K-g-a+j}.
$$

Here $g$ is the number of good positions and $j$ the number audited among those. The sum uses the convention $0^0=1$. Each positive $v$ yields a valid bound, hence so does minimizing over a finite grid and taking the minimum with the symmetric and telescoping bounds. When $\eta=0$, use $F\le Q$ directly. The exact spectra in the numerical study evaluate some noisy effects with nonzero good/bad coherences and check their majorants.

**Shared disturbances.** Marginal detector accuracies cannot generally be multiplied. When an independent common flag has probability $\gamma$, with a calibrated product-effect model on its normal branch, the bound is at most $(1-\gamma)\epsilon_{\rm local}+\gamma$. A common inversion flag at audit can make completely wrong physical codewords read as expected, so an unconstrained joint fault model can make the bound vacuous. For arbitrary correlated hardware use a justified bound on the actual joint effect or a verified coupling to a calibrated implementation. Add failure terms for the fixed-label functionality, preimage binding and custody/clock conditions only when those terms themselves are warranted, for example by a game reduction or a probability bound. Report validated-disagreement probability separately from absence of a validated candidate. The disagreement event is controlled by classical binding to the authenticated claim and preimage.

## Scope of the theorem

The joint bound is mathematical under exact projectors and exact transfer, or under the specified calibrated product effects. Completeness is one for honest deposits in the ideal model. Physical immutability is a hardware assumption. Hiding belongs to the honest-deposit, malicious-receiver analysis in the protocol specification. Neither the operator calculation nor the hash fixture proves a fixed-label post-quantum implementation, adversarial hardware calibration, or computational time-lock security. The proof uses direct operator orthogonality. Quantum sampling results provide context for the distinction between classical error sampling and statements on a joint state. [Bouman and Fehr, Sampling in a Quantum Population](https://arxiv.org/abs/0907.4246)
