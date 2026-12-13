# Experiment 022 — Conditional timed escrow theorem

## Model

Fix a session with $K$ protected registers and one independent, authenticated uniform challenge $S$ with $|S|=a$, where $0<a<K$. A complete classical preimage is $w=m\parallel r$. Before the challenge a classical functionality fixes one authenticated commitment to $w$ and every labeled pair $(y_i,d_i)$ with $y_i\oplus d_i=w$. It permanently associates the labels with distinct physical registers. Its public interface exposes only authorized selective openings and the authorized opening results. The ideal functionality privately knows $w$.

Each register is a collection of independent dual-rail chains. Conditional on an honest label, the source has one excitation on the declared rail per encoded symbol, and other cells are vacuum. Retained sources, interior links, custody and the start clock are protected. A malicious receiver operates on the combined output boundaries with arbitrary admissible even interventions and private memory. Sacrificed input access is authorized after the challenge and those registers are removed. In the separate soundness game the receiver is honest and the depositor can supply arbitrary quantum inputs and keep a purification. Initialization and access assumptions are identified in the [assumptions register](experiment_022_assumptions.md).

The ideal scheduled forced clock is $T_{\mathrm{release}}=\pi\hbar/(2\omega)$. Early hiding is certified only through a target-dependent $T_{\mathrm{hide}}\le T_{\mathrm{release}}$. This statement concerns honest-user secrecy until an intentional valid voluntary disclosure. It includes the full permitted transcript and the accept-or-abort flag, and excludes the voluntary disclosure itself.

## Joint physical recoverability

For fixed labels let $P_i=|\Psi_i(y_i)\rangle\langle\Psi_i(y_i)|$ be the exact codeword preparation projector, including vacuum, and $Q_i=I-P_i$. Each

$$
A_S=\bigotimes_{i=1}^K M_{i,S},\qquad
M_{i,S}=\begin{cases}P_i&i\in S\\Q_i&i\notin S\end{cases}
$$

is an orthogonal projection and $A_S A_{S'}=0$ for different subsets because one factor contains $P_iQ_i$. Hence the mean has norm at most $1/\binom{K}{a}$ on the complete deposit, or after tensoring with identity on any private purification. Conditioning on an authenticated fixed classical label record gives the same bound. Summing over that record preserves the bound. Local instruments on a purification cannot increase the subnormalized mass selected for an accepting response for a fixed challenge. The full set of responses, including refusal, sums to the unchanged marginal. The fixed projectors apply to all valid responses. Refusal after an audit outcome can only remove weight from the all-pass branch.

In the engineered quadratic link family $J_j=\omega\sqrt{j(L-j)}$, the one-particle Hamiltonian is the spin rotation generator with uniformly spaced spectrum after rescaling. At the scheduled time it mirrors each source mode to its corresponding terminal mode up to phase. Second quantization mirrors the occupation projectors. Correct dual-rail terminal occupations give the expected symbol, hence the fixed decoder returns $y_i$. The pulled-back failure effect $F_i$ for this expected-label decoding is positive and satisfies $F_iP_i=0$ and $F_i\le Q_i$. For ideal product effects, even on an entangled input, the no-valid-candidate event is bounded by $\bigotimes_{i\in S}P_i$ times $\bigotimes_{j\notin S}F_j$ in authenticated factor order. One correct decoded label with its already opened mask supplies $w$. This gives

$$
\Pr[\mathrm{accept}\land\mathrm{no\ valid\ candidate}]\le\epsilon_{\mathrm{audit}}
=\binom{K}{a}^{-1}.
$$

Preparing exactly the $a$ target registers correctly and all others as valid but wrong codewords attains the bound for a unique validator. Entangled superpositions of such named patterns also attain it. For acceptance probability $p>0$ the conditional failure bound is $\min(1,\epsilon_{\mathrm{audit}}/p)$. A saturator fails on every accepted batch.

## Voluntary and forced consistency

Two distinct validated complete preimages in the same authenticated session violate *unique-preimage binding*. The event may involve a voluntary and a forced result or two validated forced candidates. In the ideal functionality its probability is zero. In a concrete replacement it is bounded by the corresponding session-bound classical binding advantage, after accounting for any simulation or extraction error used in the reduction. Binding only to the message $m$ would justify conflict comparison on $m$ and would require explicit changes to the validation rule. Our rule compares the full canonical preimages.

No candidate and two distinct candidates are disjoint output statuses. With a justified uniform noisy bound $\epsilon_{\mathrm{local}}$ and an independent common hardware flag of probability $\gamma$, one possible union bound for either recoverability failure after acceptance or any validated disagreement is

$$
(1-\gamma)\epsilon_{\mathrm{local}}+\gamma
+\delta_{\mathrm{label}}+\delta_{\mathrm{bind}}+\delta_{\mathrm{other\ hardware}} .
$$

Here $\delta_{\mathrm{label}}$ measures the error of realizing the fixed-label relation and preserving the joint device state, $\delta_{\mathrm{bind}}$ accounts for distinct validated preimages in that session, and $\delta_{\mathrm{other\ hardware}}$ covers explicitly modeled deviations outside the calibrated effects and common flag, such as incorrect routing. The sum may be capped at one. Terms without a justified bound remain unknown. Release noise already represented in $\epsilon_{\mathrm{local}}$ contributes once. The same issue applies to a clock failure already included in the shared flag.

## Complete early view

Fix a challenge $S$. The reveal vector $(y_S,d_{\bar S})$ is uniform independently of $w$ by the one-to-one XOR change of the independent masks. In the ideal model the authenticated handles are independent of the secrets, and the admissible messages and all audit observations are part of Bob's output. Given that common reveal vector and a pair $w,w'$, the sacrificed inputs match. Honest retained physical inputs are products after fixing the masks and preimage. The number of differing physical symbols is

$$
h(w,w',d)=\sum_{j\notin S}d_H(c(w\oplus d_j),c(w'\oplus d_j))\le (K-a)H_c .
$$

For one symbol the protected quadratic creator argument gives a trace-distance bound of at most $\min(1, 2(\omega t/\hbar)^{L-1})$. It compares the source creator with evolution in the isolated quadratic interior cut at Bob's last link. The difference is bounded by the first path from source through that link, with the iterated integral bounded by $\prod_{\ell}|J_\ell|(t/\hbar)^{L-1}/(L-1)!$. The uniform bound allows a common surrounding system and any even boundary strategy. A hybrid replaces differing symbols one at a time and treats all other devices, including accessible sacrificed devices, as part of that common system. Bob can keep every earlier measurement result and adaptively control all allowed boundaries. The resulting bound for the complete ideal view is

$$
D_{\mathrm{ideal}}(t)\le
\min\{1,2(K-a)H_c(\omega t/\hbar)^{L-1}\}.
$$

Disclosures may be modeled as pre-sampled common side information issued only at their declared times. Include the accept-or-abort flag as a classical register of the joint output. For events dependent on early observations this retains all branches without postselection. If acceptance probabilities for the two hypotheses are $p,q>0$, the conditional trace distance is bounded by $\min(1,D_{\mathrm{total}}/\min(p,q))$. Indeed, $2D_{\mathrm{total}}\ge\|p\rho-q\sigma\|_1+|p-q|$ on the flagged record, and the triangle inequality bounds $\min(p,q)\|\rho-\sigma\|_1$ by the right hand expression. No acceptance lower bound is automatic for a malicious receiver.

For an implemented layer whose *interactive joint view*, including allowed quantum side information, is statistically $\delta_{\mathrm{cl},w}$ away from ideal on hypothesis $w$, and whose physical interface differs by $\delta_{\mathrm{if},w}$ in that metric, add the errors of **both** hypotheses by triangle inequality. Pairwise simulator budgets already expressed as sums are added once. Simulation must preserve the timing and absence of early candidate verification in the ideal scenario. Given computational rather than statistical classical simulation, a compatible efficiently realizable hybrid yields a bound on efficient distinguishing advantage in the declared games. It gives no unconditional trace-distance guarantee for the actual public transcript. For equal priors the optimal binary guessing probability is $(1+D)/2$.

Transport during loading contributes to elapsed time. For a known uniform scalar schedule $H(t)=s(t)H_0$ with $s(t)\ge0$, use the accumulated effective time $\int s(t')\,dt'$, measured from physical preparation. The paused preparation also fixes the source effect used in the ideal admission proof. Independently bounded perturbations of total norm $\kappa$ add at most $2t\kappa/\hbar$ to the pair bound by comparing each hypothesis's controlled evolution with the ideal one. This comparison holds for admissible external controls common to both evolutions. The total norm includes every unintended link that could affect the complete view. An unknown coupling or unauthorized physical interface has no numerical budget by default. A passive snapshot curve or an earlier 95% decoding time supplies no active hiding guarantee.

## Calibrated noise and repeated attempts

For each conditional product-effect model require $0\le E_i,F_i\le I$, $\|E_i-P_i\|_\infty\le\alpha_i$ and $P_iF_iP_i\le\eta_iP_i$ uniformly on fixed labels. Coherences between good and bad subspaces are allowed. To see the square-root correction, dilate $F$ to a projection $R$ by the isometry $Jx=(\sqrt F x,\sqrt{I-F}x)$ and set $\widetilde P=JPJ^\dagger$. For $D=R+\widetilde P-I$, $D^2$ commutes with $\widetilde P$ and $\widetilde P D^2\widetilde P\le\eta\widetilde P$. A positive eigenvector of $D$ must overlap with $\widetilde P$, since $R-I\le0$, hence its eigenvalue is at most $\sqrt{\eta}$. Compression yields $F\le Q+\sqrt\eta I$. Telescoping local tensor replacements gives $\epsilon_{\mathrm{audit}}+(a/K)\sum_i\alpha_i+((K-a)/K)\sum_i\sqrt{\eta_i}$, capped at one.

For common maxima $\alpha,\eta$ the implemented tighter comparison uses $E\le(1+\alpha)P+\alpha Q$ and either the symmetric failure bound above or $F\le\eta(1+1/v)P+(1+v)Q$ for $v>0$ by Young's inequality on the two components of $\sqrt F$. The diagonal mean is maximized over the total number of good positions, averaging the number of audited good positions by the hypergeometric distribution. Taking the minimum of the valid comparisons preserves the guarantee. An independent common-fault flag adds its own branch weight. Correlated detector errors can make all wrong words pass simultaneously and leave no valid candidate. Sampled honest performance does not establish a common-fault probability or a uniform adversarial calibration.

For at most $N$ sessions, suppose each challenge is fresh and uniform even conditional on the complete preceding history, including the adversary's ability to choose the next fixed labels and deposit. The conditional per-session bound and a union bound give $\min(1,N\epsilon_{\mathrm{audit}})$ for at least one joint failure in the ideal model. Cross-session entanglement is allowed if the current physical assignment and challenge independence hold and past results can be conditioned without granting Alice new access. With independent repetitions of a saturator the exact probability is $1-(1-\epsilon_{\mathrm{audit}})^N$. Accept-until-success gives this strategy eventual acceptance approaching one and failure conditional on eventual acceptance equal to one. Authentication prevents rechallenging one custodial batch. Limiting attempts across fresh sessions requires enforcement at the principal level. This repeated soundness result does not by itself compose concurrent transcript hiding, which would require a simulator and a physical norm budget for the concurrent interface.

See the detailed [quadratic locality proof](experiment_018_analytic_derivation.md), [payload hybrid](experiment_020_theorem.md) and [noisy comparison](experiment_021_soundness_theorem.md) for supporting derivations.
