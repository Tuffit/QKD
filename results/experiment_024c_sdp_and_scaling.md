# 024C F | Fixed-schedule semidefinite certificates and small-time scaling

## Classification

* **VERIFIED.** The tester normalization, causal process and dual inequalities below, the archived repaired dual caps and the independently constructed feasible primal objective bounds hold for the two-cell midpoint schedule.
* **UNRESOLVED.** The feasibility of the actual archived primal iterates cannot be checked from the recorded scalars. The original raw solver matrices were not saved. Two reported signed gaps are negative. They cannot be exact gaps of jointly feasible points.
* **NUMERICALLY REPRODUCED.** The archived primal estimates are consistent with the new intervals to roughly $1.1\times10^{-6}$. Their last digits are not certified.
* **REFUTED as an inference.** Restricting a supremum to a fixed schedule makes it smaller or equal. An upper bound on that smaller quantity does not automatically bound the unrestricted game.
* **VERIFIED.** The short-time exponent follows from B and C together with the passive law, independently of the SDP or the equivalence proposition.

## 1. Convention and constraints

There is one chain of two cells. The terminal starts in vacuum. There is no initial pulse, one intervention at $t/2$ and a final decision at $t$. Each nontrivial wire has dimension 4. The initial input is trivial. Use unnormalized Choi matrices in order final output $Y$, returned system $X$, first output $I$. Let $\psi_b(k,i)$ denote the first drift amplitude and $V_{eo,kx}$ the second drift. Set
$$
v_{b,e}(o,x,i)=\sum_k V_{eo,kx}\psi_b(k,i),\qquad
J_b=\sum_e v_{b,e}v_{b,e}^*,\qquad \Delta=J_0-J_1 .
$$
Positivity follows from Gram form. Contracting over $o,e$ uses the second drift's column orthogonality, giving $\operatorname{Tr}_Y J_b=1_X\otimes\rho_{b,I}$. Normalization of $\psi_b$ gives $\operatorname{Tr}\rho=1$ and $\operatorname{Tr}J_b=4$. This is exact for the true process.

A laboratory isometry from $I$ to $X$ and memory has amplitudes $W_{xm,i}$. The two tester effects sum to $1_Y\otimes H$, where $H_{xi,x'i'}=\sum_m\overline{W_{xm,i}}W_{x'm,i'}$. Thus $\operatorname{Tr}_X H=1_I$. Conversely factor a positive $H$ as a Gram matrix. The trace condition makes the factors an isometry. Conjugating a positive tester decomposition by the inverse square root of its sum on its support gives a POVM there. Via the Gram isometry this is the final laboratory measurement, with arbitrary completion on the kernel.

Consequently one event has probability difference $\operatorname{Tr}(\Delta T)$ under
$$
T\succeq0,\quad 1_Y\otimes H-T\succeq0,\quad H\succeq0,\quad \operatorname{Tr}_X H=1_I .
$$
Maximization gives distance, with no additional factor two. For every $Z\succeq0$, $Z\succeq\Delta$, $1_X\otimes Y_0\succeq\operatorname{Tr}_Y Z$,
$$
\operatorname{Tr}(\Delta T)\le\operatorname{Tr}(ZT)
\le\operatorname{Tr}[(\operatorname{Tr}_Y Z)H]
\le\operatorname{Tr}(Y_0).
$$
These are the Lagrange dual constraints, obtained by assigning $Z$ to the tester upper inequality and $Y_0$ to the normalization equality. Strict interior points include $H=1/4$ and $T=1/8$ times the corresponding identities. The process is real after a terminal phase change, so averaging with complex conjugation preserves feasibility and value. No qubit parity condition enters this SDP. F inherits the upper bound from inclusion even without the reverse simulation.

## 2. Independent arithmetic

[The checker](../experiments/experiment_024c_cones.py) uses no archived process builder, optimizer or positivity test. It builds the real drift directly from two rail exchange rotations with angle $t/4$. The single-excitation block in terminal-occupied, source-occupied order is $((c,s),(-s,c))$ with $c=\cos(t/4),s=\sin(t/4)$ after the gauge $i^{N_{\rm terminal}}$. In Q a sign at each endpoint accounts for terminal zero crossing protected rail one. S has no such sign.

For $0\le t/4\le1/2$ take 20 alternating terms, then floor to $B=2^{90}$ units per one. The omitted term is below $1/B$ and each entry error below $2/B$. All approximated entries have magnitude at most one. The two-rail product error is below $4/B$ per entry. An amplitude is the sum of four products of two drift entries, so its magnitude is at most four and error at most $32/B$. For each Gram entry sum over four final protected labels. The two-hypothesis difference error is at most $2048/B$ per entry. Floor the difference once to the grid $N=2^{42}$. The spectral error is at most $64(2048/B+1/N)<65/N$. Causality follows analytically for the true process. The estimated maximum residual for the approximate rational Gram matrices is below $1.20\times10^{-26}$.

**Dual.** Read the archived integer $Z,Y_0$ numerators. For S, form the candidate by retaining equal wire-charge blocks of $Z$, conjugating by the graded signs and retaining the diagonal of $Y_0$. Validity of this prescription is unnecessary to trust the answer. Each candidate is checked *against its own independent process* by testing positivity of
$$
Z,\quad Z-\widehat\Delta-65\,1,\quad 1_X\otimes Y_0-\operatorname{Tr}_Y Z
$$
in integer numerator units. The reserve covers operator error by Löwner order. For each symmetric matrix, fraction-free symmetric elimination computes the leading principal minors with exact divisions. Positive minors certify positive definiteness by Sylvester's criterion. A zero pivot would be inconclusive for semidefiniteness and is rejected. Neither Cholesky rounding nor a numerical eigenvalue tolerance enters this test.

**Primal.** The [024 dual archive](experiment_024_duals.json) contains no primal matrix. For each model we independently seek an interior point near the earlier scalar value. We use real block variables $C=2T-1_Y\otimes H$ and $H$, with a common positive margin on $1_Y\otimes H\pm C$ and the earlier estimate minus $10^{-6}$ as the numerical feasibility target. Block selection by total rail charge only narrows the set of candidates. Final tests use full matrices. The centered objective has the required factor $1/2$ because the two normalized processes give identical total tester probabilities.

CLARABEL returned `optimal_inaccurate` for all six margin problems. Rounded entries of $H,T$ are taken only as proposals. Correct $\operatorname{Tr}_X H$ exactly by adding its grid discrepancy to the first returned diagonal block. Check that equality, the symmetry and positive leading minors of $H,T,1_Y\otimes H-T$. With $T$ now denoting its integer numerator, the exact lower bound is
$$
\frac{\operatorname{Tr}(\widehat\Delta T)-65\operatorname{Tr}T}{N^2}.
$$
Indeed $T\succeq0$ and the same spectral reserve applies. The run recomputes primal candidates rather than trusting rounded scalar reports. Candidate coordinates are not part of the archived evidence. The verifier checks them in memory on every run. Different solvers can yield different valid lower endpoints.

| Deadline | Midpoint | S lower | Q lower | Common upper, rounded out |
|---:|---:|---:|---:|---:|
|0.5|0.25|0.08804193500763|0.08804193500321|0.08804295450341|
|1|0.5|0.31816014474200|0.31816014474547|0.31816116348160|
|2|1|0.84742415088810|0.84742415088895|0.84742522498005|

The [directed results](experiment_024c_sdp.csv) include exact upper numerators and raw solver status. These statements apply to this schedule alone. Strong duality identifies the two exact SDP optima. It does not certify any floating solver output.

## 3. Scaling

Let $d=L-1$, $x=|\omega|t/\hbar$ with $L\ge2$, $M\ge1$ fixed and $\omega\ne0$. The one-particle full chain is $2\omega S_x$ on the symmetric $d$-spin subspace, since its successive ladder coefficients are $\sqrt{j(L-j)}$. The amplitude between extremes is the product of $d$ single-spin flip amplitudes. A passive terminal occupation measurement has conclusive probability $p=\sin^{2d}x$ per differing symbol and a common erasure otherwise. Products with any conclusive result distinguish the alternatives. The two diagonal densities coincide on the remaining all-erasure event. Thus their distance is exactly $1-(1-p)^M=Mx^{2d}+O(x^{2d+2})$.

The cut endpoint requires $d-1$ nearest-neighbor moves. Only the straight path occurs at that order, and bipartiteness excludes the next power. Integrate its absolute leading coefficient with the final edge. Using $\prod_{j=1}^d |J_j|=|\omega|^d d!$ gives $E_L=x^d+O(x^{d+2})$. The passive lower bound and the active certificate give
$$
M\le\liminf_{t\to0^+}D_{\rm active}^{(M)}/x^{2d}
\le\limsup_{t\to0^+}D_{\rm active}^{(M)}/x^{2d}\le4M .
$$
This proves the asserted order. No exact coefficient, existence of the scaled limit or uniform asymptotic in system size follows.
