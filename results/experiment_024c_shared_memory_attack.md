# 024C E | Scope and independent hiding-duration arithmetic

**UNRESOLVED in this audit** for the early-opening attack and the proposed tighter upper endpoints of the optimal-duration intervals. This file does not reconstruct or execute the cryptographic attack. The archived claims are not independent evidence. In particular, a test of file consistency, a comparison against earlier decimal outputs or passage of historical regression tests cannot certify those claims.

**VERIFIED** for the two universal guarantee endpoints and the mathematical passive snapshot thresholds. These are separate claims. A universal upper bound on distance yields a lower bound on hiding duration. Failure of the universal *bound* at the next tick does not establish failure of hiding. A lower bound on distance strictly above target at a deadline would be needed to limit the optimal duration there. A known-pair result would still not imply recovery of an unknown random preimage.

## Independent sign proof and integral

Use even $L$, $\omega=1/L$, $d=L-1$, $\hbar=1$ and $0\le t\le T_*=\pi L/2$. Remove the last bridge. Write the protected column as $(-i)^k u_k(t)$ for zero-based $k=0,\ldots,d-1$, so $u$ is real. The full endpoint amplitude after stripping the same hopping phase is $a(t)=\sin^d(t/L)$. The terminal return matrix element is $c(t)=\cos^d(t/L)$ from the spin representation. Duhamel with the cut column up to the insertion and full evolution afterwards gives
$$
a(t)=\int_0^t c(t-s)y(s)ds,\qquad y(s)=J_d u_{d-1}(s).
$$
The cut column has zero terminal component so only the forward crossing contributes. Differentiation uses $c(0)=1$ and gives $y=a'+(-c')*y$. Both $a'$ and $-c'$ are nonnegative throughout this interval. The iterated Volterra series converges uniformly because the $n$th kernel iterate has sup norm bounded by $\|c'\|_\infty^n T_*^n/n!$ as an operator on continuous functions. The series for $y$ is nonnegative term by term. Thus $E_L=\int_0^t y$ exactly here. This argument does not justify dropping absolute values after the first mirror.

Set $u_k=\sqrt{\binom dk}\,v_k$. Direct substitution gives $L\dot v=Av$ with
$$
(Av)_k=k v_{k-1}-(d-k)v_{k+1},\qquad v_{-1}=v_d=0,\quad v(0)=e_0 .
$$
Since $J_d=\sqrt d/L$, we have $y=d v_{d-1}/L$. The [new implementation](../experiments/experiment_024c_bounds.py) forms integer powers of $A$ and evaluates the integrated polynomial at a rational time in one step,
$$
E_{L,q}=d\sum_{k=0}^q (A^k)_{d-1,0}\frac{(t/L)^{k+1}}{(k+1)!}.
$$
The truncation estimate is made in the **original** orthonormal basis. The maximum absolute row sum of the symmetric cut matrix is at most one. Its propagator has norm one. Taylor's integral remainder on a unit input, then integration with $J_d\le1$, gives
$$
|E_L-E_{L,q}|\le t^{q+2}/(q+2)!.
$$
Degree 384, integer Horner evaluation and rational endpoints avoid roundoff, time stepping and ordinary quadrature. No bound on the norm of the nonsymmetric similarity matrix was assumed. A length-four check uses $E_4=3(t-4\sin(\sqrt7t/4)/\sqrt7)/14$ with independent alternating rational bounds.

## Threshold checks

Use the exact rational target $1/50$. Bisect monotone $4M E_L(t)^2$ from zero to just below the mirror using the upper enclosure to pass and the lower to fail. The grid denominator $2^{40}$ is shared with the archive to enable exact tick comparison. The independent $\pi$ enclosure uses $4(\arctan(1/2)+\arctan(1/3))$ with 140 and 141 alternating terms. Divide by opposite mirror endpoints to round the reported percentages outward.

For the passive law in [F](experiment_024c_sdp_and_scaling.md), enclose sine by alternating sums of 20 and 21 terms on the first quadrant. After directed rational rounding to a $10^{-36}$ grid, raise nonnegative endpoints to $2d$, round outward again, and bound the union probability by the even and odd Bonferroni sums through orders 12 and 13. The lower bound may also use any single marginal. Ambiguous comparisons stop the computation. This is a separate snapshot calculation.

| Budget | Active certificate root, enclosing times | Guaranteed coverage, downward | Passive snapshot root, enclosing times |
|---|---|---:|---|
|771|[72.9804279007239529, 72.9804279007248625]|72.59497405851182%|[74.7052739572200152, 74.7052739572209248]|
|1548|[72.2267578226728801, 72.2267578226737897]|71.84528456862255%|[73.8904618077604027, 73.8904618077613123]|

All four independently located adjacent tick pairs match the archive. The [rational diagnostics](experiment_024c_thresholds.csv) include directed endpoint margins and integral enclosures. The smaller guarantee through 72.9804279007 or 72.2267578226 is therefore justified. Only the probability bound is being certified on the active side. An optimal stopping time does not follow from these calculations.
