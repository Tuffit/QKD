# Experiment 024 | Numerical certification record

The proofs below describe the [integer propagation](../experiments/experiment_024_enclosure.py), [receiver witness](../experiments/experiment_024_witness.py) and [finite dual check](../experiments/experiment_024_comb.py). Bounds are conditional on exact integer and rational operations, the stated model and correct implementation. This is a mathematical error analysis with executable checks. It has no machine-checked formal proof or hardware calibration.

## Protected column

Time uses $\hbar=g_{\max}=1$. Set $S=2^{192}$, $T=2^{40}$, $d=L-1$. Integer amplitude and integral units are $1/S$ and time ticks are $1/T$. For each coupling take the integer square root of
$\lfloor j(L-j) S^2/(4\lfloor L^2/4\rfloor)\rfloor$.
This brackets $J_j$ by the result and its successor divided by $S$. The column component on protected cell $k+1$ is $(-i)^k u_k$ with real $u(0)=e_0$. Then
$$
\dot u_k=J_k u_{k-1}-J_{k+1}u_{k+1}
$$
with absent terms zero at the two ends. In particular the last physical bridge is excluded. The skew tridiagonal generator $G$ and the downward-rounded version $\widetilde G$ have absolute row and column sums at most one. Thus both operator norms are at most one and $\|G-\widetilde G\|\le2/S$. With physical units restored the generator carries $1/\hbar$ and the step its physical duration.

Use steps of length one and Taylor degree $q=36$. For a starting center $v$ the code checks $\|v\|_2\le2$ by integer squares. Compute coefficient $k$ by the sparse product of the preceding coefficient with $\widetilde G$, dividing by $k$ and rounding down once per component. Multiplication, subtraction and summation before division are exact. The local Euclidean rounding error is at most $\sqrt d/S$ even for negative entries. Exact coefficients $G^kv/k!$ have norm at most two. Their errors satisfy
$$
e_0=0,\qquad e_k\le e_{k-1}/k+4/(kS)+\sqrt d/S
\le k(4+\lceil\sqrt d\rceil)/S .
$$
For $0\le h\le1$ the integral remainder is
$\int_0^h (h-r)^q e^{rG}G^{q+1}v\,dr/q!$.
Unitarity gives the bound $2h^{q+1}/(q+1)!$. In operator form for Hermitian $H$ the corresponding bound is $(\|H\||h|/\hbar)^{q+1}/(q+1)!$. Reversing time gives the same norm. The uniform per-step radius in integer units is therefore
$$
B=(4+\lceil\sqrt d\rceil)q(q+1)/2+\lceil2S/(q+1)!\rceil.
$$
Starting error propagates under the exact isometry. Step $j$ counted from zero therefore has uniform radius $(j+1)B/S$ including its right endpoint. The initial state is exact. [Amplitude rows](experiment_024_propagation.csv) store the real demodulated center, its radius and the phase exponent. Reconstruct a magnitude interval by intersecting the absolute-value image with $[0,1]$.

## Integration through zeros

Let $p$ be the computed endpoint polynomial for one step. Interval Horner on a nonnegative dyadic subinterval $[a/T,b/T]$ uses the smaller endpoint for a positive lower product and the larger for a negative lower product, with opposite choices for the upper product. All divisions round outward. Where the polynomial has a definite sign, bound its primitive by Horner with coefficient $c_k/(k+1)$ and zero constant, subtract opposite bounds, then apply the sign. Where a sign is unresolved, bisect. At width one tick or when the outward area is at most $\lfloor S/10^{31}\rfloor$ units, use zero and width times the largest absolute interval endpoint as the bounds. A split count is recorded. This treatment applies to partial steps too.

Only the approximant needs this sign check. Even a true crossing inside a sign-definite polynomial interval obeys $||u|-|p||\le|u-p|$. Add and subtract the full step radius times the integrated length, rounded up, clipping the lower area at zero. Prefix sums are exact integers. Finally multiply by the respective bounds on $|J_d|$ and divide outward. [Integral rows](experiment_024_integrals.csv) include both endpoints. Across 810 recorded integer times the maximum width is below $1.31\times10^{-39}$. No whole-step polynomial needed splitting on this sweep. An independent $L=3$ regression goes past a sign change at $2\pi$, using $E_3=1-\cos(t/2)$ before it and $3+\cos(t/2)$ immediately afterwards. Additional polynomial tests force interior and endpoint zeros.

## Crossing decisions

All targets are exact rationals. On even lengths the general and factorial inequalities reduce to integer powers and cross multiplication. For the linear and source bounds use the enclosed $E$, with directed squaring. The proposed Dyson expression is $M(\cosh(4E)-1)$. For $z=4E\le1$ sum the positive even Taylor terms through degree 40 by integer recurrence. Twice the upper degree-42 term bounds the rest since subsequent ratios are below one half. For larger arguments reject only when $8ME_{\rm lo}^2>\epsilon$ proves failure. Unsupported ambiguity raises an exception.

For passive readout use $1-(1-\sin^{2d}(t/L))^M$ on the first increasing branch. Evaluate $\sin$ at outward argument endpoints by alternating odd powers through degree 53 for the upper bound and 55 for the lower. The terms decrease on $[0,2]$. All sweep arguments lie before the mirror with ample margin for the argument rounding. Clamp to $[0,1]$, exponentiate nonnegative endpoints by directed squaring and reverse endpoints on complementing. The mirror ratio uses Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ with 50 and 51 alternating terms as rational brackets. The first mirror is $L\pi/2$. The search upper tick is one below the floor of its lower bound.

For every method, the low endpoint must pass using its upper value and the high endpoint must fail using its lower value. An undecided midpoint requires verified neighbors or stops the computation. Monotonicity of the **true** cumulative integral, nonnegative expressions and first-branch passive probability extends every passing endpoint to the entire prefix. For nonzero links the analytic endpoint amplitude cannot vanish on an open interval, giving a unique integral crossing. [All 882 brackets](experiment_024_thresholds.csv) have width $2^{-40}\simeq9.095\times10^{-13}$. Integer ticks take precedence over display decimals. Percentage columns are directed outward to 14 decimal places using the opposite $\pi$ endpoint in the denominator. These are roots of certificate functions or the passive curve. Only the lower endpoints of active certificate roots are guaranteed hiding deadlines.

## Independent estimates and attack verification

For comparison, [SciPy estimates](experiment_024_diagnostics.csv) use a tridiagonal eigensolver, ordinary quadrature and Brent search. Differences from the verified lower endpoints reach $1.97\times10^{-9}$ in time. Small endpoint amplitudes involve cancellation in the spectral sum. A small absolute quadrature tolerance or a tight scalar solver tolerance does not bound the total error in the crossing time. No spectral or quadrature output is used to decide a certificate.

For the [shared qubit](experiment_024_adversarial_model.md), the floating search proposes a dyadic pulse ratio, a multiple of $\pi/16$ and a deadline. Round the estimated crossing plus $10^{-8}$ upward to a tick. Recompute all real and imaginary quantities on the $1/S$ grid. Each product bounds all four endpoint products before outward division. Sine uses the preceding bounds with an explicit first-quadrant check, cosine uses $\sin(\pi/2-x)$ and exact right angles are special-cased. Complex powers use interval squaring and multiplication. Absolute value takes the minimum distance of the interval to zero and the maximum endpoint magnitude. Verify that the lower distance exceeds the target **and** the chosen deadline precedes the certified passive lower endpoint. All 147 [witnesses](experiment_024_witnesses.csv) pass. The first detected crossing times remain estimates. The violating deadlines bound the possible hiding duration from above.

## Integer upper bounds for the one-slot SDP

The [finite strategy model](experiment_024_adversarial_model.md) uses a real skew generator after a terminal phase change. The code verifies exact half-integer entries and row norm at most one. They also follow directly from the two bonds of strength one half at $L=2$. The gauges use only $1,-1,i,-i$. Both drift durations are exact and at most one. On a $2^{-96}$ grid compute the degree-32 exponential by flooring the integer matrix recurrence. Each matrix rounding has spectral norm at most $16/2^{96}$ by the Frobenius bound. The $k$th coefficient error is at most $16k/2^{96}$, giving a drift error
$$
\eta=16(32)(33)/(2\cdot2^{96})+1/33!<1.1\times10^{-25}.
$$
The vector of all process amplitudes has norm two. It can be formed by preparing the first drift state, adjoining the unnormalized maximally entangled returned wire of norm two and applying the second drift. Replacing both drifts changes that vector by at most $2\eta(2+\eta)$. The rank-one matrix error is bounded in trace norm by this number times $4+2\eta(2+\eta)$. Partial trace contracts this Hermitian difference. For both hypotheses together the drift contribution is less than $4\times10^{-24}$.

Set $N=2^{42}$. The integer amplitude contractions before division are exact. Flooring each Choi entry to $1/N$ gives a difference error of at most $1/N$ per entry because both floors are in the same direction. The operator error is at most $64/N$ plus the drift contribution, hence below $128/N$. Given real solver output, round symmetrically to this grid and try positive diagonal additions $m/N$ to $Z$ and $5m/N$ to $Y$, with $m$ successive powers of two. The latter absorbs the fourfold partial trace. The [saved witnesses](experiment_024_duals.json) are integer numerators. Check the following integer matrices for positivity with $\widehat\Delta$ the computed difference numerator,
$$
Z,\quad Z-\widehat\Delta-128I,\quad I\otimes Y-\operatorname{Tr}_{Y_2}Z .
$$
Here $Z,Y$ denote the repaired numerators. For a candidate matrix $B$, a floating Cholesky factor of $(B-mI/2)/N$ merely proposes an integer matrix $C$ after multiplication by $N$ and rounding. The decisive check is exact symmetry of $B$ and nonnegative diagonal dominance of $NB-CC^T$. This proves positive semidefiniteness by the real symmetric eigenvalue bounds. An inaccurate proposed factor can fail but cannot certify an indefinite matrix. Weak duality then certifies $\operatorname{Tr}Y/N$ for the specified finite game. A regression replaces $Y$ by zero and checks rejection. The solver's primal and dual objectives remain labeled estimates.
