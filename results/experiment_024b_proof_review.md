# Experiment 024B | Internal proof review and falsification checks

This review supplies separate arguments and implementation tests. It has not undergone external peer review. See the [theorem](experiment_024b_theorem.md) for notation.

## An independent projected-vector proof

Purify the exterior into an untouched register. For $v=Bw$ and $P=BB^\dagger$, write $\psi=U v$ and $\chi=(I-P)\psi$. Variation of constants with the unitary restricted evolution generated on the orthogonal subspace by $(I-P)G(I-P)$ gives
$$
\|\chi(t)\|\le\int_0^t\|(I-P)G(s)B\|\|B^\dagger\psi(s)\|ds\le F(t).
$$
The parallel part has derivative $-iB^\dagger G\chi$ because $B^\dagger GB=0$. Its displacement from $w$ is at most $\int gF=F^2/2$. A complementary effect $0\le C\le I$ acts as $I_A\otimes C$. Its parallel expectation can decrease by at most twice the parallel displacement. The orthogonal expectation is nonnegative. The cross terms vanish since the effect commutes with $P$. Thus the decrease is at most $F^2$. Applying this to $I-C$ controls the increase. Maximizing over effects and restoring the common channel proves the reference bound without using the trace of the leakage block.

## Assumption audit

| Claim | Check and consequence |
|---|---|
| Identity on both source qubits | In reverse protected order all $k>1$ operators omit cell one. The $k=1$ string is on cells $2,\ldots,d$. In forward order the bare edge lowering generally has a long string. Treating it as a free linear endpoint in that order would invalidate the calculation. |
| Phase | Heisenberg evolution of the annihilator has the negative exponential. Direct tensor evolution tests the complex operator before taking absolute values. Different rails commute. |
| Physical parity | Only F constrains physical lab operations. The auxiliary source grading $Z_{10}Z_{11}$ reverses the perturbation in S. The proof uses its zero source diagonal and the column norm, without imposing this grading on Bob. |
| Fixed occupation | It supplies a known rank-one projection and two orthogonal one-flip outputs. Definite parity alone does not supply the reference identity or a common exterior. The abstract lemma works even when there is no parity operator specified. |
| Noncommuting controls | Common instantaneous unitaries cancel in the reference picture. On continuous pieces the lower-end Duhamel derivative puts the generator on the fixed input. Replacing this column by a bound on the evolved state without proof would be unsafe. |
| Exterior restoration | First take the source trace. Restore the full exterior reference and only then discard inaccessible systems. Independent integration tests this order for a drive and a pulse with memory. |
| Composition | The common comparison state may change between neighboring hybrids. Only equality within a given hybrid is used. A fresh, isolated receiver per chain would be an unjustified restriction. |
| Stronger equivalence claim | Protected-only signs cancel at intermediate gates. The remaining unknown sign depends only on the fixed initial rail charge and final protected basis state. The coherent history register is therefore redundant after the protected trace. This argument can fail for coherent inputs of different rail charges. |
| Finite tests | The dual caps concern a fixed midpoint and no initial action. An initial terminal rotation already changes the admissible schedule. |

## Numerical independence

The [Pauli model](../experiments/experiment_024b_spin.py) constructs tensor products directly, with no fermionic constructor in S. Q inserts intervening $Z$ factors independently. Full circuit runs use the checked signed similarity of the two drift matrices. For live comparisons the [equivalence tests](../experiments/experiment_024b_equivalence.py) exponentiate both directly. The archived gate factory supplies matched boundary matrices only.

* At $L=2,3,4$, times 0.25, 0.875 and 1.75, the [cut and reference checks](experiment_024b_decomposition.csv) give maximum transformed-lowering error below $2.60\times10^{-15}$, reconstructed Hamiltonian error below $1.72\times10^{-15}$ and zero reference-support residual. [Source columns](experiment_024b_columns.csv) have zero diagonal and output cross product, with norm residual below $1.12\times10^{-16}$.
* The [compression check](experiment_024b_compression.csv) uses a neutral memory, drive $0.39Y_0+0.51X_0Z_1X_m-0.2X_1$ on the terminals and memory, and a joint pulse at $3t/8$. It computes the physical propagation by dense exponentials. A separate exterior ODE constructs the reference from cells 2 through $L$ only. DOP853 uses relative tolerance $3\times10^{-12}$ and absolute tolerance $10^{-14}$. The largest restoration residual was below $5.29\times10^{-15}$ and reference unitarity error below $3.0\times10^{-14}$. Both input columns at $t=0.5,1.25$ met every compression inequality.
* The [tests](../experiments/test_experiment_024b_spin_hiding.py) include generic noncommuting Hermitian generators without any spin structure, the full occupation mirror, all two-rail parity histories for two drifts, the even lift, and independent identity-wire contraction of the spin Choi difference. Floating checks use an overall tolerance $2\times10^{-10}$ or tighter. The solver tolerances are unrelated to the directed certificate.

## Failure probes

Every row in the [scope table](experiment_024b_scope.csv) changes an assumption. The comparison uses the unmodified formula at $t=1/8$, with the original transport normalization held fixed. A violation here refutes the proposed extension only.

| Change | Observed distance, estimate | Original cap, display | Finding |
|---|---:|---:|---|
| Source superpositions of vacuum and one excitation | 0.0624593 | 0.015625 | Extension fails |
| Source correlated with interior | 0.000243664 | 0.000015249 | Extension fails |
| Source correlated with terminal at fixed global parity | 0.124675 | 0.015625 | Extension fails |
| Extra source-controlled exterior drive | 0.480986 | 0.015625 | Extension fails |
| Additional protected inter-rail exchange | 0.00000380643 | 0.000015249 | Linear operator expansion fails |
| Protected $ZZ$ interaction | 0.00000380973 | 0.000015249 | Linear operator expansion fails |
| Extra access to cell two of three | 0.00389990 | 0.000015249 | Extension fails |

Here are analytic checks independent of the decimal outputs. All unused rails start empty in the superposition and correlation examples.

1. For $L=2$ the comparison bound is $t^2$. The source alternatives $(|0\rangle\pm|1\rangle)/\sqrt2$ give terminal distance $\sin(t/2)$ through the induced off-diagonal. The fixed global odd alternatives $(|10\rangle\pm i|01\rangle)/\sqrt2$ on source and terminal give distance $\sin t$ despite identical initial terminal marginals. This reproduces the 024 failure probe. Both exceed $t^2$ at $1/8$ by $\sin u\ge u-u^3/6$.
2. For $L=3$ put $x=t/\sqrt8$. Then $E=1-\cos(t/2)\le t^2/8$. Correlated inputs $(|100\rangle\pm i|010\rangle)/\sqrt2$ give terminal probability difference $2\sqrt2\sin^3 x\cos x$ by interference of amplitudes $-\sin^2 x$ and $-i\sqrt2\sin x\cos x$. For extra access and honest source alternatives the distance is $1-\cos^4 x$. At $t=1/8$ use $\sin x\ge0.99x$, $\cos x\ge0.99$ and $1-\cos^4 x\ge\sin^2 x$ to exceed $t^4/16$ in both cases.
3. Add $4n_{1,0}X_{L,0}$ for $L=2$. It commutes with source parity yet controls the exterior. Alone it yields distance $\sin(4t)$. The unchanged transport has norm one. A two-hypothesis Duhamel comparison lowers this distance by at most $2t$, so at $1/8$ even $\sin(1/2)-1/4$ exceeds the original cap.
4. Add unit-strength exchange between the two protected qubits of cell two, or $Z_{1,0}Z_{2,0}$ at $L=3$. The commutator with $a_{2,0}$ contains respectively a factor proportional to $Z_{2,0}\sigma^-_{2,1}$ or $Z_{1,0}\sigma^-_{2,0}$. The Hilbert–Schmidt residuals outside the protected lowering span are $\sqrt{32}$ and $\sqrt{128}$ on the full space. Neither sample exceeds the original bound. Whether a different proof works for these altered devices is open.

## Numerical certificate audit

The single-excitation restriction of S is the same tridiagonal matrix used in [024](experiment_024_numerical_certification.md), including the last protected coefficient before the removed edge. On the even sweep lengths, $J_j^2=j(L-j)/L^2$ in identical units. The code checks the integer brackets for these squares and the full small-system restriction. Thus the same absolute integral, trace-distance normalization and test $4M E^2\le\epsilon$ apply. Reusing the directed algorithms needs no change of numerical quantity. The shared-memory overlap equality is justified separately in the [model comparison](experiment_024b_spin_fermion_comparison.md).

[Five replays](experiment_024b_integrated.csv) use the 024 degree-36 skew-generator Taylor enclosure, integer scale $2^{192}$ and time denominator $2^{40}$. The implementation checks both root endpoints, both integral numerators, both percentage endpoints and the two witness distance numerators. It also checks that the lower witness distance strictly exceeds the rational target. All match their archived rows. No full sweep was requested from the new entry point. The historical regression suite retains its own existing checks. Integer verification for the finite-schedule caps uses its separate drift allowance and grid. No new floating threshold is presented as certified.
