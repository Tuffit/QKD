# Experiment 024 | Receiver privacy and finite strategies

## Deadline game

Fix two candidate classical preparations, an equal prior bit $b$, the same apparatus and a deadline $t$. On each changed chain the honest source has a single particle on rail $b$ after a public relabeling, the other cells start in vacuum and the preparation is a product conditional on the complete classical choice. The private state and any supplied side information are common conditional on the specified coupled public data. Secret-dependent signals require separate accounting. The only quantum interface is the final pair of modes of each exposed chain. There is no control of the protected cells, their hopping, the bridge strength or the clock.

A strategy $S$ is a common rule. It may perform joint non-Gaussian operations, drive the exposed modes continuously, inject particles from local resources, make arbitrary finite adaptive instruments, retain every outcome, entangle arbitrarily large finite private memories and use private fermionic references and neutral quantum systems. Choices may depend on all earlier results. A common rule does not require identical realized histories. Include all finite intervention counts with no imposed spacing. Allow well-defined piecewise evolution and norm-integrable interaction generators in a local control picture. Include the [017 operational closure](experiment_017_theorem.md) of convergent output decision probabilities, even for increasing memory and intervention count. With different output spaces one takes limits of probabilities of tests, without identifying those spaces. Ill-defined dynamics have no specified output.

Let $\sigma_b^S(t)$ contain all accessible modes, memory and classical registers at the deadline. Define
$$
D_{\rm active}(t)=\sup_S\tfrac12\|\sigma_0^S(t)-\sigma_1^S(t)\|_1,\qquad
P_{\rm guess}^{\rm active}(t)=(1+D_{\rm active}(t))/2 .
$$
Physical states are even on the total fermionic system. Their accessible restrictions commute with accessible parity, so the spectral sign test of the difference can be chosen even. Private reference modes are included before making this statement. A strategy at a later deadline can perform any earlier final test, copy its result to a neutral isolated record and ignore the rest. Approximate the earlier supremum arbitrarily closely. This proves monotonicity of optimized deadline distance. A passive snapshot returns to zero at twice the first mirror time. Deliberate disturbance may destroy subsequent honest recovery. The depositor here is honest. Acceptance against a malicious preparer is a separate game.

## Dilation and ordering

Use physical parity-preserving operations of the full lab. Local parity changes are allowed by exchanging parity with private systems. For a parity-covariant instrument, each classical outcome map has a Choi matrix commuting with the product of output and conjugate input parities. Diagonalize it within those sectors to obtain Kraus operators $K_{xj}$ of definite parity. Give their orthogonal environment labels the matching parity. The map $v\mapsto\sum_{xj}K_{xj}v\otimes|x,j\rangle$ intertwines total parity and is isometric by completeness. Pad unused modes in the lab, then extend the isometry from a fixed ancillary state by completing bases separately in each total parity sector. A physical apparatus already supplied as an even joint unitary needs no Kraus assumption about an individual mode. An even mixed input admits purification with matching parity labels, and reference degrees of freedom can be kept throughout.

Copy classical labels into neutral records with a duplicate for eventual dephasing. Controlled later operations are common even pulses on this enlarged lab. Finite branch schedules can be combined with inactive identity slots. Final reductions, dephasing and forgetting cannot increase trace distance. Continuous drives belong in the reference, or may be absorbed by local interaction pictures. No norm cap on purely local drives enters the proof. With the protected modes first in fermionic order, even lab operations are ordinary identity extensions on the protected block. This explains why auxiliary fermions and joint controls cannot introduce a source parity string into the reference. The [theorem](experiment_024_theorem.md) holds uniformly before taking limits.

## Independent full-Fock experiment

[Occupation-basis code](../experiments/experiment_024_fock.py) counts occupied lower-index modes for every matrix element. Each chain's protected cells come first, followed by all terminal pairs. Evolution acts by a full matrix exponential on the device and by identity on one spare fermion and one neutral qubit. The lab dimension per outcome is $4^M\,4$. Terminal and private operations act directly on this lab. The three-readout controls use four equal drift segments. The one-slot controls act at half time. For branches with coefficient matrices $A_{b,x}$ in protected-by-lab order, evaluate
$$
\tfrac12\sum_x\|A_{0,x}^{T}\overline{A_{0,x}}-A_{1,x}^{T}\overline{A_{1,x}}\|_1.
$$
Branches remain subnormalized. The [966 evaluations](experiment_024_controls.csv) include passive readout, a particle phase, rail exchange, hopping to the spare mode, creation and annihilation of a pair, coherent copying to the qubit, density phases, repeated projections, history-dependent feedback, joint exchange and joint density phase, and QR-generated random unitaries in each parity block. The last group uses 12 one-slot and 12 three-slot draws per device. The [best sampled policies](experiment_024_attacks.csv) are finite comparisons with floating-point distances. A single pulse on terminal pairs can leave the one-particle sector. The recorded excess mass measures the final probability of more than $M$ particles, including the spare mode, averaged over both hypotheses.

## A scalable, allowed memory measurement

For a known ordered pair align signs on each differing chain so the occupied rail corresponds to the same hypothesis. Ignore matching chains. Put one neutral qubit in $|+\rangle$. At $s=r t$, apply $\exp(i\theta Z\sum_j(n_{j,0}-n_{j,1}))$ at the terminals with those signs. This even controlled phase uses no interior access. At the end a nonempty terminal on any differing chain identifies the alternative. In the all-empty branch measure the qubit in the $Y$ basis with the appropriate sign. The code uses the equivalent rotated basis for the Fock check.

Let $x=|\omega|t/\hbar$, $a=\sin^d x$, $b=\sin^d(rx)$, $c=\cos^d((1-r)x)$ and $z=e^{i\theta}$. On one rail the endpoint amplitude after the positive phase, stripping the common $(-i)^d$, is $u=a+bc(z-1)$. This follows by inserting the terminal projector at the pulse. The return amplitude from terminal to itself is $c$ by spin rotation. The opposite phase conjugates $u$. Each branch clicks with probability $q=|u|^2$. Different terminal occupation patterns leave orthogonal protected number sectors. Before selecting an empty terminal the overlap of the two phase branches is $1-b^2+b^2z^2$ by unitarity. Subtracting the click contribution $u^2$ leaves $R=1-b^2+b^2z^2-u^2$. Conditional on each qubit branch the evolutions factor by chain. The unnormalized all-empty qubit has diagonal entries $(1-q)^M/2$ and off-diagonal $R^M/2$ or its conjugate. Trace distance for this explicit strategy is exactly
$$
D_{\rm probe}=1-(1-q)^M+|\operatorname{Im} R^M|.
$$
Only this chosen strategy uses the one-particle sector. With $0<s<t<T_{\rm release}$ one has $0<b<ac$. The qubit term has nonzero one-sided linear slope in phase at zero while click loss starts at second order. This gives a mechanism for an advantage over passive readout. The [search](experiment_024_scaling.csv) uses 72 pulse choices, 513 time points up to the passive crossing and scalar refinement in the first detected cell. A finer search might find an earlier crossing. The [fixed-deadline witnesses](experiment_024_witnesses.csv) independently certify actual violations of the target. No monotonicity of a fixed probe is required.

## One-slot discrimination SDP

Use $L=2$, one chain, initial terminal vacuum, no initial action, drift for $t/2$, one arbitrary lab intervention, drift for $t/2$, then a decision. The four wires $X_1,Y_1,X_2,Y_2$ have dimensions $1,4,4,4$. $Y_1$ is received, $X_2$ returned and $Y_2$ received. Allow arbitrary ordinary tensor operations on the four-dimensional terminal and unbounded finite memory in this schedule. Protected-first ordering makes all physical even strategies a subset. The relaxation can enlarge the optimum. The universal game also permits other timings and numbers of actions.

Use unnormalized Choi matrices ordered $Y_2 X_2 Y_1$. Gauge the terminal by $i^{N_{\rm term}}$ so the two drifts $U$ are real. With the first drift state $\psi_b$ form $v_{b,e}(y,x,j)=\sum_k U_{ey,kx}\psi_b(k,j)$ and $J_b=\sum_e v_{b,e}v_{b,e}^\dagger$. Positivity is automatic. Drift unitarity gives $\operatorname{Tr}_{Y_2}J_b=I_{X_2}\otimes\rho_{b,Y_1}$ with $\operatorname{Tr}\rho=1$, hence $\operatorname{Tr}J_b=4$. For an intervening isometry $V_{xm,j}$, contraction of these amplitudes with the isometry and the final effect gives the positive tester $T$ in the trace pairing. Summing the two effects yields $I_{Y_2}\otimes X$ where $X_{xj,x'j'}=\sum_m\overline V_{xm,j}V_{x'm,j'}$. Conversely a Gram factorization of $X$ constructs the isometry. Restricting to its support and whitening the tester by the inverse square root of the sum gives the final two-outcome measurement there, extended arbitrarily on the kernel. Complex conjugation preserves feasibility and the real objective, so averaging permits real symmetric variables.

Writing $\Delta=J_0-J_1$, the bias is the probability difference of one decision event. The primal maximizes $\operatorname{Tr}(\Delta T)$ subject to
$$
0\preceq T\preceq I_{Y_2}\otimes X,\quad X\succeq0,\quad\operatorname{Tr}_{X_2}X=I_{Y_1}.
$$
The dual minimizes $\operatorname{Tr}Y$ over $Z\succeq0,\ Z\succeq\Delta,\ I_{X_2}\otimes Y\succeq\operatorname{Tr}_{Y_2}Z$. Substituting each dominance into the trace pairing proves weak duality. The constraints also follow by taking the Lagrangian of the upper tester inequality and normalization. Strictly positive $X=I/4$ and $T=I/8$ are strictly feasible. See [Gutoski](https://arxiv.org/abs/1008.4636) for strategy discrimination.

| Deadline | Midpoint | Tested distance est. | SDP primal est. | Signed gap | Primal residual | Dual residual | Verified finite cap rounded up |
|---:|---:|---:|---:|---:|---:|---:|---:|
|0.5|0.25|0.073644|0.088043|7.57e-10|1.54e-10|9.33e-11|0.0880430|
|1|0.5|0.273706|0.318161|−4.34e-12|9.02e-12|3.80e-10|0.3181612|
|2|1|0.801890|0.847425|−5.05e-10|1.92e-9|1.76e-9|0.8474253|

The [solver table](experiment_024_strategy.csv) gives full precision, causality, normalization, signed primal-dual difference (dual minus primal) and objective values. Residuals use Frobenius equality error and maximum negative eigenvalue magnitude for cones. Raw solver objectives have no certified direction. The [integer dual verification](experiment_024_numerical_certification.md) is independent of solver feasibility tolerances. These caps apply **only** to the specified finite schedule.
