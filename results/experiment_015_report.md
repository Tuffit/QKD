# Experiment 015 — Operator growth in coupled SYK and its quadratic control

**Growth in Majorana degree is unnecessary for the observed timed release.** In the matched quadratic system the encoder remains at its original degree, acquires support in Bob’s region, and gives a reliable second release window. The interacting system changes its degree distribution and reaches the tested release window earlier. This comparison separates growth in operator size from spatial propagation and from state-dependent decoding.

## Matched comparison

The 16-Majorana release rail uses the archived matched-support encoding and initial states. These are held fixed across the seed-matched interacting, quadratic and decoupled Hamiltonians. The main run uses disorder seed 7. Seeds 1301 and 1302 are spot checks. The original quadratic control retains the paired inter-side coupling and adds nearest-neighbor bilinear terms. Bob’s pad readout is the even algebra on $(12,13,14,15)$, with a separate full-right comparison in the readout table. Time is $Jt/\hbar$. The frozen, key-blind two-rail decoder and 1,000-trial count rule reproduce the earlier release calculation. Each plotted point is a numerical sample.

| Model | Release window | Minimum fixed correctness | q0123 weight outside degree 4 at release onset | q0123 weight touching Bob I at onset | Pad trace distance at onset |
|---|---|---:|---:|---:|---:|
| SYK | 4.475–5.575 | 0.9523 | 0.480951 | 0.113437 | 0.0697339 |
| quadratic | 14.25–14.75 | 0.960134 | 2.86666e-29 | 0.706389 | 0.055421 |
| decoupled | — | 0.5 | 0.449249 | 1.6672e-29 | 6.586e-16 |

At the SYK lock endpoint 0.575, q0123 has mean size 3.99072 and off-degree weight 0.0739808 while the pad is still weakly distinguishable. At the SYK and quadratic release onsets the q0123 weights lying wholly inside Bob I are 0.000161881 and 4.44565e-16 respectively. The decoded information depends on the initial states and accessible effects, so neither the entire-basis size nor either support weight alone is a decoding metric. In decoupled SYK the left encoders can grow in degree within their own side without acquiring right support or releasing the pad.

## Diagnostics and checks

The repository Majoranas are normalized to $\gamma_j=\sqrt2\,\chi_j$. Expand each evolved operator in Hermitian products $\Gamma_S=i^{|S|(|S|-1)/2}\prod_{j\in S}\gamma_j$ and use $\operatorname{Tr}(A^\dagger B)/d$ as the operator inner product. Degree-$k$ weight is $\sum_{|S|=k}|c_S|^2$. The code computes all coefficients exactly up to floating-point error with a Walsh transform of matrix elements at each Pauli displacement. The left q0123 and b03 encoders use forward conjugation, and b1213 on Bob’s side uses Heisenberg conjugation. These are infinite-temperature operator diagnostics. [Operator growth in SYK](https://arxiv.org/abs/1802.02633)

For an even Clifford word, the normalized squared commutator with a single Majorana equals one if the index is in the word and zero otherwise. With a bilinear probe it equals one if the word intersects the pair in one index. Orthogonality gives both commutators as sums of the measured weights. The single-Majorana statistic is an operator diagnostic. The even bilinear probes are physically within the receiver algebra. The trace-distance curves use the actual encoded states and the same even algebra. The readout table separately records squared differences in bilinear and quartic moments of the reduced pad states.

For a quadratic Hamiltonian $U\gamma_i U^\dagger=\sum_j R_{ji}\gamma_j$ with real orthogonal $R$. Antisymmetrized products of $k$ distinct columns transform with the $k$th exterior power of $R$, so operator degree is conserved. The run independently integrates the one-body generator and compares its minors with the full Clifford expansion. [Fermionic linear optics](https://arxiv.org/abs/quant-ph/0404180)

The maximum quadratic off-degree weight over all sampled probes and seeds is 4.45014e-29. The largest validation residual is 1.0103e-14. Checks cover basis normalization, Parseval, parity, the squared-commutator identity, the quadratic exterior-power solution, decoupled side locality and the archived decoder minima.

## Interpretation

The two coupled models have different Hamiltonian scales. Their centered RMS energies are 0.404053 and 0.204485 in repo units. The growth table includes both the physical clock and its RMS-energy rescaling. The earlier SYK release in these configurations therefore does not isolate a causal contribution from operator growth. The finite-size comparison establishes that degree growth and release are distinct in this model. It supplies neither a computational lower bound for interacting SYK nor a physical preparation certificate for escrow.

Run `python -m experiments.experiment_015_operator_growth` to regenerate the three tables and figure. The metadata lists residuals and scope.
