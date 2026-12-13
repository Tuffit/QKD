# Experiment 017 — Active-adversary security under physical locality

**A protected chain with bounded nearest-neighbor interactions certifies a nonzero hiding interval against arbitrary admissible boundary strategies, including adaptive quantum memory.** The proof gives the factorial distance bound and a hybrid bound for many independent preparations with joint boundary control. It assumes a protected interaction graph, a common lab clock, and no secret-dependent input from outside that graph.

The archived Experiment 016 projective intervention is reproduced exactly at seed 7. Its achievable success is **53.7884%**, even though the passive collective upper at the same drift time is **50.6333%**. The elapsed intervention clock 0.269937 is below that experiment’s passive certified endpoint 0.277708. This is a regression of a different architecture and is not constrained by the new chain bound.

## What enforces the bound

Alice’s bit changes only the input-site preparation. Bob’s accessible terminal system includes the boundary, all private quantum memory, and all classical records. Local operations, including an arbitrary instrument implemented through dilation, can be absorbed into the boundary description. The common interaction picture preserves the norm and support of each dressed link. Comparing backward observables on consecutive suffixes inserts one time integral and one factor of 2gⱼ/ℏ per link. The norm of the discarded observable supported away from the input is irrelevant because both honest hypotheses have the same reduction there. The proof covers continuous physical time.

For distance d and uniform g, the certified trace distance of M independent challenges under a joint receiver is bounded by min(1, M(2gt/ℏ)^d/d!). The factor M comes from replacing the input of one register at a time. Grouping all the other registers with the output site leaves each protected path intact. This argument requires the absence of inter-register bulk couplings. The exact 51% endpoint of this certificate is ℏ/(2g) × (0.02 d!/M)^(1/d). Its leading scale at fixed M and large d is ℏd/(2eg). [Complete theorem and proof](experiment_017_theorem.md)

| Preparations M | 3 sites | 4 sites | 6 sites |
|---:|---:|---:|---:|
| 1 | 0.1 | 0.246621 | 0.595679 |
| 10 | 0.0316228 | 0.114471 | 0.375848 |
| 100 | 0.01 | 0.0531329 | 0.237144 |
| 1,000 | 0.00316228 | 0.0246621 | 0.149628 |
| 100,000 | 0.000316228 | 0.00531329 | 0.0595679 |

The table is analytic extrapolation in preparation count. Only a pair of registers was simulated jointly, for spin chains of lengths 2 and 3. Those trials used a parity probe on both boundaries, with adaptive and coherent variants and a joint final output. The early clock proof applies to arbitrarily many copies under the same hybrid and graph assumptions, independently of these finite tests.

## Numerical systems and adversarial verification

The spin chains use uniform nearest-neighbor number-conserving XY hopping at g=1 and lengths 2 through 6. Alice encodes vacuum versus a first-site excitation. The fermionic chains use two complex modes per cell, dual-rail preparation with one fermion in the input cell, uniform identical hopping on both rails, and lengths 2 through 4. Each complete inter-cell link has operator norm one, so the hopping rate on each rail is 0.5. The fermion hypotheses have global odd parity, and the Hamiltonian and permitted instruments preserve physical parity. The bit-independent complement is verified at preparation. Fermionic signed reductions of complete physical modes are checked independently of tensor reductions.

The third model uses two spin modes per cell and the same dual-rail link. A 0.71 onsite exchange and a staggered 0.31 detuning are compared with the same blocks and the same links with onsite dynamics removed. The certified endpoint agrees exactly at each matched length. The passive trajectories differ, demonstrating that internal dynamics can change honest decoding without changing this locality guarantee.

The finite attack table contains 2,940 one-register records and the composition table contains 252 two-register records. The strategies include single projective, two fixed and adaptive projective interventions, a coherent parity probe, and a midpoint unitary. Instruments consume no elapsed time in this mathematical control model. They leave the protected links unchanged. Distinguishability with a classical transcript is evaluated on a direct sum of unnormalized conditional output states. The coherent probe retains the ancilla and its off-diagonal blocks. The erased-record control sums the branches before taking trace distance. All strategies tested satisfy the analytic certificate within tolerance.

The 21 one-slot spin SDPs optimize over an arbitrary intervention with private memory at the midpoint and a terminal decision. The causal normalization is checked on each process. Numerical primal repair uses positive normalization, exact partial-trace rescaling up to roundoff, and clipping the effect between zero and its tester normalization. Dual slack is repaired by identity shifts. The largest repaired primal–dual gap in trace-distance units was **2.73512e-08**. These small floating-point gaps enclose a fixed-slot optimum to numerical precision. They do not bound strategies with different slot times or more interventions. The analytic theorem supplies the latter guarantee. [Quantum strategy discrimination](https://arxiv.org/abs/1008.4636)

An independently propagating matrix-exponential action cross-checks the diagonalized implementation. The exactly solved uniform single-particle path supplies the honest spin and dual-rail comparison. A separate driven check multiplies every link by 0.65 + 0.35 sin(t), evolves each intervention interval in its actual time order, and checks the integrated-envelope certificate against the exact transfer formula and a midpoint intervention. The tracked attainable and analytic values are in separate columns.

## Negative controls and unintended couplings

| Four-site spin control | First sampled passive guess above 51% | Peak passive guess through time 8 | Violates ideal-chain certificate at a sampled point |
|---|---:|---:|---|
| protected chain | 1 | 0.986327 | No |
| full access | 0 | 1 | Yes |
| expanded access | 0.55 | 0.986867 | No |
| shortcut 0.4 J | 0.41 | 0.900519 | Yes |
| global acceleration ×3 | 0.34 | 0.985593 | Yes |
| strengthened terminal link ×5 | 0.7 | 0.52596 | No |
| decoupled middle link | — | 0.5 | No |
| weak nonlocal 0.001 J | 1 | 0.986593 | No |
| weak nonlocal 0.01 J | 1.05 | 0.988848 | No |
| weak nonlocal 0.05 J | 1.1 | 0.996702 | No |
| weak nonlocal 0.2 J | 1.35 | 0.984539 | Yes |

Full access gives immediate recovery. Expanded access removes a protected cut and gives an earlier sampled threshold crossing. Increasing the terminal link above g changes the first passive threshold crossing, even though it does not violate the loose original certificate at the sampled points. Decoupling the middle link yields exact hiding for the ideal graph and removes the honest release. The shortcut and sped-up dynamics can exceed the old analytic upper because they violate its physical premises.

For a norm-bounded off-graph perturbation with unchanged access, Duhamel adds at most (2/ℏ) ∫‖K‖∞ to the active trace-distance upper bound. The weak-link trials include 0.001, 0.01, 0.05 and 0.2 J. The 0.2 J shortcut violates the unperturbed guarantee at some sampled clocks while crossing the fixed 51% threshold later than the ideal chain. Relative phase and interference can delay a fixed passive threshold, so earlier leakage relative to the original bound and earlier threshold crossing are different assertions. All corrected bounds hold in these tests.

## Honest release and the remaining physical requirements

| System | Sites | Certified active endpoint | Passive 51% crossing | First ≥95% sample | First sampled duration | Conservative ratio | Peak |
|---|---:|---:|---:|---:|---:|---:|---:|
| spin | 2 | 0.01 | 0.141897 exact | 1.25 | 0.6 | 0.008 | 0.999992 |
| spin | 3 | 0.1 | 0.545237 exact | 1.9 | 0.6 | 0.0526316 | 0.999897 |
| spin | 4 | 0.246621 | 0.995378 bracketed | 2.55 | 0.5 | 0.0967142 | 0.986327 |
| spin | 5 | 0.416179 | 1.45913 bracketed | 3.2 | 0.35 | 0.130056 | 0.971047 |
| spin | 6 | 0.595679 | 1.92961 bracketed | 3.85 | 0.2 | 0.154722 | 0.955768 |
| fermion dual rail | 2 | 0.01 | 0.283794 exact | 2.5 | 1.25 | 0.004 | 0.999991 |
| fermion dual rail | 3 | 0.1 | 1.09047 exact | 3.8 | 1.25 | 0.0263158 | 0.999994 |
| fermion dual rail | 4 | 0.246621 | 1.99076 bracketed | 5.1 | 1.05 | 0.0483571 | 0.986327 |
| static block | 3 | 0.1 | 1.09047 exact | 3.8 | 1.25 | 0.0263158 | 0.999994 |
| internal block | 3 | 0.1 | 1.12231 bracketed | — | — | — | 0.90608 |
| static block | 4 | 0.246621 | 1.99076 bracketed | 5.1 | 1.05 | 0.0483571 | 0.986327 |
| internal block | 4 | 0.246621 | 2.11455 bracketed | — | — | — | 0.833018 |

A bracketed passive crossing is a root between the last sampled hidden point and the next sample. It is a numerical timing estimate. Late windows are sampled contiguous runs and do not certify correctness between samples. The ratio divides the continuous active hiding endpoint by the first sampled 95% time. The internal-dynamics controls did not reach 95% by the time-8 horizon. This shows how a nonzero active hiding certificate can coexist with either successful honest release or unsuccessful readout, depending on the dynamics.

For fermions the proof uses even algebras on disjoint complete physical modes and local even dilations. The lattice calculations validate this instantiation. Applying the theorem to SYK requires an experimentally meaningful decomposition into protected cells, calibrated inter-cell link norms, bounds on parasitic couplings, and an honest decoder operating beyond the certified endpoint. Tightness of the general bound and improved composition remain open. Computational security, complete timed commitment and a relativistic device remain unsupported.

## Reproduction and data

Run `python -m experiments.experiment_017_locality_bound` to regenerate the data, report and figures. Run `python -m unittest discover -q` for the full test suite. The run records software versions, tolerances and the archive seed in the metadata. The local chain models are deterministic. Time is reported in gt/ℏ with g=ℏ=1 for the simulations.

[Metadata](experiment_017_metadata.json) · [Active strategies](experiment_017_active.csv) · [Passive snapshots](experiment_017_passive.csv) · [One-slot optimization](experiment_017_process.csv) · [Composition](experiment_017_composition.csv) · [Negative controls](experiment_017_controls.csv) · [Honest release](experiment_017_release.csv)

- [Physical architecture (PDF)](experiment_017_figures/01_architecture.pdf) · [PNG](experiment_017_figures/01_architecture.png)
- [Passive and active distinguishability (PDF)](experiment_017_figures/02_active.pdf) · [PNG](experiment_017_figures/02_active.png)
- [Certified hiding versus distance (PDF)](experiment_017_figures/03_distance.pdf) · [PNG](experiment_017_figures/03_distance.png)
- [Composition and preparation budget (PDF)](experiment_017_figures/04_composition.pdf) · [PNG](experiment_017_figures/04_composition.png)
- [Failure of physical assumptions (PDF)](experiment_017_figures/05_negative_controls.pdf) · [PNG](experiment_017_figures/05_negative_controls.png)
- [Hiding and honest release (PDF)](experiment_017_figures/06_honest_release.pdf) · [PNG](experiment_017_figures/06_honest_release.png)
