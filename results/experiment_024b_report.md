# Experiment 024B | Active hiding in engineered dual-rail spin chains

**Yes.** The fixed-occupation certificate survives unrestricted terminal qubit control. A reversed Jordan–Wigner transformation on the **protected part of each rail only** isolates the source dependence. The remaining Hamiltonian acts as identity on both source qubits. No parity rule is imposed on Bob in the spin proof.

For a fixed source column $B_b$ with zero compressed generator, let $F_b=\int_0^t\|G(s)B_b\|\,ds$. The [abstract lemma](experiment_024b_theorem.md) gives distance at most $F_b^2$ to the common reference. Two orthogonal source transitions give $F_b=\sqrt2 E_L$ on each spin pair. With $\mathcal D$ the differing chains,

$$
D_{\rm active,S}(t)\le \min\left(1,4\sum_{i\in\mathcal D} E_i(t)^2\right)
=\min(1,4M E_L(t)^2)
\quad\text{for identical chains.}
$$

At fixed $L,M$ the optimal distance scales as $\Theta(t^{2(L-1)})$ by the shortest path and passive lower bound. Its leading coefficient remains unknown.

## Integrated result

All times use $\hbar=g_{\max}=1$. At $L=64$, $\omega=1/64$, the first mirror is $32\pi\simeq100.53096491487338$. The source revives at $64\pi$. For equal priors a pairwise distance target of 0.02 permits guessing probability at most 0.51. Each left endpoint below is rounded down and each right endpoint up.

| 022 configuration | Differing chains | Guaranteed through | Witness violation by | End of optimal hiding as a fraction of mirror time |
|---|---:|---:|---:|---:|
| A • uncoded | 771 | 72.9804279007 | 74.4965011683 | **72.594974% to 74.103041%** |
| B • extended Hamming | 1,548 | 72.2267578226 | 73.6874651026 | **71.845284% to 73.298277%** |

![Guaranteed prefix and unresolved endpoint interval](experiment_024b_figures/06_brackets.png)

The [directed arithmetic replays](experiment_024b_integrated.csv) exactly reproduced the archived integers for both integrated rows and three smaller cases. The one-body restriction, units, absolute integral and root inequality are identical. The shared-memory formula also transfers for the specified circuit. The right endpoints are verified violations for known ordered candidate pairs with signs available before the pulse. They do not describe recovery of an unknown random secret. The exact optimal deadline remains between the endpoints. The dotted passive curves and sampled memory estimates in the figure are display values.

## Decision gates

| Gate | Outcome |
|---|---|
| A • models | F uses an even enlarged fermionic lab. Q uses exact protected-first Jordan–Wigner hopping matrices with ordinary terminal operations. S uses local XY exchange and arbitrary terminal qubit operations. |
| B • reference | Only the cut coefficient multiplying the initial source lowering or raising operator involves cell one. Other protected terms and the whole lab are common. |
| C • theorem | The input-column lemma proves the same constant for S. A second proof uses projected vectors and effects. |
| D • checks | No excess above the cap within tolerance in 1,694 matched or unrestricted circuit comparisons. Three fixed-schedule integer dual caps verified for both matrix and spin processes. |
| E • memory | All 70 spin readout comparisons agree with the exact formula. The known-pair duration brackets carry over unchanged. |
| F • protocol | Ideal masked encoding, conditional hiding, scheduled occupation readout and full-preimage restoration transfer under the original trust assumptions. |

## What coincides, and why

1. **Universal upper bound.** F, Q and S admit the same fixed-source estimate. Physical superselection is specific to F. Algebraic source grading, the zero source diagonal, fixed input and independence of the reference serve different purposes.
2. **Passive law.** For the honest preparations the one-excitation transfer probability is $p=\sin^{2(L-1)}(\omega t/\hbar)$. The passive snapshot distance is exactly $1-(1-p)^M$.
3. **Optimal active value.** The [separate simulation proof](experiment_024b_spin_fermion_comparison.md) shows equality for the stated ideal games. It uses a private fermion to lift ordinary decision circuits into the even algebra, and a coherent record of rail parity changes to account for graded reordering signs. This requires independent charge-preserving drifts, definite initial rail occupations conditional on the classical hypothesis, the specified terminal factors and arbitrary finite extra memory. The proof neither solves for the common optimum nor assumes the same gates have the same action.

For example, at $L=2,M=1,t=3$, a midpoint terminal $Y$ gives sampled distances about 0.994996 in S and below $5\times10^{-16}$ in Q. Their raw Hamiltonians differ on higher occupation sectors. At $t=1.5$ the best sampled spin distance was 0.627439 versus 0.542862 among the archived F controls. The larger collection includes actions at time zero. Over 28 device-deadline pairs the best sampled spin value exceeds the archived sample maximum in 25 cases. These are comparisons of selected rules and schedules. The three finite dual caps apply only with vacuum terminals, one midpoint intervention and no initial pulse.

![Numerical sample comparison with schedule-specific caps](experiment_024b_figures/04_comparison.png)

## Numerical checks and limitations

* Full matrix construction uses independent Pauli products for S and explicit strings for Q. Tests verify bond spectra, mirror and revival, CAR within each protected rail, commuting rails, complex coefficient sign, reference support, source-column norms and orthogonality. The largest bridge reconstruction error was below $1.72\times10^{-15}$. The driven ODE comparison restored the physical lab within $5.29\times10^{-15}$.
* Devices were one chain of length 2, 3 or 4 and two length-2 chains. Across seven deadlines we replayed 966 archived cases and evaluated 728 additional unrestricted cases. These include Pauli gates, Hadamard, rotations, CNOT, controlled rotations, coherent copies, swaps, unrestricted Haar draws, initial injection, repeated measurements and adaptive feedback. Joint random gates act on both terminal pairs and two private qubits. All branches remain subnormalized until their trace norms are summed. The maximum normalization error was below $6.67\times10^{-15}$. The archived F replay via Q matched within $3.45\times10^{-15}$.
* Of the additional evaluations, 644 had a nonzero terminal-parity commutator above $10^{-9}$. Some reached unit probability of more excitations than the initial device. No high-occupation cases were excluded. Of all 1,694 comparisons, 964 had a universal cap below one. The numerical acceptance tolerance was $2\times10^{-10}$. Only the theorem and the separate directed calculations supply universal or certified statements.
* The fixed shared-memory circuit used the original neutral-qubit basis and a direct occupation and $Y$ readout, including reversed orientations on two chains. Maximum difference from the analytic bias was below $2.56\times10^{-15}$. The archived witness at $s=63t/64,\theta=\pi/4$ was checked by integer interval arithmetic.
* Five [out-of-scope probes](experiment_024b_proof_review.md) violate extensions of the formula. These involve source superpositions, correlations with the interior or terminal, a source-dependent reference drive, and added physical access. Two more probes with inter-rail exchange and a nonquadratic interaction invalidate the linear evolution step. Those samples furnish no violation of the inequality.

The spin substitution preserves the ideal protocol's conditional physical guarantees. It supplies no new classical functionality, admission advantage, side-channel protection, experimental hardware evidence or computational hardness result. The mathematical review is internal. Prior work covers major ingredients, and priority for the combined statements is unresolved.

## Reproduction

Starting revision `6a624cd51469cd7708aecfbd7877ec2e6a6f85c9`. The [metadata](experiment_024b_metadata.json) records hashes, seeds, versions and tolerances. The recorded environment used Python 3.11.0, NumPy 2.1.0, SciPy 1.14.0, Matplotlib 3.11.2 and CVXPY 1.9.4. CVXPY is imported by the archived verification module. No new SDP solve is required. From the repository root run

```sh
OPENBLAS_NUM_THREADS=2 python -B -m experiments.experiment_024b_spin_hiding
python -B -m unittest -q experiments.test_experiment_024b_spin_hiding
python -B -m unittest discover -q
```

The entry point supports `--output-dir PATH`. It writes twelve CSV tables, metadata and seven matched PDF and 300-dpi PNG pairs. The research documents are maintained separately. The regression suite reads the bundled tables under `results`. The recorded full run passed **194 tests** in 35.039 seconds, including 178 existing and 16 new tests. Historical files are unchanged.

## Artifact index

* [Theorem](experiment_024b_theorem.md) · [Proof review](experiment_024b_proof_review.md) · [Three-model comparison](experiment_024b_spin_fermion_comparison.md) · [Protocol scope](experiment_024b_security_scope.md) · [Literature](experiment_024b_literature_review.md) · [Supervisor response](experiment_024b_reviewer_response.md)
* [Entry point](../experiments/experiment_024b_spin_hiding.py) · [Spin matrices](../experiments/experiment_024b_spin.py) · [Circuits](../experiments/experiment_024b_controls.py) · [Equivalence and dual checks](../experiments/experiment_024b_equivalence.py) · [Tests](../experiments/test_experiment_024b_spin_hiding.py)
* [Normalization](experiment_024b_normalization.csv) · [Ordering](experiment_024b_ordering.csv) · [Decomposition](experiment_024b_decomposition.csv) · [Columns](experiment_024b_columns.csv) · [Compression](experiment_024b_compression.csv) · [Simulation equivalence](experiment_024b_equivalence.csv)
* [Individual circuits](experiment_024b_controls.csv) · [Sample comparison](experiment_024b_comparison.csv) · [Integer dual checks](experiment_024b_duals.csv) · [Memory readout](experiment_024b_memory.csv) · [Assumption probes](experiment_024b_scope.csv) · [Integrated certificates](experiment_024b_integrated.csv)
* [Figures](experiment_024b_figures/) include the architecture, reference split, orthogonal source outputs, model comparison, parity-changing controls, verified intervals and short-time scope.

## Recommendation

Proceed to 025 as a separate study of the common optimal distance. The priority is a uniform approximation theorem relating continuous control to finite schedules with explicit error, or a sharper analytic bound on the leading coefficient. This experiment leaves both questions open.
