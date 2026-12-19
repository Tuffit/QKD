# Experiment 023B — Research review and reproducibility closure

**Decision.** Ready for a separate Experiment 024 design review. The numerical baselines are reproducible with two documented corrections. The current active certificate remains a sufficient bound. Its distance from passive performance does not measure an achievable improvement for an adversary. No Experiment 024 research or new cryptographic construction was undertaken.

**Review baseline** [Tuffit/QKD at cdbf480](https://github.com/Tuffit/QKD/tree/cdbf4803f27d02fb3ec74b540cd0a68c9b3d90df). All historical result files are preserved. The live [022 scheduling guard](../experiments/experiment_022_protocol.py) is the only changed pre-existing source. [Reviewer response](experiment_023b_reviewer_response.md) · [Numerical corrections and claim wording](experiment_023b_corrected_claims.md) · [Security scope](experiment_023b_security_scope.md) · [Run metadata](experiment_023b_metadata.json)

## Executive findings

* Under the full dual-rail bond normalization, the 64-cell mirror occurs at **100.53096491487338**. The original source revives after twice that time. Bob has one terminal cell per retained chain.
* For 257 bits and three retained registers, the uncoded active certificate extends through **53.5312866851**. The apparent 47-unit difference is a rounding effect. The coded certificate extends through **52.9422820264**.
* Conditional on each shared 1% static link draw, missed transfers are erasures. Averaging complete-word probabilities gives **16.258251%** uncoded and **99.993280%** coded. This gain does not carry over to arbitrary detector errors.
* All 222 audit discrepancies are accounted for. They arise in the eight-cell dephasing grid and derived outcomes. The original code rankings survive. A separate scheduler correction prevents release at zero elapsed time for enormous clock origins.
* Five sacrifices among eight bound acceptance together with failed recovery by **1/56**. Four sacrifices give **1/70** with a slightly shorter hiding prefix. The probability of failure conditioned on acceptance can reach one.
* Fixed-link RMS comparisons reproduce all four reported SYK exceptions. The two in profile 009 depend strongly on decoder scheduling. Those in profile 015 persist with time-calibrated decoding. The evidence supplies no single causal mechanism.

## 1. Physical normalization and the mirror

Each of two independent fermion rails contributes $J_j(c^\dagger_{j+1}c_j+c^\dagger_jc_{j+1})$ on bond $j$. The single-rail spectrum is $- |J_j|,0,0,|J_j|$. The two rail terms are even and commute. Simultaneously occupying both positive hopping eigenmodes gives energy $2|J_j|$, attaining the sum-of-norms upper bound. The maximum may occur outside the one-excitation sector.

The independent [Jordan–Wigner check](experiment_023b_fock.csv) builds matrices as products of Pauli Z strings and local two-level lowering matrices. All six bonds on lengths 2, 3 and 4 were diagonalized on their full 16, 64 and 256 dimensional spaces. The largest norm residual was $8.89\times10^{-16}$ or smaller. The mirror transformation of a creator was checked on the whole space.

Let $d=L-1$ and $J_j=\omega\sqrt{j(L-j)}$ with $\omega$ an **energy**. In the symmetric subspace of $d$ spins the normalized weight states have couplings $\omega\sqrt{j(d-j+1)}$ under $\omega\sum_s X_s=2\omega S_x$, with dimensionless spin generator. Each constituent spin rotates independently. From weight zero the endpoint amplitude is $(-i\sin(\omega t/\hbar))^d$ and the source amplitude is $\cos^d(\omega t/\hbar)$. Thus the first perfect transfer is $T=\pi\hbar/(2\omega)$. See also [Christandl et al. on engineered state transfer](https://arxiv.org/abs/quant-ph/0309131).

For even $L$, $J_{\max}=L\omega/2$ and $g_{\max}=2J_{\max}=L\omega$. The general odd-length expression uses $\max_j\sqrt{j(L-j)}$ directly.

| Clock convention | Dimensionless clock at first transfer | 64 cells |
|---|---|---:|
| Maximum hopping in one rail | $J_{\max}T/\hbar=\pi L/4$ for even $L$ | 50.2654824574 |
| Maximum full bond norm, used in 018–022 | $\tau=g_{\max}T/\hbar=\pi L/2$ for even $L$ | 100.5309649149 |
| Hopping prefactor as angular frequency $\omega/\hbar$ | $\omega T/\hbar=\pi/2$ | 1.5707963268 |
| Spin rotation rate $\Omega=2\omega/\hbar$ | $\Omega T=\pi$ | 3.1415926536 |

The [normalization table](experiment_023b_normalization.csv) tests seven lengths. At 64 cells dense one-particle evolution gives source occupation $2.41\times10^{-32}$ and terminal occupation one to floating precision at $T$. At $2T$ the terminal occupation is $7.08\times10^{-32}$ and the source has revived. These are model times, without a conversion to seconds. The historical [019 controls](experiment_019_report.md) use the same full link convention with extra modes. Local SYK interactions there do not inherit the exact quadratic mirror law.

![Physical clock and endpoint populations](experiment_023b_figures/01_normalization.png)

## 2. Access, distance and the two deadlines

Each retained chain has 64 cells. Bob gets exactly the last one, comprising two complex fermion modes or four Majorana coordinates. The first 63 cells stay protected. He may use arbitrarily large finite quantum memory, even operations with references, joint adaptive controls across terminals, private ancillas and retained measurement records. The protected paths may not be rerouted, accelerated or jointly coupled through a new interface. Local number changes compatible with parity are allowed on the boundary. [Scope and stages](experiment_023b_security_scope.md) specify the two games and operational closure.

| Integrated setting | A, uncoded | B, shortened Hamming |
|---|---:|---:|
| Prepared / retained registers | 8 / 3 | 8 / 3 |
| Prepared / retained chains | 2,056 / 771 | 4,136 / 1,551 |
| Bob's complex modes / Majoranas | 1,542 / 3,084 | 3,102 / 6,204 |
| Protected cells after sacrifice | 48,573 | 97,713 |
| Code length / diameter | 257 / 257 | 517 / 516 |
| Worst differing-chain count $M$ | 771 | 1,548 |
| First 95% complete recovery | 100.1900180110 | 97.7767501342 |
| Mirror release | 100.5309649149 | 100.5309649149 |

The [access table](experiment_023b_access.csv) includes all ten 022 configurations. Transport is paused during loading and audit. Before admission, the retained set cannot be presumed known. A conservative all-eight budget under unchanged interface assumptions would count 2,056 or 4,128 differences and give 52.704327 or 52.124422 units of transport. These numbers alone do not justify an early source measurement or residual motion. During the ideal audit use common authorized disclosures and remove the sacrificed inputs. After admission count differing physical symbols only, using the exact code diameter for worst-case pairs. Conditioning on classical values is necessary to obtain product preparations.

### Passive and active calculations

At time $t$, let $p=\sin^{2d}(\omega t/\hbar)$. Each dual-rail output has probability $1-p$ on a common vacuum and $p$ on one of two orthogonal occupied rails. The two states commute and their trace distance is $p$. For $M$ independent differing symbols all common mass is the event that all $M$ erase. Therefore $D_{\rm passive}=1-(1-p)^M$. The implementation uses `-expm1(M*log1p(-p))`, handling the endpoints explicitly. Terminal reductions and direct trace norms on up to three small-chain copies agree within $1.12\times10^{-15}$. Exact global distinguishability with retained memory under arbitrary active control is a different quantity.

For the [017 general argument](experiment_017_theorem.md), backward comparison across each successive protected cut contributes $2g_j/\hbar$, where $g_j=2|J_j|$. Time ordering gives $t^d/d!$. The initial complement equality removes the disconnected term. Substitution of $\prod_j |J_j|=\omega^d d!$ and a hybrid over changed chains give $\min(1,M(4\omega t/\hbar)^d)$.

For [018's specialized argument](experiment_018_analytic_derivation.md), cut the last link and propagate a source creator forward on the isolated quadratic prefix. Its commutator with the removed hopping has norm $|J_d|$ times the norm of the last protected coefficient. Repeating the prefix comparison gives error $e_b\le(\prod_j|J_j|)(t/\hbar)^d/d!$ in creator norm. The true creator acts on the actual common evolved vacuum, which can contain boundary-created particles. A norm-one even output observable commutes with the cut creator. Its expectation differs from the common baseline by at most $2e_b$ for each bit. Trace-distance duality divides the sum by two. Replacing changed symbols one at a time yields the existing certificate

$$
D_{\rm active}(t)\le\min\{1,2M(\omega t/\hbar)^d\}.
$$

This requires the protected number-conserving quadratic bulk, the specified bridge and the vacuum-plus-excitation comparison. The receiver's own operations need not be Gaussian. For different words $M$ is the actual encoded Hamming distance summed over retained factors. Identical preparations have distance zero. A worst-case diameter is used below.

### Results at pair target 0.02

The denominator throughout this table is the nominal mirror time. The [018 report](experiment_018_report.md) also quotes ratios to the first 95% **guess**, which use a different denominator.

| Case | Passive time / coverage | General active time / coverage | Quadratic active time / coverage | Passive minus quadratic |
|---|---:|---:|---:|---:|
| One chain | 84.665208 / 84.2180% | 15.036689 / 14.9573% | 59.488627 / 59.1744% | 25.0436 pp |
| A | 74.705274 / 74.3107% | 13.530877 / 13.4594% | 53.531287 / 53.2486% | 21.0622 pp |
| B | 73.890462 / 73.5002% | 13.381997 / 13.3113% | 52.942282 / 52.6627% | 20.8375 pp |

The active guarantee is a lower bound on the duration known to meet the target. The optimized receiver can choose to remain passive, so the first passive crossing also limits the possible active hiding interval. At A's certified endpoint the passive distance is only $3.77\times10^{-14}$. The gap of 21.17399 time units leaves uncertainty over the true optimum. [Archived achieved distances](experiment_023b_achieved.csv) are finite witnesses. For example, at $L=3$, $t=1.148913$, one projective policy achieved 0.024374 against a bound of 0.33. That small system and finite policy set cannot identify the optimal 64-cell receiver. [Threshold table](experiment_023b_certificates.csv) · [Curves](experiment_023b_curves.csv)

![Passive trace distance, active bounds and clock markers](experiment_023b_figures/02_hiding.png)

## 3. The apparent 47-unit gap and the clock fault

The path in the archive is `022 configuration → 021 budget → 020 endpoint`. The endpoint evaluates a closed form using logarithms of link products. The first 95% recovery clock uses a different calculation. For A the independent analytic values are

$$
T_h=64(0.01/771)^{1/63}=53.53128668512359997912\ldots,\qquad
T-T_h=46.99967822974978365168\ldots
$$

The gap is smaller than 47 by approximately 0.00032177025021635. [High precision and grid data](experiment_023b_time_grid.csv) store 90-digit decimal evaluations using a Machin series for $\pi$. An independent bracketed root agrees to binary64 precision. B's corresponding gap is 47.58868288851356877.

| Sample spacing | Last passing time A | Shortfall to analytic endpoint | Gap from this sample to mirror |
|---:|---:|---:|---:|
| 1 | 53 | 0.531287 | 47.530965 |
| 0.1 | 53.5 | 0.031287 | 47.030965 |
| 0.01 | 53.53 | 0.001287 | 47.000965 |
| 0.001 | 53.531 | 0.000287 | 46.999965 |

The independent software fault at origin $2^{61}$ is real. Exact arithmetic on represented times and upward rounding of the deadline now prevent premature release. The live simulator refuses starts with deadline spacing exceeding $10^{-9}$ times its nominal duration. Timestamp equality is idempotent. Negative, backward, nonfinite and unsupported inputs fail before mutation. See the [clock trials](experiment_023b_clock_precision.csv) and [representation contract](experiment_023b_corrected_claims.md). The fix does not establish a physical time source.

## 4. Why the recovery probabilities differ

Each held-out 020 draw uses seed sequence [seed, 20020], seeds 2001–2024. Regenerate link perturbations uniformly within ±1%, then divide by the larger of one and twice the largest perturbed hopping. Diagonalize that real symmetric 64-site path at the frozen mirror. The amplitude is $\sum_j V_{Lj}V_{1j}e^{-iE_jT}$. Both rails have identical static transport. The conditional ternary law is $(p,0,1-p)$, in order correct, wrong and erased. The largest conditional discrepancy against the archive is $8.33\times10^{-15}$ or smaller.

The common draw has a mean erasure probability of 0.879953% and a range of 0.195738% to 1.727363%. Wrong-rail probability is zero throughout. The corresponding conditional correct probability ranges from 98.272637% to 99.804262%. Mean success, minimum and maximum of full words are 16.258251%, 1.135484% and 60.438709% uncoded, versus 99.993280%, 99.962235% and 99.999993% coded. These are empirical means and extrema over 24 specified draws, with no population guarantee.

The independent [syndrome implementation](../experiments/experiment_023b_channels.py) retains all binary strings with zero syndrome under columns $(14,13,11,7,8,4,2,1)$ interpreted as four-bit vectors. Shortening fixes the omitted rightmost data positions to zero and deletes them. For 257 bits, 64 full $[8,4,4]$ blocks and one $[5,1,4]$ block use 517 symbols. Their maximum difference weights are eight and four, giving $64\cdot8+4=516$. [Enumeration](experiment_023b_blocks.csv) covers 9,720 ternary observations across all widths.

If two words satisfied $2e+s<4$ for the same observation, they could differ on at most $e_1+e_2+s<4$ positions, contradicting the minimum distance. The test accepts at most one word. A wrong center can still be accepted outside the transmitted word's guaranteed radius. For erasures alone each block of size $n$ succeeds with

$$
G_n(p)=\sum_{s=0}^3\binom ns p^{n-s}(1-p)^s,\quad
P_A=p^{257},\qquad P_B=G_8(p)^{64}G_5(p).
$$

This is the declared bounded decoder, which refuses some uniquely solvable erasure patterns. For independent draws per symbol evaluate the word law on the mean ternary channel. For shared disorder average the conditional word laws. For several retained registers with a common draw and conditional independence, average $1-(1-P_z)^R$ over draws. Do not exponentiate a marginal failure rate in that case.

| Model | Uncoded correct | Coded correct | Coded wrong | Coded refused |
|---|---:|---:|---:|---:|
| A · 1% erasures | 0.075552 | 0.99995657 | 0 | 0.00004343 |
| B · 1% independent flips | 0.075552 | 0.84082007 | 0.00288927 | 0.15629066 |
| C · 0.5% flips and 0.5% erasures | 0.075552 | 0.95554712 | 0.00164897 | 0.04280391 |
| D · 1% shared static links | 0.162583 | 0.99993280 | 0 | 0.00006720 |
| E · 1% independently redrawn links | 0.103159 | 0.99997386 | 0 | 0.00002614 |
| F · 1% common inversion | 0.990000 | 0.99000000 | 0.01000000 | 0 |

A–C are illustrative equal-total-error controls. The 1% link parameter in D and E refers to a perturbation envelope. F flips the entire readout in one branch. These are decoder outcomes before validation. The [channel summary](experiment_023b_channels.csv) includes the means and extrema of every conditional symbol category. The [disorder table](experiment_023b_disorder.csv) also isolates shortening. Padding the last bit to an ordinary full block and requiring its complete decoding gives 0.9999318325 mean recovery with 520 symbols. Shortening saves three symbols and gains 0.0000009711. Leaving that one bit uncoded gives 0.9911343083 with 513 symbols. Most of the advantage over uncoded transfer comes from protecting the full blocks against erasures.

### Dephasing correction

An independent real density-generator recurrence recomputes the 61 times at each of two rates in 35- and 55-digit decimal arithmetic. The original eight-cell grid discrepancies divide into four correct-rail fields, two erasure fields, 108 word probabilities and 108 declared failures. Reconstructing the downstream results with their old input probabilities reproduces them to $4.51\times10^{-15}$. There is no unexplained prior flag. The largest success correction moves 0.4080491564 to 0.4081817265 at 128 uncoded bits. None of the 20 rank comparisons changes. The [detailed diagnosis](experiment_023b_corrected_claims.md), [grid](experiment_023b_phase_grid.csv), [field-level errata](experiment_023b_phase_corrections.csv) and [rankings](experiment_023b_phase_rankings.csv) are separate from archived tables.

## 5. Admission budgets

Fix authenticated labels and physical factors before an independent uniform challenge. Use exact admission projectors $P_i$ and $Q_i=I-P_i$. For each size-$a$ subset place $P_i$ on audited factors and $Q_i$ elsewhere. Distinct patterns are orthogonal on at least one factor. The norm of their average is $1/\binom Ka$. This holds on arbitrary entangled inputs and with private purifications. A selective response has a subnormalized deposit marginal bounded by the original marginal and can only remove accepting mass. The argument needs immutable custody and the same tests for every valid response.

At an undisturbed mirror the expected preparation supplies the correct decoded label. Positivity and $P_i F_i P_i=0$ give the local failure effect $F_i\le Q_i$. With product effects, correctly associated masks, the fixed classical relation, honest decoding of every retained register and a validator accepting the fixed witness, absence of any valid forced candidate is bounded by the all-fail product. Hence the unconditional event **acceptance and no valid forced candidate** has probability at most $1/\binom Ka$. A deposit correct exactly on one targeted audit subset and wrong everywhere else can saturate the bound. Its conditional failure given acceptance is one. The complement of this joint risk includes successful recovery as well as rejection.

| Audited of 8 | Retained | Joint bound | Hiding A / B | Retained chains A / B | Ideal recovery at mirror |
|---:|---:|---:|---:|---:|---:|
| 3 | 5 | 1/56 | 53.0990 / 52.5147 | 1,285 / 2,585 | 1 |
| 4 | 4 | 1/70 | 53.2874 / 52.7011 | 1,028 / 2,068 | 1 |
| 5 | 3 | 1/56 | 53.5313 / 52.9423 | 771 / 1,551 | 1 |

All three preparations cost 2,056 chains A or 4,136 B, including sacrifices. Each chain has 64 cells, 128 complex modes and 256 Majorana coordinates. There are $2an$ audited and $2(K-a)n$ scheduled occupation reads, excluding initialization checks and optional capture memory. The budget counts abstract modes.

| K | Central joint bound | Central hiding A / B | Prepared chains A / B | Pareto audit counts within each code |
|---:|---:|---:|---:|---|
| 8 | 1.42857e−2 | 53.287 / 52.701 | 2,056 / 4,136 | 4–7 |
| 16 | 7.77001e−5 | 52.704 / 52.124 | 4,112 / 8,272 | 8–15 |
| 24 | 3.69801e−7 | 52.366 / 51.790 | 6,168 / 12,408 | 12–23 |
| 32 | 1.66367e−9 | 52.128 / 51.554 | 8,224 / 16,544 | 16–31 |
| 64 | 5.45666e−19 | 51.557 / 50.990 | 16,448 / 33,088 | 32–63 |
| 132 | 2.64978e−39 | 50.968 / 50.407 | 33,924 / 68,244 | 66–131 |

The [540 rows](experiment_023b_budgets.csv) cover all nontrivial allocations and both codes. Minimize ideal joint probability and total prepared chains, maximize certified duration and scheduled honest recovery. The latter equals one at the ideal mirror. Symmetry eliminates each $a<K/2$ in favor of $K-a$. From the center onward, auditing more trades soundness for longer hiding. The same ranges survive pooling the six K values **within a code**. If the two encodings compete solely on these ideal objectives, uncoded dominates coded at identical $K,a$. Earlier recovery or nonzero readout noise can change that result. The CSV separates first 95% times and an illustrative independent $10^{-4}$ per-register failure model. No hardware error model is assumed in the frontier.

With $C=\binom Ka$, the adaptive union bound is $\min(1,N/C)$ when each fresh assignment and challenge satisfies the conditional premises given all history. Independent repetitions of a fixed saturator have exact risk $1-(1-1/C)^N$. For $K=8,a=5$ the [repetition table](experiment_023b_repeated.csv) gives

| Attempts | Union upper bound | Independent saturator |
|---:|---:|---:|
| 1 | 0.017857 | 0.017857 |
| 10 | 0.178571 | 0.164884 |
| 100 | 1 | 0.835007 |
| 1,000 | 1 | 0.9999999850 |
| 1,000,000 | 1 | $1-4.60\times10^{-7826}$ approximately |

The separate survival column preserves a tiny complement when the risk rounds to one. Reusing a deposit, admitting unlimited principal identities or reissuing a challenge breaks the intended attempt accounting. This probability is specific to ideal admission.

## 6. Four exception seeds in 015B

The [ensemble replay](experiment_023b_ensemble.csv) regenerates all 260 sweep rows using the historical state preparation, Hamiltonian builder, access and policy fitter. It separately scans the sampled curves for the initial 51% passive upper prefix and the first contiguous window of at least 0.5 with decoding at least 95%. The frozen ratio is the former endpoint divided by the latter onset. A calibrated comparator allows a different local measurement at each time with count decoding. The independent part of this replay covers the window scan and added diagnostics. The original many-body solver and fitting routines are shared.

The 009 profile uses opposite $b01$ rotations, $\eta=1$ and 100,000 preparations. The 015 pad uses $q0123/b03$, $\eta=0.9$ and 1,000. Both use the same 16-Majorana layout, region I (12–15), $\mu=0.08719280810474439$ and the same prepared state pair across dynamics on each seed. Fixed-link matching adjusts only the intraparty term to the centered SYK RMS. The link RMS is 0.123309. The pilot is at 0.575. Held-out windows use the original nonuniform grid through 60. They are sampled estimates.

| Profile / seed | Lock Q / SYK | Frozen onset Q / SYK | Ratio Q / SYK | Width Q / SYK | Peak frozen probability Q / SYK |
|---|---:|---:|---:|---:|---:|
| 009 / 43 | 1.475 / 0.16987 | 36.25 / 1.475 | 0.04069 / 0.11517 | 17.25 / 3.75 | 1.00000 / 1.00000 |
| 009 / 73 | 2.100 / 0.13614 | 36.50 / 1.600 | 0.05753 / 0.08509 | 16.25 / 2.25 | 1.00000 / 0.99990 |
| 015 / 71 | 1.725 / 0.800 | 11.60 / 4.475 | 0.14871 / 0.17877 | 1.50 / 4.125 | 0.99897 / 0.99449 |
| 015 / 101 | 1.350 / 0.575 | 13.35 / 3.975 | 0.10112 / 0.14465 | 3.125 / 12.125 | 1.00000 / 0.99468 |

Q denotes the quadratic endpoint. The [paired decisions](experiment_023b_exception_pairs.csv) independently compare archived and replayed ratios. On both matched profiles Q wins 18 of 20 pairs. Mean Q minus SYK is 0.146308 for 009 and 0.073593 for 015. Median frozen ratios are 0.2896 / 0.1238 and 0.1454 / 0.07464. At native scales the strict exceptions are 67 for 009 and 37 for 015. The native 015 quadratic seed 127 has no qualifying window and remains undefined.

**Profile 009.** The median Q onset is 4.475. Both exceptional Q prefixes are at least as long as the median of 1.35. The slower declared readouts dominate the ratio reversal. Holding the selected measurement and integer rule fixed while removing its activation-time restriction gives first qualifying windows at 8.725 and 10.475. The corresponding ratios, 0.1691 and 0.2005, already exceed the SYK values. Full time calibration moves the onsets to 3.975 and 5.85 and ratios to 0.3711 and 0.3590. At those earlier times the signed alignment of the fitted frozen effect with the single-copy state difference is 0.1735 and 0.0390. Its ungated accuracies there are 0.5947 and 0.5156. Both policy timing and the selected effect matter. The ungated diagnostic does not replace the published rule.

**Profile 015.** The exceptions persist with the gate removed and with calibrated local decoding. Q onsets of 11.60 and 13.35 exceed the ensemble median 10.54. SYK prefixes of 0.800 and 0.575 exceed its median 0.3072 and release begins before its median 4.788. Q hides longer in both pairs, but its delay factor to release exceeds its prefix factor. The pilot SYK accessible weights $5.08\times10^{-10}$ and $2.28\times10^{-9}$ are below the median $2.21\times10^{-8}$. They are consistent with weaker early signal. The individual peaks show no systematic SYK peak advantage.

**Spectral and operator checks.** [Ensemble summaries](experiment_023b_ensemble_summary.csv) supply counts, ranges, means and medians. The full table records the ground gap, first distinct gap, minimum spacing among populated energies (mean input eigenvector weight above $10^{-10}$, gaps above $10^{-10}$), bandwidth and mean return probability maximized over sampled times from 5 onward. That return is a recurrence diagnostic for these pure prepared states. It is not a recurrence period. The pilot spectral coherence is the norm of the accessible moment sum divided by the sum of frequency-resolved norms. The accessible state weight normalizes the reduced Hilbert–Schmidt difference by environment size and global difference. Touching weight counts any overlap with Bob. Inside weight requires the full nonidentity operator word to lie in his algebra. The pilot alignment uses the seed-7 effect. At release and calibrated onset the diagnostic uses the per-seed frozen effect.

| Seed | Matched RMS | Ground gap Q / SYK | Pilot degree Q / SYK | Pilot SYK coherence | SYK touch / inside | Maximum return Q / SYK |
|---|---:|---:|---:|---:|---:|---:|
| 43 | 0.44246 | 0.00831 / 0.01300 | 2 / 2.275 | 7.01e−4 | 1.78e−4 / 9.53e−11 | 0.148 / 0.695 |
| 73 | 0.45913 | 0.00509 / 0.00424 | 2 / 2.250 | 1.31e−3 | 1.55e−4 / 4.90e−10 | 0.101 / 0.555 |
| 71 | 0.35405 | 0.02558 / 0.03184 | 3 / 3.090 | 2.95e−5 | 9.38e−5 / 3.48e−11 | 0.069 / 0.083 |
| 101 | 0.46004 | 0.00492 / 0.01977 | 3 / 3.094 | 8.96e−5 | 1.28e−4 / 1.50e−10 | 0.030 / 0.139 |

The degree 3 for the quadratic 015 arm averages a degree-four and a degree-two observable. Across the four exceptions there is no common anomalous ground gap, operator-support threshold, recurrence pattern or independently identified interference mechanism. The decoder intervention supports a specific conclusion for 009. Other feature differences are descriptive. The finite sample does not imply a universal ranking.

![Matched held-out paired ratios](experiment_023b_figures/08_exceptions.png)

## 7. Reproducibility and validation

Run from the repository root with the existing research dependencies. The following commands generated and tested the review.

```bash
OPENBLAS_NUM_THREADS=2 python -B -m experiments.experiment_023b_research_review
OPENBLAS_NUM_THREADS=2 python -B -m unittest discover -q
```

Use `--output-dir PATH` for a separate numerical run. [Entry point](../experiments/experiment_023b_research_review.py) · [Physics](../experiments/experiment_023b_physics.py) · [Channel and numerical corrections](../experiments/experiment_023b_channels.py) · [Scheduler probes](../experiments/experiment_023b_clock.py) · [Ensemble](../experiments/experiment_023b_ensemble.py) · [Plot generator](../experiments/experiment_023b_figures.py) · [New tests](../experiments/test_experiment_023b_research_review.py) · [Input inventory](experiment_023b_inventory.csv)

The driver regenerates 20 CSV tables, metadata and nine figure pairs. The four Markdown reviews are maintained separately. The [metadata](experiment_023b_metadata.json) records the 20 paired seeds, pilot seed 7, clock-fixture seed 23002, disorder generation, source hashes and all residuals. The run used Python 3.11.0, NumPy 2.1.0, SciPy 1.14.0 and Matplotlib 3.11.2 under WSL2, using two OpenBLAS threads. Physical matrices use binary64 and complex128, clocks use up to 90 decimal digits, deadlines use rational comparisons and binomial coefficients use exact integers. The general tolerance is $5\times10^{-10}$ with named tighter checks.

* **Numerical run** completed in 86.16 s with all 53 recorded diagnostics within tolerance. All 5,712 paired replay fields matched the archived comparisons in this environment. This verifies reproducibility, with the shared 015B implementation caveat above.
* **Regression suite** passed all 166 tests in 38.569 s, including 154 historical and 12 new tests. The added checks cover clock boundaries, invalid inputs, many-body norms, distance thresholds, high-precision timing, code properties, correlated channels, discrepancy attribution, audit tradeoffs and exception identities.
* **Scope limits** include a finite empirical disorder ensemble, a modeled trusted clock, an idealized classical service and no calibrated hardware. Test success does not certify a theorem or an implemented cryptographic service. The earlier 023 bug-reproduction harness belongs to its historical checkout.

## Figure index

| Topic | Vector | 300 dpi |
|---|---|---|
| 1. Coupling and transfer | [PDF](experiment_023b_figures/01_normalization.pdf) | [PNG](experiment_023b_figures/01_normalization.png) |
| 2. Passive and active comparisons | [PDF](experiment_023b_figures/02_hiding.pdf) | [PNG](experiment_023b_figures/02_hiding.png) |
| 3. Time grids and clock precision | [PDF](experiment_023b_figures/03_precision.pdf) | [PNG](experiment_023b_figures/03_precision.png) |
| 4. Error versus erasure outcomes | [PDF](experiment_023b_figures/04_error_types.pdf) | [PNG](experiment_023b_figures/04_error_types.png) |
| 5. Reconstructed link draws | [PDF](experiment_023b_figures/05_links.pdf) | [PNG](experiment_023b_figures/05_links.png) |
| 6. Admission and physical resources | [PDF](experiment_023b_figures/06_audits.pdf) | [PNG](experiment_023b_figures/06_audits.png) |
| 7. Repeated attempts | [PDF](experiment_023b_figures/07_repeated.pdf) | [PNG](experiment_023b_figures/07_repeated.png) |
| 8. Exception seeds | [PDF](experiment_023b_figures/08_exceptions.pdf) | [PNG](experiment_023b_figures/08_exceptions.png) |
| 9. Security assumptions and unresolved work | [PDF](experiment_023b_figures/09_scope.pdf) | [PNG](experiment_023b_figures/09_scope.png) |

The [formal scope review](experiment_023b_security_scope.md) distinguishes this architecture from computational puzzles and timed commitments with publicly verifiable recovery. Trusted custody, selective opening, practical validation and availability remain external requirements. The review supports taking the remaining scientific question to a separate design review. It does not authorize an automatic 024 run.
