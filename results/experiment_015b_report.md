# Experiment 015B — Controlled interaction sweep and robustness

The exact Experiment 009 replay gives a sampled lock ratio of **0.419355** for quadratic dynamics and **0.215677** for SYK. Reusing the original passive certificate gives ratios **0.405376** and **0.206091**. The two models hid for 3.575 and 0.290625 respectively, with frozen release starting at 8.525 and 1.3475. The original quadratic advantage came from the longer hiding interval relative to its delayed release.

## Reproduction and controls

The archive replay uses profile_1, the opposite b01 rotations at ±π/4 on the same seed-7 SYK ground state, η=1, μ=0.08719280810474439, exactly 100,000 copies, and region I on Majoranas (12,13,14,15). It runs the original model comparison, the original merged time grid, time-calibrated accessible Helstrom votes and the frozen finite minimax calibration and integer likelihood threshold from Experiment 009. The separate Experiment 015 anchor reproduces the archived two-rail decoder minima as a check. The new 015 sweep uses its 16-Majorana pad and matched-support q0123/b03 encoding at η=0.9 with 1,000 copies. Its pad-only sweep uses the same readout convention as the new 009 sweep. The linked two-rail anchor and pad-only lock ratios answer different questions.

At strength $g$, set $H(g)=H_{\rm link}+s_g[(1-g)H_{2,\rm intra}+gH_{4,\rm intra}]$. At original scale $s_g=1$. For fixed-link RMS matching scale only the intra-side term to the same centered RMS as the pure quartic intra-side term on that seed. The link has zero Hilbert-Schmidt overlap with the centered intra-side terms, so the complete Hamiltonian has the same $\sqrt{\operatorname{Tr}[(H-\operatorname{Tr}(H)I/d)^2]/d}$ as that seed’s SYK endpoint. The eight paired inter-side coefficients are identical for every $g$ in both arms. The interpolation replaces local bilinear dynamics with local quartic dynamics. The prepared states are identical at every $g$ and normalization within a seed and encoding.

The third timing control globally multiplies the native Hamiltonian by the ratio of target to native RMS. It rescales the link rates while preserving the link geometry. The same state trajectory and decoder at mapped times have $t_\mathrm{scaled}=t/s$ and exactly the same lock ratio. A physical minimum window width can change under that mapping. The clock-only table flags mapped windows shorter than 0.5 and gives a separate fit on the mapped grid with the common 0.5 dwell. The fixed-link RMS arm changes the dynamics while keeping the original link coefficients and dwell.

The 009 seed-7 sweep retains the full original grid and finite decoder search. The remaining sweeps search the first two eligible time-calibrated windows. Both procedures freeze a physical effect and integer count decision for each curve. The five-strength preliminary grid at seed 7 is followed by g=0, 0.5 and 1 on 20 held-out disorders. A fresh fit on each held-out Hamiltonian asks what timing that model can provide. A separate transferred policy uses the declared seed-7 effect, rule and clocks. Time-calibrated local Helstrom with the classical likelihood count is an achievable benchmark. The curves include exact single-copy Helstrom and selected exact two-copy collective optima, with fidelity bounds for collective readout at full copy budgets.

## Timing and lock ratios

The sampled lock endpoint is the last point in the initial prefix whose collective passive success bound stays at or below 0.51. The release onset begins a sampled interval of at least 0.5 with decoding success of at least 0.95. The lock ratio is the lock endpoint divided by the release onset. A certified prefix ratio uses a continuous passive bound for the numerator and the same sampled release onset.

| Profile | Normalization | Endpoint | Sampled lock | First frozen release | Sampled R | Certified prefix R |
|---|---|---|---:|---:|---:|---:|
| 009 encoding, 100,000 copies | Original scale | Quadratic | 3.575 | 8.525 | 0.419355 | 0.405376 |
| 009 encoding, 100,000 copies | Original scale | SYK | 0.290625 | 1.3475 | 0.215677 | 0.206091 |
| 009 encoding, 100,000 copies | Fixed-link RMS | Quadratic | 1.885 | 6.3 | 0.299206 | 0.289233 |
| 009 encoding, 100,000 copies | Fixed-link RMS | SYK | 0.290625 | 1.3475 | 0.215677 | 0.206091 |
| 015 pad, 1,000 copies | Original scale | Quadratic | 3.4 | 14.15 | 0.240283 | 0.229603 |
| 015 pad, 1,000 copies | Original scale | SYK | 0.575 | 3.85 | 0.149351 | 0.146032 |
| 015 pad, 1,000 copies | Fixed-link RMS | Quadratic | 1.95 | 10.35 | 0.188406 | 0.180032 |
| 015 pad, 1,000 copies | Fixed-link RMS | SYK | 0.575 | 3.85 | 0.149351 | 0.146032 |

- **009 encoding, 100,000 copies.** Quadratic release starts at 8.525 on the native clock and 4.12261 under global RMS rescaling. The fixed-link RMS comparison gives 6.3 for quadratic dynamics and 1.3475 for SYK. Its sampled quadratic lock endpoint moves from 3.575 to 1.885.
- **015 pad, 1,000 copies.** Quadratic release starts at 14.15 on the native clock and 7.16111 under global RMS rescaling. The fixed-link RMS comparison gives 10.35 for quadratic dynamics and 3.85 for SYK. Its sampled quadratic lock endpoint moves from 3.4 to 1.95.

## Paired held-out comparisons

The table reports quadratic minus SYK. Positive values mean a longer hidden prefix, a later release, or a larger ratio, according to the metric. Rows marked fixed_link_change give the change in the paired difference on the same seeds under matching. Bootstrap intervals are paired by disorder seed with 4,000 resamples and summarize this finite ensemble conditional on the relevant outcomes being defined. A missing release window means none qualifying through the sampled 60-unit horizon.

| Profile | Normalization | Metric | Pairs | Endpoint coverage Q / SYK | Mean difference | Paired 95% interval |
|---|---|---|---:|---|---:|---|
| 009_opposite_b01 | native | frozen_R_lock | 20 | 20/20 / 20/20 | 0.122633 | [0.0892843, 0.155522] |
| 009_opposite_b01 | native | frozen_T_lock | 20 | 20/20 / 20/20 | 2.73628 | [2.54532, 2.95224] |
| 009_opposite_b01 | native | frozen_T_unlock | 20 | 20/20 / 20/20 | 12.6412 | [9.4, 16.5204] |
| 009_opposite_b01 | fixed_link_rms | frozen_R_lock | 20 | 20/20 / 20/20 | 0.146308 | [0.107841, 0.178736] |
| 009_opposite_b01 | fixed_link_rms | frozen_T_lock | 20 | 20/20 / 20/20 | 1.20503 | [1.08612, 1.33482] |
| 009_opposite_b01 | fixed_link_rms | frozen_T_unlock | 20 | 20/20 / 20/20 | 6.34 | [3.06875, 11.1189] |
| 009_opposite_b01 | global_clock_only | scalar_T_unlock | 20 | 20/20 / 20/20 | 5.01648 | [3.50752, 6.83573] |
| 009_opposite_b01 | global_clock_only | scalar_refit_T_unlock | 20 | 20/20 / 20/20 | 5.85238 | [4.20024, 7.79519] |
| 009_opposite_b01 | fixed_link_change | frozen_R_lock | 20 | 20/20 / 20/20 | 0.0236744 | [-0.00962791, 0.0589902] |
| 009_opposite_b01 | fixed_link_change | frozen_T_lock | 20 | 20/20 / 20/20 | -1.53125 | [-1.65625, -1.41875] |
| 009_opposite_b01 | fixed_link_change | frozen_T_unlock | 20 | 20/20 / 20/20 | -6.30125 | [-10.1668, -2.3475] |
| 015_matched_support | native | frozen_R_lock | 19 | 19/20 / 20/20 | 0.144028 | [0.107194, 0.180098] |
| 015_matched_support | native | frozen_T_lock | 20 | 20/20 / 20/20 | 2.49983 | [2.23357, 2.77232] |
| 015_matched_support | native | frozen_T_unlock | 19 | 19/20 / 20/20 | 10.5882 | [6.7301, 16.04] |
| 015_matched_support | fixed_link_rms | frozen_R_lock | 20 | 20/20 / 20/20 | 0.0735928 | [0.046555, 0.100736] |
| 015_matched_support | fixed_link_rms | frozen_T_lock | 20 | 20/20 / 20/20 | 1.14983 | [0.995028, 1.30648] |
| 015_matched_support | fixed_link_rms | frozen_T_unlock | 20 | 20/20 / 20/20 | 6.72 | [3.95625, 10.4666] |
| 015_matched_support | global_clock_only | scalar_T_unlock | 19 | 19/20 / 20/20 | 2.16543 | [0.546018, 4.45655] |
| 015_matched_support | global_clock_only | scalar_refit_T_unlock | 19 | 19/20 / 20/20 | 2.17468 | [0.557794, 4.46443] |
| 015_matched_support | fixed_link_change | frozen_R_lock | 19 | 19/20 / 20/20 | -0.0718095 | [-0.1049, -0.0375484] |
| 015_matched_support | fixed_link_change | frozen_T_lock | 20 | 20/20 / 20/20 | -1.35 | [-1.4875, -1.225] |
| 015_matched_support | fixed_link_change | frozen_T_unlock | 19 | 19/20 / 20/20 | -3.725 | [-10.0516, 1.91135] |

Fixed-link RMS matching reduces the estimated mean quadratic release lag in both profiles on the common paired cohort. The mean lock-ratio advantage survives in both profiles and varies across seeds.

- **009 encoding, 100,000 copies.** Matching changes the mean release lag by -6.30125 across 20 comparable seeds. Under matching, the quadratic lock ratio is higher in 18/20 pairs. The mean advantage is 0.146308.
- **015 pad, 1,000 copies.** Matching changes the mean release lag by -3.725 across 19 comparable seeds. The interval for this change includes zero. Under matching, the quadratic lock ratio is higher in 18/20 pairs. The mean advantage is 0.0735928.

The seed-7 schedule transfers as follows, with no refit of its detector, threshold, or clocks. A dash means no declared seed-7 window.

| Profile | Normalization | Quadratic | SYK |
|---|---|---:|---:|
| 009_opposite_b01 | native | 0/20 | 0/20 |
| 009_opposite_b01 | fixed_link_rms | 0/20 | 0/20 |
| 015_matched_support | native | 0/20 | 0/20 |
| 015_matched_support | fixed_link_rms | 0/20 | 0/20 |

## Which diagnostics predict the differences?

| Fixed-link RMS at the common clock 0.575 | Endpoint | Mean degree | Operator weight touching Bob | Weight wholly in Bob | Accessible trace distance |
|---|---|---:|---:|---:|---:|
| 009 encoding, 100,000 copies | Quadratic | 2 | 2.55992e-10 | 2.46242e-27 | 3.04402e-07 |
| 009 encoding, 100,000 copies | SYK | 2.29315 | 0.000181452 | 1.91774e-10 | 0.000472812 |
| 015 pad, 1,000 copies | Quadratic | 3 | 3.48197e-05 | 3.65641e-21 | 1.82786e-05 |
| 015 pad, 1,000 copies | SYK | 3.09556 | 0.000116201 | 3.48791e-11 | 0.000499905 |

At this matched energy and clock, the seed-7 SYK endpoints bring more operator support into contact with Bob and give a larger accessible state signal. The quadratic encoders keep a longer hidden prefix. The seed-7 timing differences are already present with the time-calibrated count benchmark, before freezing a detector. A faster transfer and faster loss of hiding are compatible in this experiment.

For each initial encoder, the exact Majorana expansion gives mean degree, weight outside the original degree, weight touching region I, and weight on words supported entirely in I. A word that touches I can still have Majoranas elsewhere. The accessible state-difference feature is instead $\|\Delta\rho_I\|_2^2/(d_{\rm env}\|\Delta\rho\|_2^2)$, the squared Hilbert-Schmidt fraction of the full density difference in the accessible algebra. At fixed parity this depends on actual encoded preparation moments. [SYK operator size](https://arxiv.org/abs/1802.02633)

The spectral feature is the norm of the time-dependent vector of accessible moment differences divided by the sum of norms of its frequency-resolved vectors. It measures constructive or destructive interference relative to a spectral triangle bound. The numerator comes from the accessible state difference by Parseval. The decoder-alignment feature is the signed contrast of the seed-7 frozen effect divided by one-copy trace distance. It measures how much accessible signal that fixed physical detector uses at the pilot time.

One-feature linear predictors use a fixed 0.575 physical clock before fitting the test-seed decoder. Ratios, lock endpoints, and release onsets are scored by out-of-seed RMSE against a training-mean control. Every row from the test disorder is withheld together. Independent features use the same complete rows, and the duplicate g=1 normalization is dropped. Positive RMSE reduction means lower error than the mean control. Frequency coherence and alignment are related to the state-difference feature, so these rankings are predictive diagnostics and do not identify independent causal contributions.

| Profile | Target | Best feature | RMSE reduction | Rows / eligible |
|---|---|---|---:|---:|
| 009_opposite_b01 | frozen_R_lock | Operator weight wholly in Bob | 0.308946 | 99/100 |
| 009_opposite_b01 | frozen_T_lock | Accessible state-difference weight | 0.742096 | 100/100 |
| 009_opposite_b01 | frozen_T_unlock | Accessible state-difference weight | 0.247035 | 99/100 |
| 009_opposite_b01 | optimal_local_then_count_T_unlock | Accessible state-difference weight | 0.69201 | 100/100 |
| 015_matched_support | frozen_R_lock | Spectral interference | 0.381463 | 99/100 |
| 015_matched_support | frozen_T_lock | Accessible state-difference weight | 0.726674 | 100/100 |
| 015_matched_support | frozen_T_unlock | Accessible state-difference weight | 0.173631 | 99/100 |
| 015_matched_support | optimal_local_then_count_T_unlock | Accessible state-difference weight | 0.186107 | 99/100 |

Quadratic evolution preserves Majorana degree and can transfer support into region I. Timed decoding depends on the accessible state difference and the direction of the chosen effect. Growth and propagation statistics alone do not give a security guarantee. Comparing time-calibrated and frozen columns isolates changes in this detector family’s alignment at the measured clock. Changes in the passive column and in the calibrated release clock are dynamical changes before freezing.

Accessible state-difference weight is the leading single-feature predictor of both clocks in both encodings. Mean degree and energy scale give weaker predictions of the frozen release onset. The seed-7 alignment feature gives errors slightly above the mean baseline for frozen release and lock ratio in both encodings. The seed-7 schedules also fail to transfer at the declared clocks. This limits the held-out timing result to policies calibrated on each realization.

The continuous passive certificates cover the seed-7 prefixes only. Their Taylor and fidelity bounds include points between sampled times for optimal collective passive access on honest IID inputs. They do not certify continuous late correctness. Held-out clock and ratio statistics use sampled bounds, and the bootstrap uncertainty is distinct from these deterministic passive certificates. No computational time-lock security or security against active physical access follows from this experiment.

[Numerical metadata](experiment_015b_metadata.json) · [Seed-level results](experiment_015b_sweep.csv) · [Paired statistics](experiment_015b_heldout_pairs.csv) · [Predictor scores](experiment_015b_prediction.csv)

[Interaction sweep](experiment_015b_interaction.png) · [Operator growth and accessible signal](experiment_015b_growth_vs_access.png) · [Timing comparison](experiment_015b_energy_timing.png) · [Held-out comparison](experiment_015b_heldout.png)

Run `python -m experiments.experiment_015b_interaction_sweep` to regenerate the numerical tables and figures. Run `python -m unittest discover -q` for the regressions.
