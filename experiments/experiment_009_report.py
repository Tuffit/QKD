"""Scientific report for the engineered release experiment."""

from collections import defaultdict

from experiments.experiment_009_inference import COPIES


REGIONS={'I':'restricted right','II':'full right','III':'paired left-right'}


def description(row):
    return f"{row['config']} / {row['recipe'].replace('_',' ')} / {REGIONS[row['access']]}"


def fmt(value,digits=5):
    return f'{value:.{digits}g}' if value is not None else '—'


def report(output,metadata,data):
    s=metadata['selected_schedules']
    results=metadata['all_milestones']
    qualified=[r for r in s if r['final_fixed_scores']['joint']]
    strongest=max(qualified or s,key=lambda r:r['R_lock'])
    name=strongest['candidate']
    ratio=strongest['R_lock']/results['stronger_baseline_R_lock']
    spec=next(r for r in data['spectral'] if r['candidate']==name)
    spectrum_curve=spec['curve']
    approx_error=max(abs(r['direct']-r['top12']) for r in spectrum_curve)
    significant=[r for r in spec['coefficients'] if r['power_fraction']>.01]
    sizes=len(metadata['training_seeds']),len(metadata['held_out_seeds'])
    first=[r for r in data['commutators'] if r['config']=='B']
    orders={(r['profile'],r['access']):r['first_resolved_order'] for r in data['commutators']}
    order_compare=defaultdict(dict)
    for r in data['temporal_lock']:
        if (r['stage']=='screen' and r['feasible'] and r['epsilon']==.01 and r['delta']==.05
            and r['minimum_duration']==.5 and r['minimum_relative_duration']==0.):
            degree=orders.get((r['profile'],r['access']))
            if degree:
                order_compare[r['copies']][degree]=max(order_compare[r['copies']].get(degree,0.),r['R_lock'])
    higher=[r for r in first if r['first_resolved_order'] is not None and r['first_resolved_order']>r['structure_protected_order']]
    special=[r for r in first if r['recipe'].startswith(('tangent','commuting')) and r['access']=='I']
    early=[r for r in data['active_attacks'] if r['candidate']==name]
    max_attack=max(early,key=lambda r:r['P_guess'])
    passive=max(r['P_guess'] for r in early if r['policy']=='passive')
    comb=[r for r in data['physical_controls'] if r['candidate']=='reduced_two_slot_exchange']
    speed=next(r for r in data['physical_controls'] if r['candidate']==name and r['model']=='uniform_H_rescaling' and r['scale']==1.)
    qet=[r for r in data['qet_comparison'] if r['candidate']==name and r['access']=='III']
    qet_groups={m:[r for r in qet if r['method']==m] for m in {r['method'] for r in qet}}
    rotations=qet_groups['energy_fixed_rotation']
    work=max(min(r['W0'],r['W1']) for r in rotations)
    gains=max(x['P_guess']-y['P_guess'] for x,y in zip(rotations,qet_groups['energy_zero_rotation']))
    zero_min=min(r['P_guess'] for r in qet_groups['energy_zero_rotation'])
    rotation_min=min(r['P_guess'] for r in rotations)
    min_work=min(min(r['W0'],r['W1']) for r in rotations)
    controls=[r for r in data['matched_models'] if r['candidate']==name]
    perturbations=[r for r in data['heldout'] if r['candidate']==name and r['mode']=='frozen' and r['perturbation']!='none']
    baseline_rows=[r for r in data['baseline_reproduction'] if 'copies' in r]
    peak=next(r for r in data['baseline_reproduction'] if r['baseline']=='008_single_copy_peak')
    a,b,c=(results[k] for k in ('A','B','C'))
    recommendation=('Continue toward a robust physical time-release protocol' if c else
                    'Reframe the project as Hamiltonian-mediated quantum information release')
    lines=[
        '# Experiment 009 — Robust engineering of autonomous temporal release',
        '',
        f'**Recommendation. {recommendation}.** The experiment treats the prepared bit as an unknown quantum input. Alice sends no secret-dependent information after preparation. All ratios and clocks in the report use the dimensionless time Jt/ℏ.',
        '',
        '## Reference reproduction and methods',
        '',
        f'The strongest archived single-copy case is reproduced at guessing probability {peak["computed_peak_guess"]:.8f}, time {peak["computed_peak_time"]:.6g}. Both Experiment 008 schedules are reproduced using their archived full grids, physical access, decoder hypotheses and independent-copy budget. Across the three checked trajectories, the maximum trace-distance residual is {metadata["validation"]["experiment_008_curve"]:.3g}.',
        '',
        '| Archived schedule | Preparations | T lock | T unlock | T end | R lock |',
        '|---|---:|---:|---:|---:|---:|',
    ]
    for row in baseline_rows:
        lines.append(f"| {row['encoding'].replace('_',' ')} / {REGIONS[row['access']]} | {row['copies']} | {row['T_lock']:.6g} | {row['T_unlock']:.6g} | {row['T_end']:.6g} | {row['R_lock']:.6g} |")
    lines.extend([
        '',
        'A candidate uses a parity-even encoding on Alice’s modes and a fixed accessible even algebra on Bob’s modes. Every preparation has the same unknown bit. Alice can publish a measurement label at preparation in the archived outcome-assisted reference. The full classical-quantum accessible state is used for that reference. General opposite rotations use an operator-norm-one generator and direct exponential propagation. The solver checks the involution separately.',
        '',
        f'The limited catalog contains {metadata["optimization"]["coarse_catalog_size"]} operator and Hamiltonian profiles. The sweep uses 8 and 10 Majoranas per side, the declared repository η and μ values, and preparation budgets {", ".join(f"{k:,}" for k in COPIES)}. It checks absolute window lengths of 0.1, 0.5 and 1 and relative minimum lengths of 0%, 5% and 20% in the coarse reference sweep. The practical shortlist uses 0.5 as the minimum sampled window. Clock refinement and binary-effect calibration precede the freeze. The pooled and reference-only policies were scored across {sizes[0]} training seeds before any of the {sizes[1]} evaluation seeds were used.',
        '',
        '## 1. Can structure or symmetry suppress early leakage?',
        '',
        'Locality gives exact hiding at preparation for the no-transcript encodings. In the restricted-right geometry the first commutator is also identical for the two encodings. For any even restricted-right observable, its commutator with H acts on right modes and on the paired left Majoranas in Bob’s partition. An even Alice-local encoding commutes with this first derivative observable. This structural argument applies independently of disorder and the encoding angle. The leading mixed commutators can then involve the left SYK terms and the coupling.',
        '',
        'The symmetry-constrained generator search used same-degree even words and minimized the small-angle response on seed 7. Theta parity was checked explicitly. A cancellation found by the numerical SVD or a small fourth-order coefficient is reported as a resolved numerical observation. The only protected minimum orders claimed here follow from support and commutation.',
        '',
        '| B generator on restricted right | First resolved order | Leading coefficient of D |',
        '|---|---:|---:|',
    ])
    for row in special:
        lines.append(f"| {row['recipe'].replace('_',' ')} | {fmt(row['first_resolved_order'])} | {fmt(row['leading_Taylor_D'])} |")
    lines.extend([
        '',
        '## 2. Does higher-order onset improve the lock at fixed cost?',
        '',
        f'Across the B reference screening rows, {len(higher)} had a first resolved order later than the structure-protected minimum. The fixed-budget comparison below uses the best time-calibrated ratio observed for each resolved order. The values therefore screen profiles and access effects jointly.',
        '',
        '| Independent preparations | Best first-order R | Best second-order R | Best order ≥3 R |',
        '|---:|---:|---:|---:|',
    ])
    for k in COPIES:
        values=order_compare[k]
        late=max((v for j,v in values.items() if j>=3),default=None)
        lines.append(f"| {k:,} | {fmt(values.get(1))} | {fmt(values.get(2))} | {fmt(late)} |")
    lines.extend([
        '',
        'A small early coefficient extends the hidden prefix only if it survives at the actual finite angle and preparation budget. Recoverable signal, the time to first sustained decode, and the ability to freeze a measurement all enter the final ratio.',
        '',
        '## 3. What spectral mechanism produces the release?',
        '',
        f'The selected observable for {name} has {spec["frequency_count_above_1e_8"]:,} positive grouped frequencies above the amplitude floor. The 12 strongest carry {spec["top12_power_fraction"]:.1%} of its squared grouped amplitude, with {len(significant)} contributing more than 1% each. The maximum error of the 12-frequency approximation on the reported trajectory is {approx_error:.5g}. The exact reconstruction uses sums of Δρᵢⱼ Oⱼᵢ exp[−i(Eᵢ−Eⱼ)t]. The same terms enter the onset through their frequency moments, where the first accessible coefficients cancel or vanish according to the commutator calculation.',
        '',
        f'The ground gap is {spec["gap"]:.6g} and its reciprocal is {fmt(1/spec["gap"] if spec["gap"] else None)}. The observed decoding start is {strongest["T_unlock"]:.6g}. The resolvable amplitudes and their phases govern this observable. A gap alone supplies no general release time. The late interval and subsequent losses are compatible with interference of discrete finite-system frequencies. The spectral result explains the chosen observable and does not uniquely decompose the nonlinear trace norm.',
        '',
        '## 4–5. How much did the ratio improve and can the decoder be fixed?',
        '',
        f'The stronger archived ratio is {results["stronger_baseline_R_lock"]:.6g}. The strongest selected nominal ratio is {strongest["R_lock"]:.6g}, a **{ratio:.3g}×** comparison to that baseline. The continuous passive certificate uses a separate, generally smaller ratio. The suffix of the table reports worst equal-prior accuracy for the three decoder calibrations on the same prescribed window.',
        '',
        '| Candidate | Configuration / encoding / access | M | T lock sampled | T lock certified | T unlock | T end | R sampled | R certified |',
        '|---|---|---:|---:|---:|---:|---:|---:|---:|',
    ])
    for row in s:
        lines.append(f"| {row['candidate']} | {description(row)} | {row['copies']:,} | {row['T_lock']:.6g} | {row['T_lock_certified']:.6g} | {row['T_unlock']:.6g} | {row['T_end']:.6g} | {row['R_lock']:.5g} | {row['R_lock_certified']:.5g} |")
    lines.extend([
        '',
        '| Candidate | Decoder | Passive early upper bound | Worst late equal-prior success | Worst bit 0 | Worst bit 1 |',
        '|---|---|---:|---:|---:|---:|',
    ])
    for row in data['decoder_performance']:
        lines.append(f"| {row['candidate']} | {row['decoder'].replace('_',' ')} | {row['early_guess_upper']:.6g} | {row['late_minimum']:.6g} | {row['late_worst_bit0']:.6g} | {row['late_worst_bit1']:.6g} |")
    lines.extend([
        '',
        'The fixed decoder is one parity-even binary effect per public label and a frozen integer decision rule for the count across independent copies. The interval optimizer compared a finite family of effects built from calibration snapshots, pooled training differences and a reweighting of poorly decoded samples. The reported performance applies to these realizable effects. A time-specific Helstrom effect uses a separate measurement at each clock reading. Thresholds use equal-prior success and the table provides conditional errors for transparency.',
        '',
        'The continuous hiding certificate bounds each interval from its nearest endpoint using order-four local Taylor terms, the full fifth-commutator integral remainder, and the global first-derivative Lipschitz bound. It propagates the valid single-copy bound as min(1, M D). A separate bound propagates a lower fidelity limit from the square-root Sylvester identity, the reduced-state eigenvalue floors, and the Frobenius norm of the accessible difference. The certificate takes the smaller valid upper bound. Its scope is passive observation. Late window minima are sampled.',
        'For interval radius r the Taylor remainder is at most r⁵ ‖ad_H⁵(Δρ)‖₁/240 in trace distance. For the fidelity route, λ₀ and λ₁ are lower bounds on the two reduced minimal eigenvalues over the interval. If at least one floor is positive, the Frobenius norm of the difference of square roots is bounded by ‖ρ₀−ρ₁‖₂/(√λ₀+√λ₁). Half its square bounds 1−√F from above. Tensoring the fidelity and applying the trace-distance bound gives the certified M-copy guessing limit used in the CSV.',
        '',
        '## 6. Did the schedule transfer to independent disorder?',
        '',
        '| Candidate | Evaluation mode | Hiding fraction | Decoding fraction | Joint fraction | Joint 95% interval | Median R | IQR | Worst qualifying R |',
        '|---|---|---:|---:|---:|---|---:|---|---:|',
    ])
    for r in data['robustness_summary']:
        if r['perturbation']!='none':
            continue
        lo,hi=r['joint_95_CI']
        iqr='—' if r['R_lock_IQR'] is None else '–'.join(fmt(x) for x in r['R_lock_IQR'])
        lines.append(f"| {r['candidate']} | {r['mode'].replace('_',' ')} | {r['hiding_fraction']:.0%} | {r['decoding_fraction']:.0%} | {r['joint_fraction']:.0%} | {lo:.1%}–{hi:.1%} | {fmt(r['R_lock_median'])} | {iqr} | {fmt(r['R_lock_minimum'])} |")
    failed=', '.join(r['perturbation'].replace('_',' ') for r in perturbations if not r['joint'])
    lines.extend([
        '',
        f'Frozen transfer fixes the encoding, access, budget, dates, effect, and count rule. Public readout calibration can refit the effect and count using both known model hypotheses at the frozen schedule. Model rescheduling also searches a new clock window and needs the Hamiltonian and encoding hypotheses before the secret is prepared. This calibration presumes the device can prepare known calibration inputs or calculate them from characterized parameters. For {name}, perturbations breaking at least one frozen target were {failed or "none among the tested perturbations"}.',
        '',
        '## 7. Can active measurements bypass the hiding period?',
        '',
        f'At the tested early cutoffs for {name}, the largest passive achievable success was {passive:.6g}. The largest success among the explicit policies was {max_attack["P_guess"]:.6g} from {max_attack["policy"].replace("_"," ")} at time {max_attack["T"]:.6g}, using the same budget. The policy family includes two probes, three adaptive probes, a coherent flag stored to final readout, fixed pulses and a local control Hamiltonian with operator norm at most μ/2 and one sign switch.',
        f'The largest tested active success within the same candidate’s certified passive prefix was {fmt(strongest["early_attack_certified_prefix_P_max"],6)}. The continuous certificate and this finite-family lower bound answer separate questions.',
        '',
        f'The reduced two-slot exchange process uses an explicit qubit process Choi operator. At time {comb[2]["laboratory_Jt"]:.6g}, the achievable tester succeeds with probability {comb[2]["achievable_P_lower"]:.6g} and a positive semidefinite dual certificate gives upper bound {comb[2]["strategy_P_upper"]:.6g}. The dual covers arbitrary intermediate memory in that reduced model. The full SYK results give achievable lower bounds for the tested policies. [Gutoski, On a measure of distance for quantum strategies](https://arxiv.org/abs/1008.4636)',
        '',
        '## 8. Does interacting SYK outperform simpler controls?',
        '',
        '| Evolution Hamiltonian | First accessible order | Peak time-calibrated success | Fixed R | Passive-certified R | Clock perturbations passed |',
        '|---|---:|---:|---:|---:|---:|',
    ])
    for row in controls:
        lines.append(f"| {row['model'].replace('_',' ')} | {fmt(row['leading_order'])} | {row['time_calibrated_peak']:.6g} | {fmt(row['R_lock'])} | {fmt(row['R_certified'])} | {fmt(row.get('passes_of_two_clock_perturbations'))} |")
    simpler=max((r for r in controls if r['model']!='interacting_SYK' and r['R_lock'] is not None),key=lambda r:r['R_lock'],default=None)
    interacting=next(r for r in controls if r['model']=='interacting_SYK')
    verdict=(f"The strongest simpler control is {simpler['model'].replace('_',' ')} at R = {simpler['R_lock']:.5g}, versus {fmt(interacting['R_lock'])} for interacting SYK." if simpler else
             'No simpler control in this small set produced a qualifying fixed window at the matched budget.')
    lines.extend([
        '',
        f'The controls use the same encoded input states, Hilbert-space dimensions, access, nominal elementary coupling scale, copy count, and decoder resources. The post-preparation spectral bandwidth and the input energy with respect to the substituted Hamiltonian differ and are tabulated. {verdict} The comparison supports a statement about the tested topologies and resource matching.',
        '',
        '## 9. Do QET-compatible operations help?',
        '',
        f'In the paired-access comparison for the same state and clock, the largest fixed-rotation improvement over zero rotation under energy readout was {gains:.6g} in guessing probability. The window minimum was {zero_min:.6g} with zero rotation and {rotation_min:.6g} with the fixed rotation. Across that window the best minimum work over the two encoded bits was {work:.6g} J, and the worst was {min_work:.6g} J. The readout table includes covariance weights where pair observables exist, the fixed-effect baseline, outcome alphabet sizes, preparation counts and both work channels.',
        '',
        'The rotation is common to both hypotheses and preserves optimal accessible trace distance. Passive readout already realizes the release. Positive work from a fixed local operation is ordinary local work extraction in this setup. The secret-dependent Alice feedback used in the original QET experiment is absent.',
        '',
        '## 10–12. What trust does physical waiting require, and what is still missing?',
        '',
        'The model requires trusted preparation, enforced access, a calibrated coupling and an upper bound on the energy scale and control resources of the actual encoded system. With full-scale control, multiplying H by λ compresses every release time by λ. Full joint access exposes the globally distinguishable states at preparation. Public knowledge of H and the two hypotheses gives a simulator no actual encoded input. The norm-based speed bounds follow from the prepared difference derivative and bounded control commutators. Their product-state extension uses a necessary single-copy trace-distance threshold. They constrain this physical model and supply no computational sequentiality bound.',
        f'For {name} the passive and bounded-active speed limits are respectively {fmt(speed["passive_speed_limit_Jt"])} and {fmt(speed["bounded_active_speed_limit_Jt"])} at the working budget, compared with its observed decoding start at {strongest["T_unlock"]:.6g}. Neither speed estimate is tight enough to establish the observed waiting time.',
        '',
        f'Milestone A (fivefold ratio, with the early and late targets) is **{"met" if a else "unmet"}** for the tested nominal fixed schedules. Milestone B (ratio at least 0.1 with a 0.5 window and no more than 1,000 preparations) is **{"met" if b else "unmet"}**. Milestone C (ratio at least 0.5 and at least 80% frozen held-out joint success) is **{"met" if c else "unmet"}**. The metadata reports separately the certified passive and finite-attack findings for each schedule. These results guide physical-release engineering. A computational time-lock puzzle would additionally require a puzzle encoding and a security argument that bounds the resources of a solver who actually receives the puzzle instance.',
        '',
        '## Reproduction',
        '',
        'Run `python -m experiments.experiment_009_robust_temporal_release` from the repository root. Run `python -m unittest discover -v` for regression and algebra checks. The CSVs contain the actual frozen effects, counts, resource assumptions, coefficient tables, continuous envelopes, and per-seed results. The JSON records the parameters, run time, search budgets, and tolerances.',
    ])
    (output/'experiment_009_report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
