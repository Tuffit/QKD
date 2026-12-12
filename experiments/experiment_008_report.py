"""Generate the scientific interpretation from the numerical run."""

from collections import defaultdict

import numpy as np

from experiments.experiment_008_windows import amplification, independent_guess


REGION={'I':'restricted right','II':'full right','III':'paired left-right'}


def fixed_interval_budget(candidate,dynamics):
    if not candidate['qualifies']:
        return None
    lock,begin,end=(candidate[k] for k in ('T_lock','T_unlock','T_end'))
    rows=sorted((r for r in dynamics if all(r[k]==candidate[k] for k in ('config','encoding','access'))),key=lambda r:r['Jt'])
    times=np.array([r['Jt'] for r in rows])
    late=(times>=begin)&(times<=end)
    early=times<=lock
    names=(('D','D'),('F','F_squared'),('p0','P_plus_given_bit0'),('p1','P_plus_given_bit1'),('fidelity_root_gap','fidelity_root_gap'))
    signal={short:np.array([r[long] for r in rows]) for short,long in names}
    lower,upper=0,candidate['copies']
    while upper-lower>1:
        mid=(lower+upper)//2
        probability=independent_guess(signal['p0'][late],signal['p1'][late],mid)
        if np.min(probability)>=1-candidate['delta']-1e-12:
            upper=mid
        else:
            lower=mid
    bounds=amplification(signal,upper)
    return {'minimum_copies_for_fixed_sampled_interval':upper,
            'minimum_late_guess':float(bounds['independent_P_guess'][late].min()),
            'early_guess_upper_at_same_budget':float(bounds['snapshot_P_guess_upper'][early].max())}


def report(output,data,metadata):
    dynamics=data['dynamics']
    hidden=[r for r in dynamics if r['family']!='IV']
    strongest=max(hidden,key=lambda r:r['D'])
    strongest_B=max((r for r in hidden if r['config']=='B'),key=lambda r:r['D'])
    maxima=[]
    for label in ('I','II','III','IV'):
        group=[r for r in dynamics if r['family']==label]
        initial={(r['config'],r['encoding'],r['access']):r['D'] for r in group if r['Jt']==0}
        gain=lambda r:r['D']-initial[r['config'],r['encoding'],r['access']]
        datum=max(group,key=gain)
        maxima.append({key:datum[key] for key in ('family','config','encoding','access','Jt','D','P_guess')}|
                      {'initial_D':initial[datum['config'],datum['encoding'],datum['access']],'gain':float(gain(datum))})
    candidates=metadata['candidates']
    refined=[fixed_interval_budget(r,dynamics) for r in candidates]
    operating=[r for r in data['unlocking_windows'] if r['qualifies']]
    counts={f'{epsilon:g}/{delta:g}':sum(r['epsilon']==epsilon and r['delta']==delta for r in operating)
            for epsilon in (.001,.01,.05) for delta in (.01,.05,.1)}
    classification=('Approximate autonomous information release under restricted access' if operating else
                    'No useful autonomous information-release mechanism found')
    attacks=[r for r in data['early_access_attacks'] if r.get('evaluation_phase','early')=='early']
    late_comparison=[r for r in data['early_access_attacks'] if r.get('at_selected_late_budget')]
    groups=defaultdict(dict)
    for r in attacks:
        groups[r['encoding'],r['access'],r['early_cutoff_Jt'],r['copies']][r['attack']]=r
    gains=[{**r,'passive_P_guess':family['passive']['P_guess'],'gain':r['P_guess']-family['passive']['P_guess']}
           for family in groups.values() for r in family.values() if r['attack']!='passive']
    largest_attack=max(gains,key=lambda r:r['gain'])
    single_attack=max((r for r in gains if r['copies']==1),key=lambda r:r['gain'])
    lock_attacks=[max((r for r in attacks if all(r[k]==candidate[k] for k in ('encoding','access','copies')) and
                      r['early_cutoff_Jt']==candidate['T_lock']),key=lambda r:r['P_guess'],default=None) for candidate in candidates]
    robustness={}
    for i,_ in enumerate(candidates):
        for mode in ('frozen','recalibrated','time_calibrated_Helstrom'):
            selected=[r for r in data['robustness'] if r['candidate']==i and r['mode']==mode and r['setting']=='heldout_disorder']
            if selected:
                late=[r['minimum_late_guess'] for r in selected]
                early=[r['early_guess_upper'] for r in selected]
                robustness[f'{i}/{mode}']={'passes':sum(r['passes'] for r in selected),'count':len(selected),
                                          'late_median':float(np.median(late)),'late_minimum':float(min(late)),
                                          'late_IQR':np.quantile(late,[.25,.75]).tolist(),
                                          'largest_early_guess_upper':float(max(early))}
    reference=[r for r in data['decoders'] if r['config']=='B' and r['encoding']=='II_unitary' and r['access']=='III']
    control_gain=max(reference,key=lambda r:r['energy_fixed_rotation']-r['energy'])
    work=max(min(r['fixed_rotation_total_work0'],r['fixed_rotation_total_work1']) for r in dynamics
             if r['config']=='B' and r['encoding']=='II_unitary' and r['access']=='III')
    control_D=max(r['P_guess']-.5 for r in data['hamiltonian_controls'] if r['model']=='decoupled_after_preparation'
                  and r['access']=='II' and r['encoding']== 'II_unitary')
    m_in=max(r['D'] for r in dynamics if r['config']=='B' and r['encoding']=='IV_public_outcome' and r['Jt']==0)
    late_best=max(late_comparison,key=lambda r:r['P_guess'],default=None)
    lines=[
        '# Experiment 008 — Autonomous time-dependent information release',
        '',
        f'**Classification. {classification}.** The positive findings concern a fixed-access passive decoder and a finite grid. The trusted controls and explicit early interventions examined here bound the interpretation.',
        '',
        '## Protocol and model',
        '',
        'Alice operates the trusted preparation apparatus. It prepares the ground state of the disclosed coupled Hamiltonian and applies a local parity-even encoding for a uniformly random bit. The apparatus then hands Bob access only to the designated algebra. The fixed Hamiltonian evolves the encoded system. In the trusted model a physical controller sets the energy scale and the run schedule, and Bob chooses when to measure within his access. The basis, settings, model parameters, alphabet, and decoder are public. Encoding IV also sends its outcome at preparation. Every decoder uses the same rule for both hypotheses and receives zero post-preparation messages. Each copy is independently prepared with the same bit.',
        '',
        'Access I contains the right partition only. Access II contains all right Majoranas. Access III contains the paired left and right Majoranas from Bob’s partition. The paired readout presumes physical access to both partners. All measurement calculations use the accessible even Majorana algebra and its parity sectors. The test grid spans dimensionless time 0 to 100, with extra samples around threshold crossings. Charged work is the change in total Hamiltonian expectation produced by the fixed Bob operation.',
        '',
        'For each preparation the decoder compares the two model-predicted accessible densities. Helstrom discrimination and the squared-fidelity product bounds follow standard state-discrimination theory. The matched-support baseline changes one or both available monomials using a recorded seed. Configuration A has a single local quartic monomial, so its control retains that monomial and changes the bilinear. [Watrous, The Theory of Quantum Information](https://johnwatrous.com/wp-content/uploads/TQI.pdf#page=132) · [Maldacena and Qi, Eternal Traversable Wormhole](https://arxiv.org/abs/1804.00491)',
        '',
        '## 1. Which encoding changes distinguishability the most?',
        '',
        f'The strongest initially hidden single-copy state in the reference grid is **{strongest["encoding"]}** in {strongest["config"]}, with {REGION[strongest["access"]]} access. Its peak is D = {strongest["D"]:.6g} and guessing probability {strongest["P_guess"]:.6g} at time {strongest["Jt"]:.6g}. B peaks at D = {strongest_B["D"]:.6g} using {strongest_B["encoding"]} and {REGION[strongest_B["access"]]}.',
        '',
        '| Encoding family | Config | Access | Initial D | Peak D at largest change | Gain |',
        '|---|---|---|---:|---:|---:|',
    ]
    for row in maxima:
        lines.append(f"| {row['family']} | {row['config']} | {REGION[row['access']]} | {row['initial_D']:.4g} | {row['D']:.4g} | {row['gain']:.4g} |")
    lines.extend([
        '',
        f'For IV, B’s largest initial classical-quantum distance is {m_in:.6g}. This leakage is visible when the decoder includes the preparation transcript. The squared pure-state overlap for III is cos²(2φ) + ⟨A⟩² sin²(2φ). The opposite rotations therefore become orthogonal at π/4 only for zero ground expectation. The preparation table records each overlap and both physical and transcript-augmented global distances.',
        '',
        '## 2–4. Approximate transition, preparation budget, and early hiding',
        '',
        f'{len(operating):,} sampled profiles meet a tested target with a positive hidden prefix and a contiguous decoding interval formed from at least two samples. The criteria use the passive snapshot upper bound through the entire sampled prefix and the achievable independent-measurement success throughout the release window at the same budget. For the selected B schedules the target is 1% early guessing advantage and 95% late success.',
        '',
    ])
    for i,(r,budget,attack) in enumerate(zip(candidates,refined,lock_attacks),start=1):
        if not r['qualifies']:
            lines.append(f"{i}. The fallback B profile has no qualifying reference window at its checked budget of {r['copies']:,} preparations.")
            continue
        lines.append(f"{i}. **{r['encoding'].replace('_',' ')} with {REGION[r['access']]} access.** At {r['copies']:,} preparations the sampled lock ends at {r['T_lock']:.6g}. Decoding runs from {r['T_unlock']:.6g} through {r['T_end']:.6g}, a duration of {r['delta_unlock']:.6g} after a transition of {r['delta_transition']:.6g}. The early upper bound on guessing probability is {r['early_max_P_guess_upper']:.6g} and the late minimum is {r['minimum_late_P_guess']:.6g}. The fixed interval requires at least {budget['minimum_copies_for_fixed_sampled_interval']:,} preparations for the chosen independent decoder, with an early upper bound of {budget['early_guess_upper_at_same_budget']:.6g} at that same count.")
        if r['late_to_early_advantage_ratio']:
            lines.append(f"   The late-to-early guessing-advantage ratio is at least {r['late_to_early_advantage_ratio']:.6g}.")
        if r['later_loss']:
            lines.append(f"   The threshold is later lost. The sampled trajectory has {r['contiguous_late_windows']} decoding window(s).")
        else:
            lines.append('   The first decoding window extends through the final sample.')
        if attack:
            lines.append(f"   The strongest tested local policy at the selected lock and budget achieves guessing probability {attack['P_guess']:.6g}.")
    scaling_B=[r for r in data['short_time'] if r['config']=='B' and r['encoding']=='II_unitary']
    order_label={0:'nonzero at preparation',1:'linear',2:'quadratic',3:'cubic',4:'quartic',None:'unresolved through fourth order'}
    order=', '.join(f"{REGION[r['access']]} {order_label[r['leading_order']]}" for r in scaling_B)
    lines.extend([
        '',
        'Analyticity constrains the sharpness of the release. Each matrix entry of the restricted state difference is a finite sum of analytic phase factors. Vanishing throughout an open interval forces that difference to vanish at all times under the same Hamiltonian and access. The direct commutator expansion in the short-time table resolves the first nonzero accessible order, including mixed left-SYK and coupling terms. The quoted nonzero windows are sampled claims and time uncertainty is tested separately.',
        '',
        f"For B’s deterministic encoding, the onset is {order}. The restricted-right quadratic coefficient is {scaling_B[0]['coeff_D_0_to_4'][2]:.6g}. Right-only access detects no signal from left evolution alone. The restricted-right second-order term includes a mixed contribution from the left Hamiltonian and the interaction.",
        '',
        '## 5. Can adaptive early access help?',
        '',
        f"The greatest tested single-copy improvement is {single_attack['gain']:.6g} from {single_attack['attack']} for {single_attack['encoding']} at time {single_attack['early_cutoff_Jt']:.6g}, with {REGION[single_attack['access']]}. Its success is {single_attack['P_guess']:.6g} versus {single_attack['passive_P_guess']:.6g} passively. Across IID budgets, the largest tested gain is {largest_attack['gain']:.6g} at {largest_attack['copies']:,} copies. Adaptive probe bases are selected from the two conditional predictions given the observed record. A separate coherent strategy stores a probe flag and measures it jointly with Bob’s later subsystem. These probabilities are achievable lower bounds for explicit local operations. The snapshot upper bounds apply to passive observation at a single time.",
        '',
        '## 6. Can Hamiltonian control bypass the wait?',
        '',
        f'For purely right readout, removing the interaction after preparation holds B’s unitary encoding at its initial distance, with maximum guessing advantage {control_D:.3g} in the full-right control. Local pulses can change the dynamics when the coupling remains present. Uniform rescaling of the actual encoded system gives U(λH,t/λ) = U(H,t) and correspondingly reduces the laboratory wait, as checked with independent exponential propagation. A simulator that only knows H and both possible encodings has no additional sample of the secret at t=0. The shortcut requires access to the physical encoded system or a separate way to acquire the unknown state.',
        '',
        '## 7. What does QET add?',
        '',
        f'Across the B unitary trajectory with paired access, the greatest increase from a secret-independent fixed rotation under energy readout is {control_gain["energy_fixed_rotation"]-control_gain["energy"]:.6g} in guessing probability. The greatest minimum extracted work across both preparations for that rotation is {work:.6g} J. Fixed unitary conjugation preserves the accessible trace distance, as verified numerically. The autonomous transfer is already present with no operation by Bob. An outcome-conditioned QET step based on Alice’s private outcome is unavailable in this protocol.',
        *(['',f"The explicit local-decoder comparison at the selected late midpoints reaches {late_best['P_guess']:.6g} with the {late_best['attack']} policy at its selected budget of {late_best['copies']:,} preparations."] if late_best else []),
        '',
        '## 8. What transfers across disorder?',
        '',
        '| B schedule | Decoder | Held-out pass fraction | Median late minimum | Worst late minimum | Largest early upper bound |',
        '|---|---|---:|---:|---:|---:|',
    ])
    for key,value in robustness.items():
        idx,mode=key.split('/')
        lines.append(f"| {int(idx)+1} | {mode.replace('_',' ')} | {value['passes']}/{value['count']} | {value['late_median']:.6g} | {value['late_minimum']:.6g} | {value['largest_early_guess_upper']:.6g} |")
    lines.extend([
        '',
        'The held-out seeds are separate from the seed-7 angle, support, and parameter sweep. The robustness table separately tests clock offsets, Hamiltonian perturbations, readout errors, a preparation admixture of the unencoded ground state, and a normalized parity-even dephasing channel. These are sensitivity settings with dimensionless parameters.',
        '',
        '## 9–11. Trust assumptions, physical interpretation, and a time-lock puzzle',
        '',
        'The observed release assumes a trusted encoded-state preparation, fixed and calibrated evolution including its scale, access restricted to the stated even algebra, and independent preparations at the declared cost. The approximate passive release is an autonomous physical information-transfer effect. A deployable timing primitive would additionally need enforced hardware access and control assumptions and evidence that its hiding margin survives the permitted active strategies, disorder, and timing uncertainty. A computational puzzle would require a separate encoding and security argument that gives a sequentiality or resource lower bound to a solver who holds the puzzle instance. The elapsed time in this model supplies no such lower bound.',
        '',
        '## Reproduction and artifacts',
        '',
        'Run `python -m experiments.experiment_008_autonomous_information_release` from the repository root. The CSV files record the raw trajectories, interval and Pareto results, product bounds, optimizers, instruments, control assumptions and robustness measurements. The JSON records the numerical checks and reference settings. Run `python -m unittest discover -v` for the regressions.',
    ])
    (output/'experiment_008_report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    return {'classification':classification,'reference_peak':{key:strongest[key] for key in ('config','encoding','access','Jt','D','P_guess')},
            'B_peak':{key:strongest_B[key] for key in ('config','encoding','access','Jt','D','P_guess')},'family_maxima':maxima,
            'sampled_qualification_counts':counts,'minimum_fixed_interval_budgets':refined,'heldout_summary':robustness,
            'best_single_copy_attack_gain':single_attack,'best_budgeted_attack_gain':largest_attack,'attacks_at_selected_locks':lock_attacks,
            'best_fixed_rotation_energy_guess_gain':float(control_gain['energy_fixed_rotation']-control_gain['energy']),
            'maximum_minimum_fixed_rotation_work_B':float(work)}
