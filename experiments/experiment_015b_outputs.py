"""Figures and report for the controlled interaction sweep."""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


TITLES={'009_opposite_b01':'009 encoding, 100,000 copies',
        '015_matched_support':'015 pad, 1,000 copies'}
BLUE='#175D80'
RED='#AA492F'
GREEN='#107A66'
GRID='#DEE8EC'
SCHEMES={'native':'Original scale','fixed_link_rms':'Fixed-link RMS'}
LABELS={'pilot_mean_degree':'Mean operator degree','pilot_accessible_state_weight':'Accessible state-difference weight',
        'pilot_weight_touching_Bob':'Operator weight touching Bob','pilot_weight_inside_Bob':'Operator weight wholly in Bob',
        'rms_energy':'Centered RMS energy','pilot_spectral_coherence':'Spectral interference',
        'pilot_decoder_alignment':'Decoder alignment'}


def take(rows,**filters):
    return [r for r in rows if all(r.get(k)==v for k,v in filters.items())]


def num(x):
    return '—' if x is None else f'{x:.6g}'


def frame(title,shape=(1,2),height=4.45):
    fig,axes=plt.subplots(*shape,figsize=(10.6,height),layout='constrained',squeeze=False)
    fig.suptitle(title,fontweight='bold')
    for ax in axes.flat:
        ax.grid(axis='y',c=GRID,lw=.7)
        ax.set_axisbelow(True)
    return fig,axes


def interaction(data):
    fig,axes=frame('Interaction strength and lock ratio')
    for (p,title),ax in zip(TITLES.items(),axes.flat):
        for (scheme,label),color in zip(SCHEMES.items(),(BLUE,RED)):
            group=take(data['sweep'],profile=p,seed=7,normalization=scheme)
            g=[r['g'] for r in group]
            ax.plot(g,[r['frozen_R_lock'] for r in group],'o-',color=color,label=label)
            ax.plot(g,[r.get('certified_R') for r in group],'x--',color=color,alpha=.75,
                    label=f'{label}, certified prefix')
        ax.set(title=title,xlabel='Quartic interpolation strength g',ylabel='Lock ratio')
        ax.legend(fontsize=8)
    return fig


def growth(data):
    fig,axes=frame('Operator spreading and the accessible state signal',(2,2),7.4)
    for (p,title),row in zip(TITLES.items(),axes):
        points=take(data['operators'],profile=p,normalization='native')
        for g in sorted({q['g'] for q in points}):
            group=take(points,g=g)
            color=plt.get_cmap('viridis')(.1+.8*g)
            row[0].scatter([r['outside_original_degree'] for r in group],[r['pad_trace_distance'] for r in group],
                           s=15,alpha=.58,color=color,label=f'g = {g:g}')
            row[1].scatter([max(1e-16,r['weight_touching_Bob']) for r in group],
                           [max(1e-16,r['weight_inside_Bob']) for r in group],s=15,alpha=.58,color=color)
        row[0].set(title=title,xlabel='Operator weight outside original degree',ylabel='Accessible trace distance')
        row[1].set(title=title,xscale='log',yscale='log',xlabel='Operator weight touching Bob',
                   ylabel='Operator weight wholly inside Bob')
        row[0].legend(fontsize=7.6,ncol=2,loc='best')
    return fig


def timing(data):
    fig,axes=frame('Energy normalization and the physical clock',(2,2),7.1)
    x=np.arange(3)
    for (p,title),row in zip(TITLES.items(),axes):
        for ax,metric,label in zip(row,('T_lock','T_unlock'),('Sampled lock endpoint','First frozen release')):
            for i,(g,color) in enumerate(((0.,BLUE),(1.,RED))):
                s=take(data['clock_only'],profile=p,seed=7,g=g)[0]
                records=[s['native_'+metric],s['scalar_'+metric],
                         take(data['sweep'],profile=p,g=g,seed=7,normalization='fixed_link_rms')[0]['frozen_'+metric]]
                offset=x+(.5-i)*.28
                ax.bar(offset,[v if v is not None else 0 for v in records],width=.27,color=color,
                       label='Quadratic' if g==0. else 'SYK')
                for at,v in zip(offset,records):
                    if v is None:
                        ax.text(at,.06,'No window',rotation=90,ha='center',va='bottom',fontsize=7)
            ax.set_xticks(x,['Original','Global rescale','Fixed-link RMS'])
            ax.set(title=f'{title}\n{label}',ylabel=r'$Jt/\hbar$')
            ax.legend(fontsize=8)
    return fig


def heldout(data):
    fig,axes=frame('Paired disorder effects across 20 held-out seeds',(2,2),7.2)
    normalize=('native','global_clock_only','fixed_link_rms')
    for (p,title),row in zip(TITLES.items(),axes):
        for ax,metric,scalar,label in zip(row,('frozen_R_lock','frozen_T_unlock'),
                                           ('R_invariant','scalar_T_unlock'),('Lock-ratio difference','Release-clock difference')):
            for i,n in enumerate(normalize):
                r=take(data['heldout_pairs'],profile=p,normalization=n,
                       metric=scalar if n=='global_clock_only' else metric)[0]
                m=r['quadratic_minus_SYK_mean']
                if m is not None:
                    low,high=r['bootstrap_lo'],r['bootstrap_hi']
                    ax.errorbar([i],[m],yerr=[[max(0.,m-low)],[max(0.,high-m)]] if low is not None else None,
                                marker='o',color=(BLUE,GREEN,RED)[i],capsize=4)
                ax.text(i,-.15,f'{r["paired_seeds"]}/20 pairs',ha='center',fontsize=8,transform=ax.get_xaxis_transform())
            ax.axhline(0.,color='#5F747F',ls=':',lw=.9)
            ax.set_xticks(range(3),['Original','Global rescale','Fixed-link RMS'])
            ax.set(xlim=(-.5,2.5),title=title,ylabel=f'{label}\nQuadratic minus SYK')
            ax.set_xlabel('Counts exclude undefined ratios or windows',labelpad=24)
    return fig


def best(data,profile,target):
    rows=take(data['prediction'],profile=profile,target=target)
    return min(rows,key=lambda r:r['grouped_CV_RMSE']) if rows else None


def report(output,data,meta):
    old={r['model']:r for r in data['archive']}
    first=old['interacting_SYK']
    second=old['quadratic_Majorana']
    lines=[
        '# Experiment 015B — Controlled interaction sweep and robustness',
        '',
        f'The exact Experiment 009 replay gives a sampled lock ratio of **{num(second["R_lock"])}** for quadratic dynamics and **{num(first["R_lock"])}** for SYK. Reusing the original passive certificate gives ratios **{num(second["R_certified"])}** and **{num(first["R_certified"])}**. The two models hid for {num(second["T_lock"])} and {num(first["T_lock"])} respectively, with frozen release starting at {num(second["T_unlock"])} and {num(first["T_unlock"])}. The original quadratic advantage came from the longer hiding interval relative to its delayed release.',
        '',
        '## Reproduction and controls',
        '',
        'The archive replay uses profile_1, the opposite b01 rotations at ±π/4 on the same seed-7 SYK ground state, η=1, μ=0.08719280810474439, exactly 100,000 copies, and region I on Majoranas (12,13,14,15). It runs the original model comparison, the original merged time grid, time-calibrated accessible Helstrom votes and the frozen finite minimax calibration and integer likelihood threshold from Experiment 009. The separate Experiment 015 anchor reproduces the archived two-rail decoder minima as a check. The new 015 sweep uses its 16-Majorana pad and matched-support q0123/b03 encoding at η=0.9 with 1,000 copies. Its pad-only sweep uses the same readout convention as the new 009 sweep. The linked two-rail anchor and pad-only lock ratios answer different questions.',
        '',
        r'At strength $g$, set $H(g)=H_{\rm link}+s_g[(1-g)H_{2,\rm intra}+gH_{4,\rm intra}]$. At original scale $s_g=1$. For fixed-link RMS matching scale only the intra-side term to the same centered RMS as the pure quartic intra-side term on that seed. The link has zero Hilbert-Schmidt overlap with the centered intra-side terms, so the complete Hamiltonian has the same $\sqrt{\operatorname{Tr}[(H-\operatorname{Tr}(H)I/d)^2]/d}$ as that seed’s SYK endpoint. The eight paired inter-side coefficients are identical for every $g$ in both arms. The interpolation replaces local bilinear dynamics with local quartic dynamics. The prepared states are identical at every $g$ and normalization within a seed and encoding.',
        '',
        r'The third timing control globally multiplies the native Hamiltonian by the ratio of target to native RMS. It rescales the link rates while preserving the link geometry. The same state trajectory and decoder at mapped times have $t_\mathrm{scaled}=t/s$ and exactly the same lock ratio. A physical minimum window width can change under that mapping. The clock-only table flags mapped windows shorter than 0.5 and gives a separate fit on the mapped grid with the common 0.5 dwell. The fixed-link RMS arm changes the dynamics while keeping the original link coefficients and dwell.',
        '',
        'The 009 seed-7 sweep retains the full original grid and finite decoder search. The remaining sweeps search the first two eligible time-calibrated windows. Both procedures freeze a physical effect and integer count decision for each curve. The five-strength preliminary grid at seed 7 is followed by g=0, 0.5 and 1 on 20 held-out disorders. A fresh fit on each held-out Hamiltonian asks what timing that model can provide. A separate transferred policy uses the declared seed-7 effect, rule and clocks. Time-calibrated local Helstrom with the classical likelihood count is an achievable benchmark. The curves include exact single-copy Helstrom and selected exact two-copy collective optima, with fidelity bounds for collective readout at full copy budgets.',
        '',
        '## Timing and lock ratios',
        '',
        'The sampled lock endpoint is the last point in the initial prefix whose collective passive success bound stays at or below 0.51. The release onset begins a sampled interval of at least 0.5 with decoding success of at least 0.95. The lock ratio is the lock endpoint divided by the release onset. A certified prefix ratio uses a continuous passive bound for the numerator and the same sampled release onset.',
        '',
        '| Profile | Normalization | Endpoint | Sampled lock | First frozen release | Sampled R | Certified prefix R |',
        '|---|---|---|---:|---:|---:|---:|',
    ]
    for p,title in TITLES.items():
        for s,label in SCHEMES.items():
            for g,mode in ((0.,'Quadratic'),(1.,'SYK')):
                r=take(data['sweep'],profile=p,seed=7,g=g,normalization=s)[0]
                lines.append(f'| {title} | {label} | {mode} | {num(r["frozen_T_lock"])} | {num(r["frozen_T_unlock"])} | '
                             f'{num(r["frozen_R_lock"])} | {num(r.get("certified_R"))} |')
    lines.append('')
    for p,title in TITLES.items():
        native=take(data['clock_only'],profile=p,seed=7,g=0.)[0]
        matched=take(data['sweep'],profile=p,seed=7,g=0.,normalization='fixed_link_rms')[0]
        syk=take(data['sweep'],profile=p,seed=7,g=1.,normalization='native')[0]
        a,b,c=(native[k] for k in ('native_T_unlock','scalar_T_unlock','native_T_lock'))
        lines.append(f'- **{title}.** Quadratic release starts at {num(a)} on the native clock and {num(b)} under global RMS rescaling. The fixed-link RMS comparison gives {num(matched["frozen_T_unlock"])} for quadratic dynamics and {num(syk["frozen_T_unlock"])} for SYK. Its sampled quadratic lock endpoint moves from {num(c)} to {num(matched["frozen_T_lock"])}.')
    lines.extend([
        '',
        '## Paired held-out comparisons',
        '',
        'The table reports quadratic minus SYK. Positive values mean a longer hidden prefix, a later release, or a larger ratio, according to the metric. Rows marked fixed_link_change give the change in the paired difference on the same seeds under matching. Bootstrap intervals are paired by disorder seed with 4,000 resamples and summarize this finite ensemble conditional on the relevant outcomes being defined. A missing release window means none qualifying through the sampled 60-unit horizon.',
        '',
        '| Profile | Normalization | Metric | Pairs | Endpoint coverage Q / SYK | Mean difference | Paired 95% interval |',
        '|---|---|---|---:|---|---:|---|',
    ])
    for r in data['heldout_pairs']:
        if r['metric'] in ('optimal_local_then_count_T_unlock','scalar_T_lock','scalar_refit_R_lock') or r['normalization']=='global_clock_only' and r['metric']=='R_invariant':
            continue
        lines.append(f'| {r["profile"]} | {r["normalization"]} | {r["metric"]} | {r["paired_seeds"]} | '
                     f'{r["quadratic_defined"]}/{r["total_seeds"]} / {r["SYK_defined"]}/{r["total_seeds"]} | '
                     f'{num(r["quadratic_minus_SYK_mean"])} | [{num(r["bootstrap_lo"])}, {num(r["bootstrap_hi"])}] |')
    lines.extend(['', 'Fixed-link RMS matching reduces the estimated mean quadratic release lag in both profiles on the common paired cohort. The mean lock-ratio advantage survives in both profiles and varies across seeds.',''])
    for p,title in TITLES.items():
        fixed=take(data['heldout_pairs'],profile=p,normalization='fixed_link_rms',metric='frozen_R_lock')[0]
        change=take(data['heldout_pairs'],profile=p,normalization='fixed_link_change',metric='frozen_T_unlock')[0]
        uncertainty=' The interval for this change includes zero.' if change['bootstrap_lo']<=0<=change['bootstrap_hi'] else ''
        lines.append(f'- **{title}.** Matching changes the mean release lag by {num(change["quadratic_minus_SYK_mean"])} across {change["paired_seeds"]} comparable seeds.{uncertainty} Under matching, the quadratic lock ratio is higher in {fixed["quadratic_above_SYK"]}/{fixed["paired_seeds"]} pairs. The mean advantage is {num(fixed["quadratic_minus_SYK_mean"])}.')
    lines.extend(['','The seed-7 schedule transfers as follows, with no refit of its detector, threshold, or clocks. A dash means no declared seed-7 window.',
                  '','| Profile | Normalization | Quadratic | SYK |','|---|---|---:|---:|'])
    for p in TITLES:
        for mode in SCHEMES:
            scores=[]
            for g in (0.,1.):
                group=[r for r in take(data['sweep'],profile=p,normalization=mode,g=g) if r['seed']!=7]
                available=[r for r in group if 'seed7_schedule_joint' in r]
                scores.append(f'{sum(x["seed7_schedule_joint"] for x in available)}/{len(available)}' if available else '—')
            lines.append(f'| {p} | {mode} | {scores[0]} | {scores[1]} |')
    lines.extend([
        '',
        '## Which diagnostics predict the differences?',
        '',
        '| Fixed-link RMS at the common clock 0.575 | Endpoint | Mean degree | Operator weight touching Bob | Weight wholly in Bob | Accessible trace distance |',
        '|---|---|---:|---:|---:|---:|',
    ])
    for p,title in TITLES.items():
        for g,mode in ((0.,'Quadratic'),(1.,'SYK')):
            r=take(data['sweep'],profile=p,seed=7,g=g,normalization='fixed_link_rms')[0]
            lines.append(f'| {title} | {mode} | {num(r["pilot_mean_degree"])} | {num(r["pilot_weight_touching_Bob"])} | '
                         f'{num(r["pilot_weight_inside_Bob"])} | {num(r["pilot_pad_trace_distance"])} |')
    lines.extend([
        '',
        'At this matched energy and clock, the seed-7 SYK endpoints bring more operator support into contact with Bob and give a larger accessible state signal. The quadratic encoders keep a longer hidden prefix. The seed-7 timing differences are already present with the time-calibrated count benchmark, before freezing a detector. A faster transfer and faster loss of hiding are compatible in this experiment.',
        '',
        r'For each initial encoder, the exact Majorana expansion gives mean degree, weight outside the original degree, weight touching region I, and weight on words supported entirely in I. A word that touches I can still have Majoranas elsewhere. The accessible state-difference feature is instead $\|\Delta\rho_I\|_2^2/(d_{\rm env}\|\Delta\rho\|_2^2)$, the squared Hilbert-Schmidt fraction of the full density difference in the accessible algebra. At fixed parity this depends on actual encoded preparation moments. [SYK operator size](https://arxiv.org/abs/1802.02633)',
        '',
        r'The spectral feature is the norm of the time-dependent vector of accessible moment differences divided by the sum of norms of its frequency-resolved vectors. It measures constructive or destructive interference relative to a spectral triangle bound. The numerator comes from the accessible state difference by Parseval. The decoder-alignment feature is the signed contrast of the seed-7 frozen effect divided by one-copy trace distance. It measures how much accessible signal that fixed physical detector uses at the pilot time.',
        '',
        'One-feature linear predictors use a fixed 0.575 physical clock before fitting the test-seed decoder. Ratios, lock endpoints, and release onsets are scored by out-of-seed RMSE against a training-mean control. Every row from the test disorder is withheld together. Independent features use the same complete rows, and the duplicate g=1 normalization is dropped. Positive RMSE reduction means lower error than the mean control. Frequency coherence and alignment are related to the state-difference feature, so these rankings are predictive diagnostics and do not identify independent causal contributions.',
        '',
        '| Profile | Target | Best feature | RMSE reduction | Rows / eligible |',
        '|---|---|---|---:|---:|',
    ])
    for p in TITLES:
        for metric in ('frozen_R_lock','frozen_T_lock','frozen_T_unlock','optimal_local_then_count_T_unlock'):
            r=best(data,p,metric)
            if r is not None:
                lines.append(f'| {p} | {metric} | {LABELS[r["feature"]]} | {num(r["fractional_RMSE_reduction"])} | '
                             f'{r["rows"]}/{r["eligible_rows"]} |')
    lines.extend([
        '',
        'Quadratic evolution preserves Majorana degree and can transfer support into region I. Timed decoding depends on the accessible state difference and the direction of the chosen effect. Growth and propagation statistics alone do not give a security guarantee. Comparing time-calibrated and frozen columns isolates changes in this detector family’s alignment at the measured clock. Changes in the passive column and in the calibrated release clock are dynamical changes before freezing.',
        '',
        'Accessible state-difference weight is the leading single-feature predictor of both clocks in both encodings. Mean degree and energy scale give weaker predictions of the frozen release onset. The seed-7 alignment feature gives errors slightly above the mean baseline for frozen release and lock ratio in both encodings. The seed-7 schedules also fail to transfer at the declared clocks. This limits the held-out timing result to policies calibrated on each realization.',
        '',
        'The continuous passive certificates cover the seed-7 prefixes only. Their Taylor and fidelity bounds include points between sampled times for optimal collective passive access on honest IID inputs. They do not certify continuous late correctness. Held-out clock and ratio statistics use sampled bounds, and the bootstrap uncertainty is distinct from these deterministic passive certificates. No computational time-lock security or security against active physical access follows from this experiment.',
        '',
        '[Numerical metadata](experiment_015b_metadata.json) · [Seed-level results](experiment_015b_sweep.csv) · [Paired statistics](experiment_015b_heldout_pairs.csv) · [Predictor scores](experiment_015b_prediction.csv)',
        '',
        '[Interaction sweep](experiment_015b_interaction.png) · [Operator growth and accessible signal](experiment_015b_growth_vs_access.png) · [Timing comparison](experiment_015b_energy_timing.png) · [Held-out comparison](experiment_015b_heldout.png)',
        '',
        'Run `python -m experiments.experiment_015b_interaction_sweep` to regenerate the numerical tables and figures. Run `python -m unittest discover -q` for the regressions.',
        '',
    ])
    (output/'experiment_015b_report.md').write_text('\n'.join(lines),encoding='utf-8')


def publish(output,data,meta):
    filenames=[]
    with plt.rc_context({'font.size':9.2,'axes.spines.top':False,'axes.spines.right':False}):
        for name,draw in (('interaction',interaction),('growth_vs_access',growth),
                          ('energy_timing',timing),('heldout',heldout)):
            fig=draw(data)
            path=output/f'experiment_015b_{name}.png'
            fig.savefig(path,dpi=300,facecolor='white')
            plt.close(fig)
            filenames.append(path.name)
    report(output,data,meta)
    return filenames
