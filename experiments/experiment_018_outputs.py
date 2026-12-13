"""Publication figures and quantitative report for the transfer benchmark."""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np

from experiments.experiment_017_locality_bound import delta
from experiments.experiment_018_physics import BUDGETS, HIDE, RELEASE, engineered, guessing, rail_bound, transfer


PALETTE = ('#12647C','#A0423A','#107A66','#865F93','#B8752A','#526674')
DARK = '#263744'


def pick(data,table,**match):
    return [r for r in data[table] if all(r.get(k)==v for k,v in match.items())]


def axes(title,n=2,height=4.2):
    fig,aa = plt.subplots(1,n,figsize=(10.7,height),layout='constrained',squeeze=False)
    fig.suptitle(title,fontweight='bold')
    for a in aa[0]:
        a.grid(axis='y',linewidth=.6,alpha=.3)
        a.set_axisbelow(True)
    return fig,aa[0]


def architecture(data):
    fig,(a,b) = axes('Engineered fermionic dual-rail chain',height=3.9)
    a.set(xlim=(0,8.6),ylim=(0,3.9))
    a.set_axis_off()
    for j in range(8):
        color = PALETTE[0] if j==0 else PALETTE[1] if j==7 else PALETTE[2]
        x = .18+j
        a.add_patch(FancyBboxPatch((x,1.),.78,1.75,boxstyle='round,pad=.035',edgecolor=color,facecolor='white',lw=1.4))
        a.scatter([x+.39]*2,[1.52,2.22],color=color,s=28,zorder=3)
        a.text(x+.39,.76,str(j+1),ha='center',fontsize=8)
    for y in (1.52,2.22):
        a.plot([.57,7.57],[y,y],color='#A6B7BC',linewidth=1,zorder=1)
    a.text(.28,3.,'Alice · one occupied rail',color=PALETTE[0],fontsize=9)
    a.text(8.,3.,'Bob · output occupation',ha='right',color=PALETTE[1],fontsize=9)
    a.text(4.1,.33,'Cells 2–7 remain protected',ha='center',color=PALETTE[2])
    rows = pick(data,'links',length=8)
    b.bar([r['edge'] for r in rows],[r['full_norm'] for r in rows],color=PALETTE[0],label='Full two-cell norm')
    b.plot([r['edge'] for r in rows],[r['hopping'] for r in rows],'o--',color=PALETTE[1],label='Single-rail hopping')
    b.set(xlabel='Intercell edge',ylabel='Strength / maximum physical link norm',ylim=(0,1.12))
    b.legend(fontsize=8)
    return fig


def validation(data):
    fig,(a,b) = axes('Exact transfer law and independent simulation')
    for L,c in zip((2,3,4),PALETTE):
        rows = pick(data,'curves',model='engineered PST',length=L)
        r = pick(data,'many_body',length=L,copies=1)
        target = pick(data,'timing',model='engineered PST',length=L,copies=1)[0]['perfect_time']
        a.plot([x['relative_clock'] for x in rows],[2*x['analytic_guess']-1 for x in rows],color=c,label=f'L = {L}')
        a.scatter([x['clock']/target for x in r[::3]],[x['trace_distance'] for x in r[::3]],
                  color=c,s=13,facecolors='none')
    a.set(xlabel='Clock / nominal transfer time',ylabel='Boundary trace distance',
          title='Curves analytic · circles full Fock space')
    a.legend(fontsize=8)
    for L,c in zip((8,24,64),PALETTE):
        rows = pick(data,'curves',model='engineered PST',length=L)
        b.plot([x['relative_clock'] for x in rows],[2*x['numerical_guess']-1 for x in rows],color=c,label=f'L = {L}')
        b.plot([x['relative_clock'] for x in rows[::13]],[2*x['analytic_guess']-1 for x in rows[::13]],
               '.',color=DARK,ms=2)
    b.set(xlabel='Clock / nominal transfer time',ylabel='Transfer probability',
          title='Curves independent tridiagonal solver · dots analytic')
    b.legend(fontsize=8)
    return fig


def transition(data):
    fig,aa = axes('Hiding-to-release transition on four cells')
    length = 4
    w,J = engineered(length)
    target = np.pi/(2*w)
    for m,a in zip((1,100),aa):
        timing = pick(data,'timing',model='engineered PST',length=length,copies=m)[0]
        t = np.linspace(0.,target*1.23,600)
        a.plot(t,guessing(transfer(t,w,length-1),m),color=PALETTE[0],label='Optimal passive, exact')
        a.plot(t,.5+.5*delta(t,2*J,m),ls=':',color=DARK,label='017 edge certificate')
        a.plot(t,.5+.5*rail_bound(t,J,m),'--',color=PALETTE[1],label='Quadratic-bulk certificate')
        attacks = pick(data,'active',model='engineered PST',length=length,copies=m)
        clocks = sorted({r['clock'] for r in attacks})
        best = [max(r['guess'] for r in attacks if r['clock']==s) for s in clocks]
        a.scatter(clocks,best,s=8,color=PALETTE[2],alpha=.65,label='Best tested intervention')
        a.axhline(HIDE,ls=':',color='#8B9AA2')
        a.axhline(RELEASE,ls=':',color='#8B9AA2')
        for target_q in (HIDE,RELEASE):
            a.text(.985,target_q+.007,f'{100*target_q:.0f}%',ha='right',color='#5A6872',
                   fontsize=7,transform=a.get_yaxis_transform())
        a.axvspan(0.,timing['certified_active'],color='#DDEFEA',alpha=.45)
        a.set(title=f'{m:,} '+('preparation' if m==1 else 'preparations'),
              xlabel='Physical clock τ',ylabel='Equal-prior guessing probability',ylim=(.48,1.025))
    aa[0].legend(fontsize=7.5,loc='lower right')
    return fig


def scaling(data):
    fig,(a,b) = axes('Lock ratios, distance and preparation budget')
    for m,c in zip(BUDGETS,PALETTE):
        rows = pick(data,'timing',model='engineered PST',copies=m)
        lengths = [r['length'] for r in rows]
        a.plot(lengths,[r['R_pass'] for r in rows],'o-',ms=3,color=c,label=f'M = {m:,}')
        b.plot(lengths,[r['R_cert'] for r in rows],'o-',ms=3,color=c,label=f'M = {m:,}')
        b.plot(lengths,[r['R_edge'] for r in rows],':',color=c)
    a.set(title='Exact passive',xlabel='Cells L',ylabel='Hiding endpoint / first 95% clock',ylim=(0,1.))
    b.set(title='Rigorous active certificates',xlabel='Cells L',ylabel='Hiding endpoint / first 95% clock',ylim=(0,1.))
    b.plot([],[],':',color=DARK,label='017 edge product')
    b.legend(fontsize=7.5,loc='lower right')
    return fig


def comparison(data):
    fig,(a,b) = axes('Matched physical link budgets')
    models = ('uniform spin','uniform fermion','engineered PST','interacting cells','decoupled')
    rows = [pick(data,'timing',model=m,length=4,copies=1)[0] for m in models]
    for row,col in zip(rows,PALETTE):
        g = [r for r in pick(data,'curves',model=row['model'],length=4) if r['clock']<=11.]
        a.plot([r['clock'] for r in g],[r['numerical_guess'] for r in g],color=col,label=row['model'])
    a.axhline(RELEASE,ls=':',color=DARK)
    a.set(title='Four physical cells · one preparation',xlabel='Physical clock τ',ylabel='Honest guessing')
    a.legend(fontsize=7.5)
    y = np.arange(len(rows))
    b.barh(y,[r['peak_guess']-.5 for r in rows],left=.5,color=PALETTE[:len(rows)])
    b.set_yticks(y,models)
    b.axvline(RELEASE,ls=':',color=DARK)
    b.invert_yaxis()
    b.set(title='Best sampled honest readout in declared horizon',xlabel='Guessing probability',xlim=(.49,1.02))
    return fig


def robustness(data):
    fig,(a,b) = axes('Held-out link disorder under a frozen decoder and clock')
    for L,c in zip((8,24),PALETTE):
        rows = pick(data,'disorder',kind='link',length=L)
        levels = sorted({r['level'] for r in rows})
        group = [[r for r in rows if r['level']==x] for x in levels]
        f = np.array([np.quantile([r['frozen_guess'] for r in g],(.1,.5,.9)) for g in group])
        x = 100*np.asarray(levels)
        a.plot(x,f[:,1],'o-',color=c,label=f'L = {L}, frozen')
        a.fill_between(x,f[:,0],f[:,2],color=c,alpha=.16)
        a.plot(x,[np.median([r['rescheduled_guess'] for r in g]) for g in group],'--',color=c,label=f'L = {L}, rescheduled')
        for i,g in enumerate(group):
            attained = [r['first_95']/r['nominal'] for r in g if r['first_95'] is not None]
            b.scatter(np.full(len(attained),x[i]*(.965 if L==8 else 1.035)),attained,alpha=.45,s=13,color=c)
        b.scatter([],[],color=c,label=f'L = {L}')
    a.axhline(RELEASE,ls=':',color=DARK)
    a.set(xscale='log',xlabel='Relative link disorder envelope before recapping (%)',ylabel='Guessing at one preparation',
          title='Median and 10th–90th percentiles')
    b.set(xscale='log',xlabel='Relative link disorder envelope before recapping (%)',ylabel='First 95% clock / nominal PST time',
          title='Held-out first crossings · missing when 95% is unattained')
    a.legend(fontsize=7.5,loc='lower left')
    b.legend(fontsize=8)
    return fig


def resources(data):
    fig,(a,b) = axes('Physical size, preparation cost and release reliability')
    for m,c in zip(BUDGETS,PALETTE):
        rows = pick(data,'timing',model='engineered PST',copies=m)
        cost = [r['mode_preparations'] for r in rows]
        a.plot(cost,[r['certified_active'] for r in rows],'o-',ms=3,color=c,label=f'M = {m:,}')
        success = [float(guessing(np.sin(.45*np.pi)**(2*r['distance']),m)) for r in rows]
        b.plot(cost,success,'o-',ms=3,color=c,label=f'M = {m:,}')
        for i in (0,-1):
            a.annotate(str(rows[i]['length']),(cost[i],rows[i]['certified_active']),xytext=(3,3),
                       textcoords='offset points',fontsize=6.5)
    a.set(xscale='log',xlabel='Total complex-mode preparations',ylabel='Certified active time τ',
          title='Endpoints labeled by number of cells')
    b.axhline(RELEASE,ls=':',color=DARK)
    b.set(xscale='log',xlabel='Total complex-mode preparations',ylabel='Honest guessing probability',
          title='Readout at 90% of the nominal transfer clock')
    b.legend(fontsize=7.5,loc='lower right')
    return fig


def release_clock(data):
    fig,(a,b) = axes('Clock tolerance and honest output capture')
    for L,c in zip((8,24),PALETTE):
        r = pick(data,'clock',kind='jitter',length=L)
        x = [100*y['offset_fraction'] for y in r]
        a.plot(x,[y['worst_bounded'] for y in r],color=c,label=f'L = {L}, bounded offset')
        a.plot(x,[y['gaussian_mean'] for y in r],'--',color=c,label=f'L = {L}, Gaussian jitter')
    a.axhline(RELEASE,ls=':',color=DARK)
    a.set(xlabel='Offset bound or standard deviation (% of nominal time)',ylabel='One-preparation guessing',
          title='Clock uncertainty at the nominal readout')
    a.legend(fontsize=7.2,loc='lower left')
    rows = pick(data,'clock',kind='capture',length=8,offset_fraction=0.)
    b.plot([r['clock']/r['capture_clock'] for r in rows],[r['evolving'] for r in rows],color=PALETTE[0],
           label='Device left uncaptured')
    b.plot([r['clock']/r['capture_clock'] for r in rows],[r['fixed_capture'] for r in rows],color=PALETTE[1],
           label='Private memory after capture')
    b.plot([r['clock']/r['capture_clock'] for r in rows],[r['output_after_capture'] for r in rows],':',
           color=PALETTE[2],label='Device after capture')
    b.set(title='Even local swap at the first transfer',xlabel='Clock / nominal transfer time',
          ylabel='One-preparation guessing probability',ylim=(.48,1.03))
    b.legend(fontsize=7.5,loc='upper center')
    return fig


def num(x,digits=6):
    return '—' if x is None else f'{x:.{digits}g}'


def report(output,data,figures):
    ideal = pick(data,'timing',model='engineered PST')
    best = max(ideal,key=lambda x:x['R_cert'])
    one = max((r for r in ideal if r['copies']==1),key=lambda x:x['R_cert'])
    small = pick(data,'timing',model='engineered PST',length=4,copies=1)[0]
    old = data['archive'][0]
    report_lines = [
        '# Experiment 018 — Engineered perfect state transfer for physical delayed release',
        '',
        '**One physical preparation suffices for ideal perfect readout.** With the maximum full two-cell link norm fixed, the engineered chain has an exact transfer law and a rigorous active hiding interval. A separate creator-operator argument strengthens the Experiment 017 certificate for this encoded vacuum-plus-excitation system while keeping the same admissible receiver, including quantum memory and non-Gaussian boundary operations.',
        '',
        f'The strongest certified active lock ratio in the sweep was **{best["R_cert"]:.5f}** on {best["length"]} cells with {best["copies"]:,} preparations. The exact passive ratio for that configuration was **{best["R_pass"]:.5f}**. With one preparation the strongest certified ratio was **{one["R_cert"]:.5f}** on {one["length"]} cells, with exact passive ratio **{one["R_pass"]:.5f}**. Ratios use the first 95% guessing clock with the same preparation count. They are different metrics from the sampled SYK ratios in the earlier experiments.',
        '',
        '## Encoding, full link norms and thresholds',
        '',
        'The two logical states are one fermion on either of Alice’s input rails. They have the same odd parity, and their initial complement states agree. Each hopping term is a difference of bonding and antibonding occupations on its rail. Both rails can reach their extreme energies simultaneously, giving the full link norm 2|Jⱼ|. The global maximum is one for each connected matched chain. Physical time τ is measured in units of ℏ divided by that maximum. The spin baseline uses vacuum versus excitation on one qubit per cell. The other baselines use two complete complex modes per cell. Removing a link in the decoupled control can lower its actual maximum.',
        '',
        'The analytic probability of transfer along either rail is sin^(2d)(ωt/ℏ), where d=L−1 and ω is length-dependent to enforce the same maximum physical norm. An independent tridiagonal solver verifies the result for every requested size. Full CAR dynamics, occupation POVMs, and signed fermionic marginal reductions were cross-checked for lengths 2, 3 and 4. [Analytic derivation](experiment_018_analytic_derivation.md) · [Christandl et al.](https://arxiv.org/abs/quant-ph/0309131)',
        '',
        'Honest decoding reports three outcomes, logical zero, logical one and erasure. For M preparations the probability of a conclusive ideal read is 1−(1−p)^M. This is also the unconditional probability of a correct, conclusive read. Conditional correctness is one when there is a conclusive read. Guessing uses a fair coin for all-erasure records and therefore equals 1−(1−p)^M/2. The reduced states commute, so the fixed occupation measurement followed by this rule is optimal even among collective passive measurements. The perturbed runs separately report conclusive probability, unconditional correct decoding, conditional correctness and optimal one-copy guessing.',
        '',
        '## Active certificate and empirical attacks',
        '',
        'The Experiment 017 edge product gives active trace distance at most min(1, M(4ωt/ℏ)^d). In the engineered bulk, cut the last edge and compare the evolution of an input creation operator before and after this cut. Its cut form stays linear and cannot be changed by Bob. CAR give the commutator norm with the final hopping. A second prefix argument bounds the coefficient reaching the cut. Comparing each encoded hypothesis to the common evolved vacuum, and using the same hybrid over preparations, gives the stronger bound min(1, 2M(ωt/ℏ)^d). Its 51% endpoint is ℏ(0.01/M)^(1/d)/ω. This proof is about the specified input encoding and number-conserving quadratic **bulk**. It does not grant a Gaussian reduction for Bob’s operations. For genuinely interacting cells the general certificate applies. [Experiment 017 theorem](experiment_017_theorem.md)',
        '',
        '| Cells | Preparations | 017 uniform endpoint | 017 edge endpoint | Quadratic-bulk endpoint | Passive endpoint | First tested active >51% | First 95% | Perfect clock | 95% window |',
        '|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|',
    ]
    for L in (2,3,4,8,24,64):
        for M in (1,100000):
            r = pick(data,'timing',length=L,model='engineered PST',copies=M)[0]
            vals = [r[k] for k in ('certified_uniform','certified_edge','certified_quadratic','passive_endpoint')]
            vals += [r.get('first_active_demonstrated'),r['first_95'],r['perfect_time'],r['window_95']]
            report_lines.append(f'| {L} | {M:,} | {" | ".join(num(x) for x in vals)} |')
    report_lines.extend([
        '',
        f'On four cells with one preparation the certificate ends at {num(small["certified_active"])}. Exact passive hiding lasts until {num(small["passive_endpoint"])}. The first sampled intervention above 51% occurred at {num(small.get("first_active_demonstrated"))}. This gap leaves room for better bounds and strategies. The tested attacks use projective, repeated, adaptive, coherent-ancilla and boundary-unitary variants on lengths 2, 3 and 4. At M greater than one the attack is an achievable repeated binary measurement with a likelihood decision. Two full registers were simulated jointly at L=2. The large-chain active results are analytic certificates, with no exponentially large Fock-space calculation and no extrapolation of an attack. A dash means no threshold was detected in the declared numerical scope or the configuration was untested.',
        '',
        f'The fixed-slot SDP was rerun on the two-level spin boundary. The maximum repaired primal–dual gap across {len(data["sdp"])} cases was {num(max(r["duality_gap"] for r in data["sdp"]))} in trace-distance units. Primal normalization and positivity and dual feasibility were checked. This optimization does not certify the four-level fermionic pad or arbitrary intervention times. The fermionic active results are finite-family lower bounds checked against the analytic upper. The archive checks recovered the Experiment 017 spin lock endpoint and the Experiment 016 {100*old["reproduced_active"]:.4f}% active example against its {100*old["passive_collective_upper"]:.4f}% passive upper.',
        '',
        '## Engineered and uniform performance',
        '',
        '| Four-cell model, one preparation | Maximum link | Peak frozen guessing | First ≥95% | Active certified endpoint |',
        '|---|---:|---:|---:|---:|',
    ])
    for model in ('uniform spin','uniform fermion','engineered PST','interacting cells','decoupled'):
        r = pick(data,'timing',model=model,length=4,copies=1)[0]
        cert = 'all times' if model=='decoupled' else num(r['certified_active'])
        report_lines.append(f'| {model} | {num(r["max_link"])} | {num(r["peak_guess"])} | {num(r["first_95"])} | {cert} |')
    report_lines.extend([
        '',
        'The interacting cells keep the engineered intercell links but add onsite parity-preserving pair creation and annihilation, rail mixing, detuning and density–density coupling. These runs are a control for combined internal dynamics. Their difference from PST does not isolate the quartic term. The interacting arm did not meet 95% at any tested size by its declared horizon. The decoupled system remains hidden and never releases. The engineered pulse can sharpen a single-preparation release relative to uniform dual rail while requiring a later clock than the one-mode spin baseline. Large uniform and engineered chains use single-particle dynamics for honest timing. The interacting comparison is full Fock space at lengths 2 through 4 with one preparation.',
        '',
        'At fixed M the certified time grows linearly with distance for large L. More preparations shorten the active interval as M^(−1/d). At fixed M the active lock ratios tend to 1/(2π) for the 017 edge proof and 2/π for the quadratic-bulk proof, while the passive ratio tends to one. The first reliable window grows in absolute time but narrows as a fraction of the nominal time. A single L=64 device uses 128 complex modes and reads two output occupations. M such devices cost 128M mode preparations and at most M output-zone occupation measurements. The resource figure includes early readout reliability at 90% of the nominal clock; ideal peak reliability is one throughout.',
        '',
        '## Frozen schedule under held-out perturbations',
        '',
        'Each entry below uses 20 predetermined seeds at length 8 or 24. Link perturbations are bounded uniform relative draws, with a global recapping if any link would exceed the maximum norm. Onsite disorder is bounded Hermitian number-conserving rail mixing and detuning. Parasitic hopping joins the input and output and its level bounds the full physical norm of that extra edge. The nominal analytic release clock and fixed occupation decoder are kept for the frozen column. Recalibration is optimal one-copy readout at the same clock. Rescheduling keeps the occupation decoder and searches a predeclared window from 0.75 to 1.25 nominal transfer times.',
        '',
        '| L | Perturbation envelope | Frozen median | Frozen ≥95% | Recalibrated median | Rescheduled median | Worst-envelope active endpoint |',
        '|---:|---|---:|---:|---:|---:|---:|',
    ])
    for L in (8,24):
        for kind,level,title in (('link',.01,'1% link'),('link',.05,'5% link'),('link',.1,'10% link'),
                                 ('onsite',.01,'0.01 J onsite'),('onsite',.1,'0.1 J onsite'),
                                 ('parasitic',.025,'0.025 J parasitic')):
            rows = pick(data,'disorder',length=L,kind=kind,level=level)
            med = lambda k:np.median([r[k] for r in rows])
            count = sum(r['frozen_guess']>=RELEASE for r in rows)
            report_lines.append(f'| {L} | {title} | {num(med("frozen_guess"))} | {count}/{len(rows)} | '
                                f'{num(med("recalibrated_at_nominal"))} | {num(med("rescheduled_guess"))} | '
                                f'{num(min(r["continuous_active_endpoint"] for r in rows))} |')
    report_lines.extend([
        '',
        'The worst-case certificates use the permitted link envelopes, including the norm cap, rather than selecting a favorable draw. The parasitic correction adds twice the time-integrated full off-graph norm to the ideal trace bound. Weak parasitic terms can retain robust late decoding while strongly reducing the certified early interval. The reported release-time distribution is conditional on achieving the threshold in the declared window. It is empirical spread, not statistical proof of a certified bound.',
        '',
        'Uniform local loss and local dephasing were evaluated for honest propagation under the specified Markov models. They have no active certificate here. The detector and input flip controls are classical detector error and a local mixture of the two preparations. The detector model leaves the physical state unchanged. The preparation retains an identical complement and is covered by the ideal bound by convexity. The noise table separates frozen, recalibrated and rescheduled guessing. Environment records are not supplied to Bob.',
        '',
        '## Clock tolerance, capture and negative controls',
        '',
        f'For one preparation the largest symmetric bounded offset about the perfect clock that guarantees ideal 95% is half the first release window. At L=8 this is {num(pick(data,"timing",model="engineered PST",length=8,copies=1)[0]["window_95"]/2)} in physical clock units. The clock figure separately gives the mean for Gaussian jitter. A deterministic tolerance and a mean under a random clock error answer different questions.',
        '',
        'Perfect transfer does not leave a permanent record in the evolving chain. In the capture calculation an even local fermionic swap transfers the boundary modes into isolated private vacuum memory. The simulated memory retains the readout probability from that capture clock, including the off-peak example in the data. The comparison without capture sees the probability fall as the excitation leaves the output.',
        '',
        '| Four-cell negative control | First sampled guess above 51% | Points above the protected quadratic certificate |',
        '|---|---:|---:|',
    ])
    for name in dict.fromkeys(r['control'] for r in data['negative']):
        rows = pick(data,'negative',control=name)
        crosses = [r['clock'] for r in rows if r['passive_guess']>HIDE+1e-12]
        violations = sum(r['passive_guess']>r['protected_upper']+1e-9 for r in rows)
        report_lines.append(f'| {name} | {num(min(crosses) if crosses else None)} | {violations} |')
    report_lines.extend([
        '',
        'Full access makes the secret recoverable at preparation. Interior access removes a protected cut. A shortcut creates an off-graph interaction, global acceleration changes the lab generator, and increasing the last link beyond its budget invalidates the nominal edge strengths. Some violations of the physical assumptions still satisfy a loose numerical bound at sampled clocks. Fast-forwarding a known quadratic matrix in classical software gives no access to an unknown deposited state.',
        '',
        'Quadratic dynamics suffices for single-preparation autonomous release under protected physical custody. A spatial SYK implementation should be compared on the same physical norm caps, measurement access and preparation cost. It would need to improve robustness, readout reliability or practical release windows while retaining a continuous active certificate. Nothing in this benchmark establishes computational time-lock security, complete commitment, or a validated hardware implementation.',
        '',
        '## Reproduction',
        '',
        'Run `python -m experiments.experiment_018_perfect_state_transfer` to regenerate the data and figures, and `python -m unittest discover -q` to run the suite. All analytic, sampled, SDP and archive results are labeled separately. The metadata record declared sample grids, seeds, precision, versions and stopping conditions.',
        '',
        '[Metadata](experiment_018_metadata.json) · [Timing](experiment_018_timing.csv) · [Active strategies](experiment_018_active.csv) · [Held-out trials](experiment_018_disorder.csv) · [Noise](experiment_018_noise.csv) · [Clock and capture](experiment_018_clock.csv)',
        '',
    ])
    report_lines.extend(f'- [{title} (PDF)](experiment_018_figures/{name}.pdf) · [PNG](experiment_018_figures/{name}.png)'
                        for name,title in figures)
    (output/'experiment_018_report.md').write_text('\n'.join(report_lines)+'\n',encoding='utf-8')


def publish(output,data):
    folder = output/'experiment_018_figures'
    folder.mkdir(exist_ok=True)
    specifications = (
        ('01_architecture','Engineered physical architecture',architecture),
        ('02_validation','Analytic and numerical validation',validation),
        ('03_transition','Hiding-to-release transition',transition),
        ('04_scaling','Scaling with physical distance',scaling),
        ('05_comparison','Matched Hamiltonian comparison',comparison),
        ('06_disorder','Disorder robustness',robustness),
        ('07_cost','Physical resource tradeoff',resources),
        ('08_capture','Release-window robustness',release_clock),
    )
    files,figures = [],[]
    with plt.rc_context({'font.size':9.,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}):
        for name,title,draw in specifications:
            fig = draw(data)
            for extension in ('pdf','png'):
                file = f'{name}.{extension}'
                fig.savefig(folder/file,dpi=300,facecolor='white')
                files.append(f'{folder.name}/{file}')
            plt.close(fig)
            figures.append((name,title))
    report(output,data,figures)
    return files
