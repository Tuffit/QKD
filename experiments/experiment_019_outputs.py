"""Publication figures and the scientific report for Experiment 019."""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import NullFormatter
import numpy as np

from experiments.experiment_018_physics import engineered


NAMES = ('engineered','spatial SYK','hybrid interior')
CANDIDATES = (*NAMES,'SYK weak follow-up')
COLORS = ('#176783','#AA463C','#15806F','#856291','#B7782C','#616F7B')
DARK = '#344655'
TAGS = {'engineered':0.,'spatial SYK':.25,'hybrid interior':.10,'quadratic RMS':.25}


def pick(data,table,**criteria):
    return [r for r in data[table] if all(r.get(k)==v for k,v in criteria.items())]


def matched(data,table,model,**opts):
    return pick(data,table,model=model,length=3,majoranas_per_cell=8,strength=TAGS[model],**opts)


def canvas(title,n=2):
    f,axes = plt.subplots(1,n,figsize=(11.,4.35),layout='constrained',squeeze=False)
    f.suptitle(title,fontweight='bold')
    for a in axes[0]:
        a.set_axisbelow(True)
        a.grid(axis='y',linewidth=.6,alpha=.29)
    return f,axes[0]


def architecture(data):
    f,(a,b) = canvas('Spatial SYK architecture and full physical link budgets')
    a.set(xlim=(0,9),ylim=(0,4))
    a.axis('off')
    labels = ('Input','Protected interior','Protected interior','Output')
    for j,label in enumerate(labels):
        x = .18+2.22*j
        c = COLORS[0] if j==0 else COLORS[1] if j==3 else COLORS[2]
        a.add_patch(FancyBboxPatch((x,1.18),1.75,1.65,boxstyle='round,pad=.07',facecolor='#F0F6F6',
                                   edgecolor=c,linewidth=1.5))
        a.text(x+.875,2.52,label,color=c,ha='center',fontsize=8.7)
        for y in (1.62,1.95):
            a.plot([x+.35,x+1.4],[y,y],color=c,alpha=.5)
            a.scatter([x+.35,x+1.4],[y,y],color=c,s=16,zorder=3)
        if j<3:
            a.plot([x+1.78,x+2.14],[1.78,1.78],color=DARK)
        a.text(x+.875,.94,'two transport rails',ha='center',fontsize=7.5)
    a.text(4.47,3.23,'Local quartic SYK terms act only within each selected cell',ha='center',fontsize=9)
    a.text(4.47,.41,'Bob measures the complete last cell and keeps private memory',ha='center',fontsize=8.5)
    _,links = engineered(4)
    x = np.arange(1,4)
    b.bar(x-.16,2*links,.3,color=COLORS[0],label='Engineered')
    b.bar(x+.16,np.ones(3),.3,color=COLORS[1],label='Uniform')
    b.set(xlabel='Link along a four-cell chain',ylabel='Full two-cell norm / physical cap',ylim=(0,1.13),xticks=x)
    b.legend(fontsize=8)
    return f


def strength(data):
    f,(a,b) = canvas('Local interaction strength and release')
    for model,col in zip(('spatial SYK','hybrid interior'),(COLORS[1],COLORS[2])):
        r = sorted(pick(data,'nominal',model=model,length=3,majoranas_per_cell=8,preparation='vacuum'),
                   key=lambda z:z['strength'])
        x = [z['strength'] for z in r]
        label = 'All cells (SYK and hybrid coincide)' if model=='spatial SYK' else model
        a.plot(x,[z['peak_frozen'] for z in r],'o-',color=col,label=label)
        a.plot(x,[z['peak_helstrom'] for z in r],':',color=col)
        passive = [(z.get('passive_exact') or z.get('passive_lower') or np.nan) for z in r]
        b.plot(x,passive,'o-',color=col,label=label)
        b.plot(x,[z['first_95'] if z['first_95'] is not None else np.nan for z in r],'^--',color=col)
        b.plot(x,[z['certified'] for z in r],':',color=col)
    a.axhline(.95,ls=':',color=DARK)
    a.set(xlabel='Local RMS multiplier λ',ylabel='Peak guessing on sampled horizon',
          title='Fixed occupation (solid) and Helstrom (dotted)')
    b.set(xlabel='Local RMS multiplier λ',ylabel='Physical clock τ',
          title='Passive lower (circles), 95% release (triangles), certified (dots)')
    a.legend(fontsize=8)
    return f


def comparison(data):
    f,(a,b) = canvas('Matched dynamics with three 8-Majorana cells')
    for model,c in zip((*NAMES,'quadratic RMS'),COLORS):
        rows = matched(data,'curves',model,preparation='vacuum')
        t = [r['clock'] for r in rows]
        a.plot(t,[r['frozen'] for r in rows],color=c,label=model)
        b.plot(t,[r['helstrom'] for r in rows],color=c,label=model)
    rows = pick(data,'negative',control='transport off')
    for x,title in ((a,'Frozen dual-rail occupation'),(b,'Optimal accessible snapshot')):
        x.plot([r['clock'] for r in rows],[r['passive'] for r in rows],color=COLORS[-1],ls='--',label='Transport off')
        x.axhline(.95,ls=':',color=DARK)
        x.set(xlabel='Physical clock τ',ylabel='Guessing probability',title=title)
    a.legend(fontsize=7.7)
    return f


def propagation(data):
    f,aa = canvas('Accessible distinguishability across space',3)
    for model,ax in zip(NAMES,aa):
        rows = [matched(data,'spatial',model,preparation='vacuum',region=str(s)) for s in (1,2,3)]
        t = [r['clock'] for r in rows[0]]
        image = ax.imshow([[r['trace_distance'] for r in series] for series in rows],origin='lower',
            vmin=0.,vmax=1.,extent=(t[0],t[-1],.5,3.5),aspect='auto',cmap='viridis',interpolation='nearest')
        ax.set(title=model,xlabel='Physical clock τ',ylabel='Cell',yticks=(1,2,3))
    f.colorbar(image,ax=aa,label='Single-cell trace distance',fraction=.03,pad=.025)
    return f


def operators(data):
    f,(a,b) = canvas('Operator growth and accessible information on two cells')
    for model,c in zip(('engineered','spatial SYK','quadratic RMS'),COLORS):
        rows = pick(data,'growth',model=model,strength=TAGS[model])
        x = [r['clock'] for r in rows]
        a.plot(x,[r['mean_degree'] for r in rows],color=c,label=model)
        b.plot(x,[r['output_distance'] for r in rows],color=c,label=model)
        b.plot(x,[r['touches_B'] for r in rows],'--',color=c)
        b.plot(x,[r['inside_B'] for r in rows],':',color=c)
    a.set(xlabel='Physical clock τ',ylabel='Mean Majorana degree',title='Heisenberg encoder observable')
    b.set(xlabel='Physical clock τ',ylabel='Normalized value',
          title='Output trace distance (solid), touches (dashed), inside (dots)')
    a.legend(fontsize=8)
    return f


def safeguards(data):
    f,aa = canvas('Active security under boundary-local operations',3)
    for model,ax,c in zip(NAMES,aa,COLORS):
        curves = [r for r in matched(data,'curves',model,preparation='vacuum') if r['clock']<=2.5]
        r = [x for x in matched(data,'active',model,preparation='vacuum') if x['clock']<=2.5]
        ctimes = sorted({z['clock'] for z in r})
        ax.plot([x['clock'] for x in curves],[x['upper'] for x in curves],ls='--',color=COLORS[1],
                label='Rigorous active upper')
        ax.plot([x['clock'] for x in curves],[x['helstrom'] for x in curves],color=COLORS[0],label='Exact sampled passive')
        ax.scatter(ctimes,[max(x['guess'] for x in r if x['clock']==s) for s in ctimes],
                   s=14,color=COLORS[2],label='Tested active lower')
        ax.axhline(.51,ls=':',color=DARK,label='51%')
        cert = matched(data,'nominal',model,preparation='vacuum')[0]['certified']
        ax.axvspan(0.,cert,color=c,alpha=.1)
        ax.set(xlabel='Physical clock τ',ylabel='Guessing probability',title=model,ylim=(.493,1.02))
    aa[0].legend(fontsize=7.1,loc='upper left')
    return f


def robustness(data):
    f,(a,b) = canvas('Held-out performance at the frozen pilot clock')
    scenarios = tuple(dict.fromkeys(r['scenario'] for r in data['robustness']))
    abbreviations = ('Local draw','1% links','10% links','Onsite','Shortcut','Prep. flip','Clock')
    x = np.arange(len(scenarios))
    for j,(model,c) in enumerate(zip(CANDIDATES,COLORS)):
        groups = [pick(data,'robustness',model=model,scenario=z) for z in scenarios]
        m = np.array([np.quantile([r['frozen_guess'] for r in g],[.1,.5,.9]) for g in groups])
        xx = x+(j-1.5)*.145
        a.errorbar(xx,m[:,1],yerr=[m[:,1]-m[:,0],m[:,2]-m[:,1]],color=c,fmt='o',ms=4,capsize=2,label=model)
        a.scatter(xx,[np.median([r['recalibrated'] for r in g]) for g in groups],marker='x',color=c,s=17)
        b.bar(xx,[sum(r['frozen_guess']>=.95 for r in g) for g in groups],.13,color=c,label=model)
    a.axhline(.95,ls=':',color=DARK)
    for ax in (a,b):
        ax.set_xticks(x,abbreviations,rotation=25,ha='right')
    a.set(ylabel='Guessing at frozen schedule',title='Frozen percentiles and recalibrated medians (×)')
    b.set(ylabel='Seeds reaching 95% with frozen policy',ylim=(0,21),title='20 held-out seeds per configuration')
    b.legend(fontsize=7.7,loc='upper right')
    return f


def front(data):
    f,(a,b) = canvas('Physical resources and the empirical Pareto comparison')
    for r,c in zip(data['pareto'],COLORS):
        label = f'{r["model"]}'+(' · front' if r['on_front'] else '')
        a.scatter(r['certified'],r['heldout_frozen_success'],s=85,marker='o' if r['on_front'] else 'x',
                  color=c,label=label)
        b.scatter([],[],color=c,label=r['model'])
        for m in (1,10):
            rows = pick(data,'budget',model=r['model'],copies=m)
            cost = rows[0]['mode_preparations']
            y = [x['calibrated_count'] for x in rows]
            lo,med,hi = np.quantile(y,[.1,.5,.9])
            b.errorbar([cost*(1+.065*CANDIDATES.index(r['model']))],[med],yerr=[[med-lo],[hi-med]],
                       fmt='o',ms=5,color=c,capsize=3)
    a.set(xlabel='Certified active hiding time τ',ylabel='Frozen success rate across held-out scenarios',
          title='Matched cost of 12 modes and 4 accessible modes',ylim=(-.035,1.045))
    b.axhline(.95,ls=':',color=DARK)
    b.set(xscale='log',xlabel='Complex-mode preparations',ylabel='Calibrated occupation-count guessing',
          title='One or ten independent physical preparations')
    b.set_xticks((12,120),('12 · 1 copy','120 · 10 copies'))
    b.xaxis.set_minor_formatter(NullFormatter())
    a.legend(fontsize=7.5,loc='best')
    b.legend(fontsize=7.5,loc='best')
    return f


def num(x,digits=5):
    return '—' if x is None else f'{x:.{digits}g}'


def report(output,data,figures):
    n = data['nominal']
    ref = matched(data,'nominal','engineered',preparation='vacuum')[0]
    weak = pick(data,'nominal',model='SYK weak follow-up',preparation='vacuum')[0]
    syk = matched(data,'nominal','spatial SYK',preparation='vacuum')[0]
    hybrid = matched(data,'nominal','hybrid interior',preparation='vacuum')[0]
    qm = matched(data,'nominal','quadratic RMS',preparation='vacuum')[0]
    qn = pick(data,'nominal',model='quadratic norm',majoranas_per_cell=8,length=3,preparation='vacuum')[0]
    nominal = (ref,weak,syk,hybrid,qm,qn)
    probe = min((r for r in matched(data,'active','engineered',preparation='vacuum') if r['guess']>.51),
                key=lambda r:r['clock'])
    lines = [
        '# Experiment 019 — Spatial SYK versus quadratic physical delayed release',
        '',
        f'**Weak genuine local SYK interaction permits single-preparation release.** The three-cell, eight-Majorana-per-cell, all-cell arm at λ={weak["strength"]:g} reaches {100*weak["peak_frozen"]:.3f}% with the unchanged occupation decoder. The interior-only arm at λ={hybrid["strength"]:g} reaches {100*hybrid["peak_frozen"]:.3f}%. The matched quadratic reference reaches 100% and has the longer rigorous active hiding interval. Stronger full-chain local disorder degrades even the optimal accessible snapshot. These results support engineered quadratic transport as the default for transferring a larger secret under the tested physical assumptions.',
        '',
        '## Architecture, resources and preparation',
        '',
        'Each physical subsystem contains complete fermionic modes. The only transport terms hop matching rails between adjacent cells. Their two-cell operator norm is 2|Jₗ| over the full Fock space, which includes every state accessible after a physical intervention. All connected principal arms use maximum norm one. The uniform and engineered profiles coincide at two and three cells. Four six-Majorana cells supply a separate spatial comparison where the edge profiles differ. The receiver can measure the full even algebra of the last cell, including spectator modes, and keep private memory. All complex modes count toward the preparation cost.',
        '',
        'Local quartics use the repository convention χ²=1/2, real Gaussian coefficients of variance 6/n³ before normalization, and local independent seeded disorder. The centered RMS of each selected quartic is one before applying λ. The quadratic disorder arm matches centered RMS on each cell. A second arm matches the full local operator norm instead. Both keep the intercell links fixed. The resource table separately gives full and parity-sector dimensions, actual edge norms, total Hamiltonian RMS, and a centered total-norm upper bound.',
        '',
        'The vacuum encoding occupies one of the first cell’s rails. The filled encoding adds a common product occupation background. With spectator modes present, mode 2 is occupied in every cell. For four-Majorana cells the other cells instead start with rail 0 occupied. The hypotheses differ by an even local rail exchange and preserve the same global parity in both preparations. The numerical tests verify the initially equal complement using independent signed fermionic reductions. There is no globally entangled reference state in this experiment.',
        '',
        '| Majoranas per cell | Max relative residual after a local quadratic fit in fixed parity | Interpretation |',
        '|---:|---:|---|',
    ]
    for m,label in ((4,'Quartic is a parity-sector scalar'),(6,'Hodge-dual to bilinears within fixed local parity'),
                    (8,'Quartics retain genuinely nonquadratic terms within fixed local parity')):
        r = pick(data,'sectors',majoranas_per_cell=m)
        lines.append(f'| {m} | {num(max(x["quadratic_projection_residual"] for x in r))} | {label} |')
    lines.extend([
        '',
        'Links exchange local parity, so a quadratic representation within each six-Majorana sector does not make the full chain globally quadratic. The eight-Majorana pilot has nonzero number-changing onsite action in both preparations. In the weak all-cell SYK run the maximum honest weight outside the initial total-number sector is '
        f'{100*weak["max_outside_initial_number"]:.3f}%. Thus the interaction actually acts on the prepared state. The finite-cell results alone do not establish generic SYK scrambling. [SYK background](https://arxiv.org/abs/1604.07818)',
        '',
        '## Honest release and active certificates',
        '',
        '| Three 8-Majorana cells, vacuum | λ | Frozen occupation peak | Helstrom peak | Passive 51% bracket or exact | 95% clock / window width | Certified active time | First tested active >51% |',
        '|---|---:|---:|---:|---|---|---:|---:|',
    ])
    for r in nominal:
        P = num(r['passive_exact']) if r.get('passive_exact') is not None else f'{num(r["passive_lower"])}–{num(r["passive_upper"])}'
        lines.append(f'| {r["model"]} | {num(r["strength"])} | {num(r["peak_frozen"])} | {num(r["peak_helstrom"])} | {P} | '
                     f'{num(r["first_95"])} / {num(r["window_95"])} | {num(r["certified"])} | {num(r.get("first_active_detected"))} |')
    lines.extend([
        '',
        'The fixed occupation decoder reports logical rails or erasure, with an unbiased guess on erasure. It keeps the spectators unmeasured. The separate fully accessible Helstrom distinguishes the actual output hypotheses at each time. The curve files give a fixed parity effect, a pilot-trained even effect, and optimal pilot choices of individual degree-two and degree-four observables. These measurements remain local and frozen after calibration. Where conclusive outcomes can be wrong, repeated counts use the exact trinomial likelihood and their extra mode-preparation costs. The ten-copy result is a recalibrated accessibility check, distinct from the frozen one-preparation protocol.',
        '',
        f'For the vacuum engineered reference the certified active lock ratio is {num(ref["R_cert"])} and the exact passive ratio is {num(ref["R_pass"])}. For the weak all-cell SYK and interior-only hybrid the certified ratios are {num(weak["R_cert"])} and {num(hybrid["R_cert"])}. Their passive ratios use the lower endpoint of a numerical bracket and the report provides the upper endpoint in the raw data. No ratio is assigned if 95% never occurs. Sampled contiguous windows can miss narrower excursions and certify neither between-sample correctness nor the earliest possible active breach.',
        '',
        'The 017 bound is continuous and permits arbitrary physical boundary controls, adaptivity, and joint boundaries across independent copies. The stronger 018 result applies directly to the vacuum quadratic transport. The random number-changing quadratic arms, filled background and genuine quartics require the general argument. For the vacuum interacting arms the existing 017 additive Duhamel result compares the full evolution to the quadratic reference. Subtracting a scalar from the onsite sum preserves its action on observables. Since onsite terms are disjoint, its half spectral width is the sum of local half widths. The correction is 2τ times that sum, with an off-graph contribution when present. The experiment takes the better of this corrected bound and the general edge certificate. At the primary interacting shortlist strengths the better endpoint is still the general 017 endpoint. [Experiment 017 locality proof](experiment_017_theorem.md) · [Experiment 018 quadratic bound](experiment_018_analytic_derivation.md)',
        '',
        f'The quadratic benchmark itself has an active–passive gap. A {probe["strategy"]} strategy achieves {100*probe["guess"]:.4f}% at τ={num(probe["clock"])}, before its exact passive crossing at τ={num(ref["passive_exact"])}. This remains above the elapsed time through which the analytic upper certifies hiding.',
        '',
        'The active tests retain the conditional quantum states of the measurement history and the coherent probe’s ancilla. They include occupation, adaptive projective-and-parity instruments and even boundary pulses. The boundary operations are instantaneous in the simulation and the elapsed clock counts protected drift. Each tested strategy supplies a lower bound on the optimized adversary. The full physical pad starts at dimension four and grows to sixteen. The unrestricted finite-slot SDP was outside the chosen scope. The analytic bounds hold independently of that optimization. Earlier or equal sampled breaches do not establish equality of the true active hiding time.',
        '',
        '## Transport, decoding loss and coherent refocusing',
        '',
        f'At λ=0.25 the all-cell SYK, RMS-matched quadratic and norm-matched quadratic peak Helstrom successes are '
        f'{num(syk["peak_helstrom"])}, {num(qm["peak_helstrom"])} and {num(qn["peak_helstrom"])}. The frozen occupation readout also leaves an additional gap. A weaker optimal output signal accounts for part of the lost peak. Matching local RMS and the physical edges can leave different onsite operator norms. The separate norm arm matches those full onsite norms and still shows reduced refocusing.',
        '',
        f'The pilot global target-overlap diagnostic at the declared clock is {num(ref["global_refocus_at_nominal"])} for quadratic, '
        f'{num(hybrid["global_refocus_at_nominal"])} for interior-only and {num(syk["global_refocus_at_nominal"])} for all-cell λ=0.25. The cell-and-pair trace distances, entropy and input–output mutual information quantify alternative locations of information. The local Hilbert–Schmidt fraction separates accessible state weight from Heisenberg operator growth. Exact Clifford expansions on two eight-Majorana cells distinguish words touching the output from words supported wholly inside it. Matching within a run and varying λ support a refocusing interpretation. Those overlaps alone cannot separate destructive spectral interference from changes in the spectral support of the target. [Operator-size background](https://arxiv.org/abs/1802.02633)',
        '',
        '| Four cells of six Majoranas, vacuum | Peak fixed guessing | Ideal-target overlap at nominal clock | 95% window width |',
        '|---|---:|---:|---:|',
    ])
    for model in ('engineered','uniform','hybrid all','hybrid interior','hybrid selected'):
        strength = .25 if model.startswith('hybrid') else 0.
        r = pick(data,'nominal',model=model,length=4,majoranas_per_cell=6,strength=strength,preparation='vacuum')[0]
        lines.append(f'| {model} | {num(r["peak_frozen"])} | {num(r["global_refocus_at_nominal"])} | {num(r["window_95"])} |')
    lines.extend([
        '',
        'The four-cell geometry separates the uniform and engineered edge profiles. Within the engineered geometry, limiting the local disorder to a single interior cell preserves more of the target overlap. This comparison changes the number of interacting cells as well as their location, while preserving their per-cell RMS. It does not independently isolate the placement effect at equal total onsite strength.',
        '',
        '## Held-out robustness and resource tradeoffs',
        '',
        'The predeclared shortlist contains engineered quadratic, all-cell λ=0.25 SYK and interior-only λ=0.10. The all-cell λ=0.05 follow-up was selected after seeing seed 7 and before evaluating this follow-up on the held-out seeds. All four use the same fixed pilot clock search range and freeze their own occupation maximum. The table gives trials reaching the 95% target with the frozen protocol. The nominal clock can differ between profiles. Clock uncertainty averages five fixed offsets from −5% to +5% of the common nominal PST time, with the worst of the five recorded separately. Perturbation cases share reproducible seeds. Recalibration, physical rescheduling and their combination are separately recorded. The proportions describe this finite ensemble.',
        '',
        '| Model | Local draws | 1% links | 10% links | Onsite | Shortcut | Preparation | Clock | Local-draw mean frozen / recalibrated |',
        '|---|---:|---:|---:|---:|---:|---:|---:|---|',
    ])
    scenarios = tuple(dict.fromkeys(r['scenario'] for r in data['robustness']))
    for model in CANDIDATES:
        groups = [pick(data,'robustness',model=model,scenario=z) for z in scenarios]
        trials = [f'{sum(r["frozen_guess"]>=.95 for r in rows)}/{len(rows)}' for rows in groups]
        average = [num(np.mean([r[k] for r in groups[0]])) for k in ('frozen_guess','recalibrated')]
        lines.append(f'| {model} | {" | ".join(trials)} | {" / ".join(average)} |')
    lines.extend([
        '',
        'For connected cases the generic bound uses the worst declared per-link envelopes and the known full shortcut norm, independently of onsite strength or seed. The sharper corrected quadratic calculation uses the known local terms for each realization and the declared field envelope. Site occupation flips are mixtures of the same local preparations and need no new interface. A clock-error perturbation changes honest readout timing and does not accelerate the device. Full protection cannot be inferred from release robustness. The negative controls remove a protected cut, introduce a shortcut, or exceed the protected link cap. The two disconnected controls remain hidden throughout the checked times.',
        '',
        '| Matched shortlist | Certified time with weak shortcut | Fraction of nominal certificate retained | Tested breach on common clocks | Pareto front |',
        '|---|---:|---:|---:|---|',
    ])
    for r in data['pareto']:
        lines.append(f'| {r["model"]} | {num(r["parasitic_absolute"])} | {num(r["worst_parasitic_retention"])} | '
                     f'{num(r["first_active_detected_lower"])} | {"Yes" if r["on_front"] else "No"} |')
    lines.extend([
        '',
        'The Pareto calculation uses separate objectives for certified duration and ratio, conservatively estimated passive ratio, the first tested active breach, peak and window, held-out frozen success, cost, accessible modes, and fractional certificate retention. A missing release contributes zero to functionality objectives and stays undefined in timing tables. Fractional retention can favor an architecture with a shorter baseline certificate. The absolute corrected times above expose that distinction. A point on this empirical front is not a proof of better active resistance. None of the tested interacting configurations exceeds the quadratic certificate under matched access and resource caps.',
        '',
        '## QET and the next architecture',
        '',
        'The spatial channel transfers information by natural evolution. Its Hamiltonian does not itself realize measurement-and-feedforward QET. A small Bob-only readout compares conditional rotations, zero rotation, the same rotation without feedback, and a measurement of local onsite energy. These conditions supply no message from Alice and hence add no communications interface. They do not demonstrate a QET advantage over ordinary local decoding. An externally supplied, bit-correlated Alice outcome would require a separate security proof.',
        '',
        '| Bob-only readout at the pilot clock | Conditional rotation | Zero rotation | No feedback | Onsite energy | Helstrom |',
        '|---|---:|---:|---:|---:|---:|',
    ])
    for r in data['readout']:
        values = [num(r[k]) for k in ('feedback','zero_rotation','no_feedback','energy','helstrom')]
        lines.append(f'| {r["model"]} | {" | ".join(values)} |')
    lines.extend([
        '',
        'The quadratic certificate advantage is a proven difference between upper bounds for two specified physical models. Nominal and held-out readout favor engineered transport, which is a separate physical performance result. The tests leave a gap between active upper and lower bounds and do not establish an actual security ordering. Interior-only SYK retains viable release under several studied perturbations, but provides no demonstrated improvement in absolute certified hiding or preparation cost. Experiment 020 should start with the engineered reference for transferring a multi-bit payload or preimage and carry over the explicit per-link, access, and preparation assumptions. An interacting alternative would first need a concrete robustness or resource gain under those conditions.',
        '',
        '## Reproducibility',
        '',
        'Run `python -m experiments.experiment_019_spatial_syk` and run `python -m unittest discover -q` for the full suite. The metadata record seeds, grids, tolerances, exposure assumptions and runtime. Sparse full Fock evolution stops at dimension 4096. Four cells with eight Majoranas each were outside that limit. The archived 017 and 018 endpoints were independently reproduced. No previous outputs were overwritten.',
        '',
        '[Metadata](experiment_019_metadata.json) · [Nominal sweep](experiment_019_nominal.csv) · [Resource accounting](experiment_019_resources.csv) · [Active strategies](experiment_019_active.csv) · [Held-out trials](experiment_019_robustness.csv) · [Pareto data](experiment_019_pareto.csv)',
        '',
    ])
    lines.extend(f'- [{title} (PDF)](experiment_019_figures/{name}.pdf) · [PNG](experiment_019_figures/{name}.png)'
                 for name,title in figures)
    (output/'experiment_019_report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')


def publish(output,data):
    directory = output/'experiment_019_figures'
    directory.mkdir(exist_ok=True)
    jobs = (('01_architecture','Spatial SYK architecture',architecture),
            ('02_interaction','Interaction-strength dependence',strength),
            ('03_comparison','Matched dynamical comparison',comparison),
            ('04_propagation','Spatial propagation',propagation),
            ('05_operators','Operator structure and accessibility',operators),
            ('06_active','Active certificates and tested attacks',safeguards),
            ('07_robustness','Held-out disorder robustness',robustness),
            ('08_pareto','Resource and security Pareto front',front))
    names,figures = [],[]
    with plt.rc_context({'font.size':9.,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}):
        for name,title,draw in jobs:
            fig = draw(data)
            for extension in ('pdf','png'):
                file = f'{name}.{extension}'
                fig.savefig(directory/file,dpi=300,facecolor='white')
                names.append(f'{directory.name}/{file}')
            plt.close(fig)
            figures.append((name,title))
    report(output,data,figures)
    return names
