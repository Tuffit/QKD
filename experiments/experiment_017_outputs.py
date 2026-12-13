"""Vector figures and a numerical report kept separate from the proof."""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np

from experiments.experiment_017_locality_bound import BUDGETS, G, P_HIDE, P_RELEASE, delta, endpoint, p_guess


BLUE = '#156082'
TEAL = '#158378'
RED = '#A4403B'
DARK = '#263746'
PALETTE = ('#156082','#158378','#A4403B','#876398','#C37830','#667E43','#566879')


def select(data,table,**keys):
    return [r for r in data[table] if all(r.get(k)==v for k,v in keys.items())]


def setup(title,panels=2):
    fig,axes = plt.subplots(1,panels,figsize=(10.5,4.25),layout='constrained',squeeze=False)
    fig.suptitle(title,fontweight='bold')
    for a in axes.flat:
        a.grid(axis='y',alpha=.30,linewidth=.65)
        a.set_axisbelow(True)
    return fig,axes[0]


def architecture(data):
    fig,ax = plt.subplots(figsize=(10.5,4.45),layout='constrained')
    ax.set(xlim=(0,10),ylim=(0,4.3))
    ax.set_axis_off()
    ax.set_title('Protected locality and the receiver interface',fontweight='bold',pad=12)
    cells = [(0.36,1.55,1.45,BLUE,'A · site 1','bit encoded locally'),
             (2.16,1.55,1.32,TEAL,'Site 2','protected'),
             (4.12,1.55,1.32,TEAL,'Site L−1','protected'),
             (5.93,1.55,1.43,RED,'B · site L','receiver access'),
             (7.92,1.55,1.70,DARK,'Bob’s device','ancillas and records')]
    for left,bottom,width,color,title,detail in cells:
        box = FancyBboxPatch((left,bottom),width,1.10,boxstyle='round,pad=.05,rounding_size=.09',
                             edgecolor=color,facecolor=color,alpha=.94)
        ax.add_patch(box)
        ax.text(left+width/2,2.20,title,ha='center',color='white',fontweight='bold')
        ax.text(left+width/2,1.88,detail,ha='center',color='white',fontsize=8)
    for x1,x2,text in [(1.84,2.14,'g₁'),(3.52,4.09,'…'),(5.48,5.90,'gₗ₋₁'),(7.42,7.89,'local')]:
        ax.plot([x1,x2],[2.1,2.1],color=DARK,lw=1.25)
        ax.text((x1+x2)/2,2.26,text,ha='center',fontsize=8)
    for x1,x2,y,c in ((.36,7.36,3.03,TEAL),(5.93,9.62,1.12,RED)):
        ax.plot([x1,x2],[y,y],color=c,lw=1.25)
        ax.plot([x1,x1],[y-.08,y+.08],color=c,lw=1.25)
        ax.plot([x2,x2],[y-.08,y+.08],color=c,lw=1.25)
    ax.text(3.86,3.23,'Protected interaction graph · each link has a calibrated norm cap',ha='center',color=TEAL)
    ax.text(7.77,.89,'Allowed · local instruments, coherent memory and adaptive controls',ha='center',color=RED)
    ax.text(.36,.37,'Outside the model · bulk access, shortcut links, global acceleration, secret-dependent side channels',
            ha='left',color=DARK)
    return fig


def active_figure(data):
    fig,axes = setup('Passive and active decoding before the first release')
    chosen = ('passive','single projective','two adaptive interventions','coherent parity probe','midpoint unitary')
    for model,ax in zip(('spin','fermion dual rail'),axes):
        d = 2
        t = np.linspace(0.,.58,200)
        ax.plot(t,p_guess(delta(t,(G,)*d)),lw=2.2,color=RED,label='Analytic active upper')
        for strategy,color,mark in zip(chosen,PALETTE,('','o','^','s','d')):
            series = select(data,'active',model=model,length=3,strategy=strategy)
            series = [r for r in series if r['clock']<=t[-1]]
            if strategy=='passive':
                series = [r for r in select(data,'passive',model=model,length=3) if r['clock']<=t[-1]]
            ax.plot([r['clock'] for r in series],[r['guess'] for r in series],lw=1.2,marker=mark,ms=4,
                    color=color,label=strategy)
        if model=='spin':
            slot = [r for r in select(data,'process',model='spin',length=3) if r['clock']<=t[-1] and r['clock']>0.]
            ax.scatter([r['clock'] for r in slot],[p_guess(r['dual_upper']) for r in slot],
                       marker='x',color=DARK,label='One-slot SDP upper')
        ax.axhline(P_HIDE,color='#627580',ls=':',label='51% threshold')
        ax.axvline(endpoint(d,1),color=RED,ls=':',alpha=.5)
        ax.set(title=f'{model.capitalize()} · 3 sites',xlabel='Elapsed time (gt/ℏ)',
               ylabel='Equal-prior guessing probability',ylim=(.498,.68))
    axes[0].legend(fontsize=7.2,ncol=2,loc='upper left')
    return fig


def distance_figure(data):
    fig,(ax,) = setup('Certified hiding duration under matched link norms',1)
    for copies,color in zip(BUDGETS,PALETTE):
        rows = select(data,'certified',copies=copies)
        ax.plot([r['length'] for r in rows],[r['time'] for r in rows],'o-',ms=3,color=color,
                label=f'{copies:,} preparation' if copies==1 else f'{copies:,} preparations')
    ax.set(xlabel='Physical chain length L',ylabel='Certified 51% hiding time (gt/ℏ)',xlim=(2,25))
    ax.legend(ncol=2,fontsize=8)
    return fig


def composition_figure(data):
    fig,(ax,bx) = setup('Composition with a joint receiver interface')
    t = np.linspace(0.,.34,300)
    d = 3
    for copies,color in zip(BUDGETS,PALETTE):
        label = f'{copies:,} preparation' if copies==1 else f'{copies:,} preparations'
        ax.plot(t,p_guess(delta(t,(G,)*d,copies)),color=color,label=label)
    ax.axhline(P_HIDE,ls=':',color=DARK)
    ax.set(title='Analytic hybrid · 4 sites per chain',xlabel='Elapsed time (gt/ℏ)',
           ylabel='Active guessing upper bound')
    ax.legend(fontsize=7.7,loc='upper left')
    d = 2
    t = np.linspace(0.,1.,230)
    bx.plot(t,p_guess(delta(t,(G,)*d,2)),lw=2,color=RED,label='Joint active upper')
    for strategy,color,marker in [('passive',BLUE,'o'),('two adaptive interventions',TEAL,'^'),
                                  ('coherent parity probe','#876398','s')]:
        rows = [r for r in select(data,'composition',length=3,strategy=strategy) if r['clock']<=1.]
        bx.plot([r['clock'] for r in rows],[r['guess'] for r in rows],marker=marker,ms=4,
                color=color,label=strategy)
    bx.axhline(P_HIDE,ls=':',color=DARK)
    bx.set(title='Simulated pair · joint boundary control',xlabel='Elapsed time (gt/ℏ)',
           ylabel='Equal-prior guessing probability')
    bx.legend(fontsize=7.7,loc='upper left')
    return fig


def failure_figure(data):
    fig,(ax,bx) = setup('Changing the physical assumptions changes the waiting time')
    controls = ('protected chain','expanded access','shortcut 0.4 J','global acceleration ×3',
                'strengthened terminal link ×5','full access','decoupled middle link')
    for name,color in zip(controls,PALETTE):
        r = [r for r in select(data,'controls',control=name) if r['clock']<=2.4]
        ax.plot([z['clock'] for z in r],[z['guess'] for z in r],label=name,color=color,
                ls='--' if name in ('full access','decoupled middle link') else '-')
    ax.axhline(P_HIDE,ls=':',color=DARK)
    ax.set(title='Access, shortcuts and stronger generators',xlabel='Elapsed time (gt/ℏ)',ylabel='Passive guessing')
    ax.legend(fontsize=7.1,loc='upper left')
    base = [r for r in select(data,'controls',control='protected chain') if r['clock']<=.36]
    bx.plot([r['clock'] for r in base],[p_guess(r['original_theorem_D']) for r in base],
            color=DARK,ls=':',label='Ideal active upper')
    for strength,color in zip((.01,.05,.2),PALETTE):
        r = [r for r in select(data,'controls',control=f'weak nonlocal {strength:g} J') if r['clock']<=.36]
        bx.plot([z['clock'] for z in r],[p_guess(z['corrected_theorem_D']) for z in r],color=color,
                label=f'{strength:g} J · corrected upper')
        bx.plot([z['clock'] for z in r],[z['guess'] for z in r],color=color,lw=1.,ls='--')
    bx.axhline(P_HIDE,ls=':',color='#8e969c')
    bx.set(title='Weak off-graph coupling · dashed curves are passive',xlabel='Elapsed time (gt/ℏ)',
           ylabel='Guessing probability')
    bx.legend(fontsize=7.3,loc='upper left')
    return fig


def release_figure(data):
    fig,axes = setup('Certified early hiding and honest autonomous decoding')
    for model,ax in zip(('spin','fermion dual rail'),axes):
        rows = select(data,'passive',model=model,length=3)
        timing = select(data,'release',model=model,length=3)[0]
        first,end = timing['first_sample_95'],timing['first_window_end']
        cert = timing['certified_active_endpoint']
        ax.plot([r['clock'] for r in rows],[r['theorem_guess'] for r in rows],ls='--',color=RED,
                label='Active upper')
        ax.plot([r['clock'] for r in rows],[r['guess'] for r in rows],color=BLUE,label='Honest optimal snapshot')
        ax.axvspan(0.,cert,color='#C4E3E3',alpha=.9,label='Certified hiding')
        if first is not None:
            ax.axvspan(first,end,color='#F4D6AB',alpha=.72,label='First sampled ≥95% window')
        ax.axhline(P_HIDE,color='#748490',ls=':')
        ax.axhline(P_RELEASE,color='#748490',ls=':')
        ax.set(title=f'{model.capitalize()} · 3 sites',xlabel='Elapsed time (gt/ℏ)',
               ylabel='Equal-prior guessing probability',xlim=(0.,min(8.,(end or 5.)+.5)),ylim=(.49,1.02))
    axes[0].legend(fontsize=7.4,loc='center right')
    return fig


def num(x):
    return '—' if x is None else f'{x:.6g}'


def report(output,data,figures):
    old = data['archive'][0]
    slots = data['process']
    active = data['active']
    joint = data['composition']
    lines = [
        '# Experiment 017 — Active-adversary security under physical locality',
        '',
        '**A protected chain with bounded nearest-neighbor interactions certifies a nonzero hiding interval against arbitrary admissible boundary strategies, including adaptive quantum memory.** The proof gives the factorial distance bound and a hybrid bound for many independent preparations with joint boundary control. It assumes a protected interaction graph, a common lab clock, and no secret-dependent input from outside that graph.',
        '',
        f'The archived Experiment 016 projective intervention is reproduced exactly at seed 7. Its achievable success is **{100*old["reproduced_active"]:.4f}%**, even though the passive collective upper at the same drift time is **{100*old["passive_collective_upper"]:.4f}%**. The elapsed intervention clock {num(old["elapsed"])} is below that experiment’s passive certified endpoint {num(old["old_certified_endpoint"])}. This is a regression of a different architecture and is not constrained by the new chain bound.',
        '',
        '## What enforces the bound',
        '',
        'Alice’s bit changes only the input-site preparation. Bob’s accessible terminal system includes the boundary, all private quantum memory, and all classical records. Local operations, including an arbitrary instrument implemented through dilation, can be absorbed into the boundary description. The common interaction picture preserves the norm and support of each dressed link. Comparing backward observables on consecutive suffixes inserts one time integral and one factor of 2gⱼ/ℏ per link. The norm of the discarded observable supported away from the input is irrelevant because both honest hypotheses have the same reduction there. The proof covers continuous physical time.',
        '',
        'For distance d and uniform g, the certified trace distance of M independent challenges under a joint receiver is bounded by min(1, M(2gt/ℏ)^d/d!). The factor M comes from replacing the input of one register at a time. Grouping all the other registers with the output site leaves each protected path intact. This argument requires the absence of inter-register bulk couplings. The exact 51% endpoint of this certificate is ℏ/(2g) × (0.02 d!/M)^(1/d). Its leading scale at fixed M and large d is ℏd/(2eg). [Complete theorem and proof](experiment_017_theorem.md)',
        '',
        '| Preparations M | 3 sites | 4 sites | 6 sites |',
        '|---:|---:|---:|---:|',
    ]
    for m in BUDGETS:
        times = [num(select(data,'certified',length=L,copies=m)[0]['time']) for L in (3,4,6)]
        lines.append(f'| {m:,} | {" | ".join(times)} |')
    lines.extend([
        '',
        'The table is analytic extrapolation in preparation count. Only a pair of registers was simulated jointly, for spin chains of lengths 2 and 3. Those trials used a parity probe on both boundaries, with adaptive and coherent variants and a joint final output. The early clock proof applies to arbitrarily many copies under the same hybrid and graph assumptions, independently of these finite tests.',
        '',
        '## Numerical systems and adversarial verification',
        '',
        'The spin chains use uniform nearest-neighbor number-conserving XY hopping at g=1 and lengths 2 through 6. Alice encodes vacuum versus a first-site excitation. The fermionic chains use two complex modes per cell, dual-rail preparation with one fermion in the input cell, uniform identical hopping on both rails, and lengths 2 through 4. Each complete inter-cell link has operator norm one, so the hopping rate on each rail is 0.5. The fermion hypotheses have global odd parity, and the Hamiltonian and permitted instruments preserve physical parity. The bit-independent complement is verified at preparation. Fermionic signed reductions of complete physical modes are checked independently of tensor reductions.',
        '',
        'The third model uses two spin modes per cell and the same dual-rail link. A 0.71 onsite exchange and a staggered 0.31 detuning are compared with the same blocks and the same links with onsite dynamics removed. The certified endpoint agrees exactly at each matched length. The passive trajectories differ, demonstrating that internal dynamics can change honest decoding without changing this locality guarantee.',
        '',
        f'The finite attack table contains {len(active):,} one-register records and the composition table contains {len(joint):,} two-register records. The strategies include single projective, two fixed and adaptive projective interventions, a coherent parity probe, and a midpoint unitary. Instruments consume no elapsed time in this mathematical control model. They leave the protected links unchanged. Distinguishability with a classical transcript is evaluated on a direct sum of unnormalized conditional output states. The coherent probe retains the ancilla and its off-diagonal blocks. The erased-record control sums the branches before taking trace distance. All strategies tested satisfy the analytic certificate within tolerance.',
        '',
        f'The {len(slots)} one-slot spin SDPs optimize over an arbitrary intervention with private memory at the midpoint and a terminal decision. The causal normalization is checked on each process. Numerical primal repair uses positive normalization, exact partial-trace rescaling up to roundoff, and clipping the effect between zero and its tester normalization. Dual slack is repaired by identity shifts. The largest repaired primal–dual gap in trace-distance units was **{num(max(r["duality_gap"] for r in slots))}**. These small floating-point gaps enclose a fixed-slot optimum to numerical precision. They do not bound strategies with different slot times or more interventions. The analytic theorem supplies the latter guarantee. [Quantum strategy discrimination](https://arxiv.org/abs/1008.4636)',
        '',
        'An independently propagating matrix-exponential action cross-checks the diagonalized implementation. The exactly solved uniform single-particle path supplies the honest spin and dual-rail comparison. A separate driven check multiplies every link by 0.65 + 0.35 sin(t), evolves each intervention interval in its actual time order, and checks the integrated-envelope certificate against the exact transfer formula and a midpoint intervention. The tracked attainable and analytic values are in separate columns.',
        '',
        '## Negative controls and unintended couplings',
        '',
        '| Four-site spin control | First sampled passive guess above 51% | Peak passive guess through time 8 | Violates ideal-chain certificate at a sampled point |',
        '|---|---:|---:|---|',
    ])
    names = list(dict.fromkeys(r['control'] for r in data['controls']))
    for name in names:
        rows = select(data,'controls',control=name)
        first = next((r['clock'] for r in rows if r['guess']>P_HIDE+1e-12),None)
        peak = max(r['guess'] for r in rows)
        violation = 'Yes' if any(r['violates_original_certificate'] for r in rows) else 'No'
        lines.append(f'| {name} | {num(first)} | {num(peak)} | {violation} |')
    lines.extend([
        '',
        'Full access gives immediate recovery. Expanded access removes a protected cut and gives an earlier sampled threshold crossing. Increasing the terminal link above g changes the first passive threshold crossing, even though it does not violate the loose original certificate at the sampled points. Decoupling the middle link yields exact hiding for the ideal graph and removes the honest release. The shortcut and sped-up dynamics can exceed the old analytic upper because they violate its physical premises.',
        '',
        'For a norm-bounded off-graph perturbation with unchanged access, Duhamel adds at most (2/ℏ) ∫‖K‖∞ to the active trace-distance upper bound. The weak-link trials include 0.001, 0.01, 0.05 and 0.2 J. The 0.2 J shortcut violates the unperturbed guarantee at some sampled clocks while crossing the fixed 51% threshold later than the ideal chain. Relative phase and interference can delay a fixed passive threshold, so earlier leakage relative to the original bound and earlier threshold crossing are different assertions. All corrected bounds hold in these tests.',
        '',
        '## Honest release and the remaining physical requirements',
        '',
        '| System | Sites | Certified active endpoint | Passive 51% crossing | First ≥95% sample | First sampled duration | Conservative ratio | Peak |',
        '|---|---:|---:|---:|---:|---:|---:|---:|',
    ])
    for r in data['release']:
        crossing = num(r.get('passive_crossing'))
        suffix = ' exact' if r.get('passive_crossing_method')=='exact first crossing' else ' bracketed'
        lines.append(f'| {r["model"]} | {r["length"]} | {num(r["certified_active_endpoint"])} | {crossing}{suffix} | '
                     f'{num(r["first_sample_95"])} | {num(r["first_window_duration"])} | '
                     f'{num(r["conservative_ratio"])} | {num(r["peak"])} |')
    lines.extend([
        '',
        'A bracketed passive crossing is a root between the last sampled hidden point and the next sample. It is a numerical timing estimate. Late windows are sampled contiguous runs and do not certify correctness between samples. The ratio divides the continuous active hiding endpoint by the first sampled 95% time. The internal-dynamics controls did not reach 95% by the time-8 horizon. This shows how a nonzero active hiding certificate can coexist with either successful honest release or unsuccessful readout, depending on the dynamics.',
        '',
        'For fermions the proof uses even algebras on disjoint complete physical modes and local even dilations. The lattice calculations validate this instantiation. Applying the theorem to SYK requires an experimentally meaningful decomposition into protected cells, calibrated inter-cell link norms, bounds on parasitic couplings, and an honest decoder operating beyond the certified endpoint. Tightness of the general bound and improved composition remain open. Computational security, complete timed commitment and a relativistic device remain unsupported.',
        '',
        '## Reproduction and data',
        '',
        'Run `python -m experiments.experiment_017_locality_bound` to regenerate the data, report and figures. Run `python -m unittest discover -q` for the full test suite. The run records software versions, tolerances and the archive seed in the metadata. The local chain models are deterministic. Time is reported in gt/ℏ with g=ℏ=1 for the simulations.',
        '',
        '[Metadata](experiment_017_metadata.json) · [Active strategies](experiment_017_active.csv) · [Passive snapshots](experiment_017_passive.csv) · [One-slot optimization](experiment_017_process.csv) · [Composition](experiment_017_composition.csv) · [Negative controls](experiment_017_controls.csv) · [Honest release](experiment_017_release.csv)',
        '',
    ])
    lines.extend(f'- [{title} (PDF)](experiment_017_figures/{name}.pdf) · [PNG](experiment_017_figures/{name}.png)'
                 for name,title in figures)
    (output/'experiment_017_report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')


def publish(output,data):
    folder = output/'experiment_017_figures'
    folder.mkdir(exist_ok=True)
    figures = []
    files = []
    work = (('01_architecture','Physical architecture',architecture),
            ('02_active','Passive and active distinguishability',active_figure),
            ('03_distance','Certified hiding versus distance',distance_figure),
            ('04_composition','Composition and preparation budget',composition_figure),
            ('05_negative_controls','Failure of physical assumptions',failure_figure),
            ('06_honest_release','Hiding and honest release',release_figure))
    with plt.rc_context({'font.size':9.2,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}):
        for name,title,draw in work:
            fig = draw(data)
            for ext in ('pdf','png'):
                filename = f'{name}.{ext}'
                fig.savefig(folder/filename,dpi=300,facecolor='white')
                files.append(f'{folder.name}/{filename}')
            plt.close(fig)
            figures.append((name,title))
    report(output,data,figures)
    return files
