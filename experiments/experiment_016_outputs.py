"""Publication figures and research report for Experiment 016."""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np


PROFILES = {'009_opposite_b01':'009 encoding · 100,000 preparations',
            '015_matched_support':'015 pad · 1,000 preparations'}
COLORS = {'quadratic':'#12647C','SYK':'#A23D38'}
MATCH = 'fixed_link_rms'
STYLES = ('#435462','#137890','#D26342','#316A36','#9065A3','#D29828')


def pick(data, table, **criteria):
    return [x for x in data[table] if all(x.get(k)==v for k,v in criteria.items())]


def profiles(data, table, p, **criteria):
    return pick(data,table,profile=p,normalization=MATCH,seed=7,**criteria)


def graph(title, vertical=False):
    fig,axes = plt.subplots(2 if vertical else 1,2,figsize=(10.5,7.1 if vertical else 4.2),
                           layout='constrained',squeeze=False)
    fig.suptitle(title,fontweight='bold')
    for ax in axes.flat:
        ax.grid(axis='y',linewidth=.6,alpha=.35)
        ax.set_axisbelow(True)
    return fig,axes


def show_access(data):
    fig,axes = graph('Guessing from an enlarged even algebra at preparation')
    for (p,title),ax in zip(PROFILES.items(),axes.flat):
        for family,color in COLORS.items():
            r = profiles(data,'access',p,family=family,clock=0.)
            rows = [q for q in r if q['copies']==(100000 if p.startswith('009') else 1000)]
            sizes = sorted({q['extra_majoranas'] for q in rows})
            low = [max(q['budget_achievable'] for q in rows if q['extra_majoranas']==s) for s in sizes]
            high = [max(q['budget_upper'] for q in rows if q['extra_majoranas']==s) for s in sizes]
            if family=='quadratic':
                ax.fill_between(sizes,np.maximum.accumulate(low),np.maximum.accumulate(high),
                                color=color,alpha=.15,label='IID collective bounds')
                ax.plot(sizes,np.maximum.accumulate(low),'o-',color=color,label='Best tested achievement')
            single = [max(q['one_copy'] for q in rows if q['extra_majoranas']==s) for s in sizes]
            if family=='SYK':
                ax.plot(sizes,np.maximum.accumulate(single),'s--',color='#A23D38',label='Best exact one-copy')
        ax.axhline(.51,color='#54646c',ls=':',label='Hiding target')
        ax.set(title=title,xlabel='Maximum Majoranas added to the pad',ylabel='Guessing probability',ylim=(.485,1.02))
        ax.legend(fontsize=8,loc='lower right')
    return fig


def show_active(data):
    fig,axes = graph('Restricted interventions before the passive hiding endpoint',True)
    for (p,title),row in zip(PROFILES.items(),axes):
        for family,ax in zip(COLORS,row):
            series = profiles(data,'active',p,family=family)
            for s,style in zip(dict.fromkeys(r['strategy'] for r in series),STYLES):
                r = sorted((x for x in series if x['strategy']==s and
                            x['elapsed_with_hardware']<=x['passive_lock']+1e-12),key=lambda x:x['clock'])
                ax.plot([x['fraction_of_lock'] for x in r],[x['budget_success'] for x in r],
                        'o-',ms=3,color=style,label=s)
            ax.axhline(.51,ls=':',color='#484848')
            ax.set(title=f'{title} · {family}',xlabel='Ideal intervention horizon / certified endpoint',
                   ylabel='Achieved guessing probability')
    axes[0,0].legend(fontsize=7.5,ncol=2)
    return fig


def show_effects(data):
    fig,axes = graph('Commitment-time release effects',True)
    for (p,title),row in zip(PROFILES.items(),axes):
        for family,ax in zip(COLORS,row):
            r = profiles(data,'effects',p,family=family,clock=0.)[0]
            degrees = list(range(2,17,2))
            ax.bar(degrees,[max(1e-19,r[f'degree_{k}']) for k in degrees],color=COLORS[family],width=1.35)
            ax.set(yscale='log',ylim=(1e-19,1.2),xticks=degrees,
                   title=f'{title} · {family}',xlabel='Majorana degree',ylabel='Nonidentity weight')
            ax.text(.43,.90,f'Pad touch {r["touching_pad"]:.2%}\nPad only {r["entirely_in_pad"]:.2%}',
                    transform=ax.transAxes,va='top',fontsize=8)
    return fig


def show_approximations(data):
    fig,axes = graph('Accuracy of approximate early effects')
    series = {'degree at most':'o','top ':'s','global pullback':'*','pad projection':'X',
              'strongest global':'D','strongest pad':'v'}
    for (p,title),ax in zip(PROFILES.items(),axes.flat):
        for family,color in COLORS.items():
            for prefix,symbol in series.items():
                rows = [r for r in profiles(data,'approximations',p,family=family,clock=0.)
                        if r['strategy'].startswith(prefix)]
                ax.scatter([r['terms'] for r in rows],[r['budget_refitted'] for r in rows],
                           marker=symbol,color=color,alpha=.8,s=35 if symbol!='*' else 70)
            ax.scatter([],[],marker='o',color=color,label=family)
        for prefix,symbol in series.items():
            ax.scatter([],[],marker=symbol,color='#657379',label=prefix.strip())
        ax.axhline(.95,color='#555555',ls=':')
        ax.set(title=title,xscale='log',xlabel='Number of retained Clifford terms',ylabel='Achieved guessing probability',
               ylim=(.48,1.035))
    axes[0,1].legend(fontsize=7,ncol=2,loc='best')
    return fig


def show_flo(data):
    fig,axes = graph('Quadratic circuit compilation across system sizes')
    rows = pick(data,'flo',profile='size-control: opposite b01',seed=7,normalization=MATCH,
                requested_unitary_precision=1e-4,control_strength=10.)
    ax,bx = axes.flat
    for n,style in zip((8,12,16),STYLES):
        points = sorted((r for r in rows if r['majoranas']==n),key=lambda r:r['target'])
        t = [r['target'] for r in points]
        ax.plot(t,[r['gates'] for r in points],'o-',color=style,label=f'{n} Majoranas, gates')
        ax.plot(t,[r['depth'] for r in points],'s--',color=style,label=f'{n} Majoranas, depth')
        bx.plot(t,[r['pulse_time'] for r in points],'o-',color=style,label=f'{n} Majoranas')
    ax.set(xlabel='Target evolution time',ylabel='Adjacent pulses or layer depth')
    bx.plot((.5,16),(.5,16),':',color='#4D5358',label='Natural waiting time')
    bx.set(xlabel='Target evolution time',ylabel='Compiled pulse time',yscale='log',xscale='log')
    for item in (ax,bx):
        item.legend(fontsize=7.5)
    return fig


def show_shortcuts(data):
    fig,axes = graph('Interacting SYK product formulas with the frozen decoder')
    for (p,title),ax in zip(PROFILES.items(),axes.flat):
        rows = profiles(data,'shortcuts',p,family='SYK')
        for method,color in zip(('lie','symmetric'),STYLES):
            r = [x for x in rows if x['strategy']==method]
            ax.plot([x['gates'] for x in r],[x['budget_success'] for x in r],'o-',label=method,color=color)
        q = next(x for x in rows if x['strategy'].startswith('exact'))
        ax.axhline(q['budget_success'],color='#A23D38',ls='--',label='Exact evolution benchmark')
        ax.axhline(.95,color='#535b60',ls=':',label='Release threshold')
        ax.set(title=title,xscale='log',xlabel='Global Pauli-word rotation primitives',
               ylabel='Frozen decision success',ylim=(.4,1.02))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.legend(fontsize=7.5)
    return fig


def show_waiting(data):
    fig,axes = graph('Elapsed recovery cost under explicit pulse assumptions')
    for (p,title),ax in zip(PROFILES.items(),axes.flat):
        for family,color in COLORS.items():
            base = profiles(data,'baseline',p,family=family)[0]
            ax.scatter(base['T_unlock'],.95,marker='X',s=45,color=color,
                       label=f'{family} natural')
            c = profiles(data,'controls',p,family=family,strategy='uniform global rescale')
            c = [r for r in c if r['scale']>1.]
            ax.scatter([r['clock'] for r in c],[r['budget_success'] for r in c],
                       facecolors='none',edgecolors=color,marker='o',s=35)
        f = profiles(data,'flo',p,requested_unitary_precision=1e-4)
        ax.scatter([r['pulse_time'] for r in f],[r['budget_success'] for r in f],
                   marker='s',color=COLORS['quadratic'],label='FLO, 0.1–10 J')
        s = [r for r in profiles(data,'shortcuts',p,family='SYK') if r['strategy'] in ('lie','symmetric')]
        ax.scatter([r['serial_pulse_time'] for r in s],[r['budget_success'] for r in s],
                   marker='^',facecolors='none',edgecolors=COLORS['SYK'],label='SYK serial, 10 J')
        word = max(r['budget_refitted'] for r in profiles(data,'approximations',p,clock=0.)
                   if r['strategy'].startswith('strongest global'))
        ax.scatter([np.pi/20+.02],[word],marker='D',c='#316A36',label='Direct native parity at 10 J')
        ax.scatter([],[],marker='o',facecolors='none',edgecolors='#777777',label='Global rescale ×2 or ×4')
        ax.axhline(.95,ls=':',color='#555555')
        ax.set(title=title,xscale='log',xlabel='Elapsed control time, excluding final readout',ylabel='Success probability')
        ax.legend(fontsize=7.5,loc='lower right')
    return fig


def show_robustness(data):
    fig,axes = graph('Twenty held-out disorders and finite-size simulation error',True)
    for (p,title),(ax,bx) in zip(PROFILES.items(),axes):
        series = pick(data,'robustness',profile=p,normalization=MATCH,comparison='active')
        names = ('passive','single projective','adaptive projective','coherent parity probe','bounded local 1 J')
        for j,(family,color) in enumerate(COLORS.items()):
            rows = [next(r for r in series if r['strategy']==s and r['family']==family) for s in names]
            values = np.array([r['mean'] for r in rows])
            ax.errorbar(np.arange(len(names))+(j-.5)*.18,values,
                        yerr=[np.maximum(0.,values-[r['lo'] for r in rows]),
                              np.maximum(0.,[r['hi'] for r in rows]-values)],fmt='o',capsize=3,color=color,label=family)
        ax.axhline(.51,ls=':',color='#535b60')
        ax.set(title=title,xlabel='Local strategy at 75% of the sampled lock endpoint',
               ylabel='Mean achieved guessing')
        ax.set_xticks(range(len(names)),('Passive','Single','Adaptive','Coherent','Bounded'))
        ax.legend(fontsize=8)
        target = 2. if p.startswith('009') else 8.
        for method,color in zip(('lie','symmetric'),STYLES):
            sub = pick(data,'shortcuts',profile='size-control: opposite b01',normalization=MATCH,target=target,
                       strategy=method,steps=8)
            bx.plot((8,12,16),[np.median([r['state_error'] for r in sub if r['majoranas']==n]) for n in (8,12,16)],
                    'o-',color=color,label=method)
        bx.set(title=f'SYK size control at target {target:g}',xlabel='Total Majoranas',xticks=(8,12,16),
               ylabel='Median worst input state error',yscale='log')
        bx.legend(fontsize=8)
    return fig


def num(x):
    return '—' if x is None else f'{x:.6g}'


def report(output,data,figures):
    archive = {r['model']:r for r in data['archive']}
    q,s = (archive[n] for n in ('quadratic_Majorana','interacting_SYK'))
    lines = [
        '# Experiment 016 — Adversarial early decoding and fast-forwarding',
        '',
        'Both encodings are already perfectly distinguishable with full access at preparation, to numerical precision. At seed 7, adding one appropriate Majorana to the four-Majorana pad defeats the 51% hiding target under both protocols. Some restricted interventions also exceed the passive bound before the certified endpoint for SYK. The measured waiting time depends on custody, the allowed operations and the decoder.',
        '',
        '## Passive replay and separate protocol profiles',
        '',
        f'The original Experiment 009 gives lock ratios of **{num(q["R_lock"])}** for quadratic dynamics and **{num(s["R_lock"])}** for SYK. The certified passive prefix ratios are {num(q["R_certified"])} and {num(s["R_certified"])}. The 009 profile uses opposite b01 rotations at ±π/4, η=1 and 100,000 preparations. The 015B pad-only profile uses the q0123/b03 matched-support encoding, η=0.9 and 1,000 preparations. Both have 16 Majoranas, identical left and right disorder, μ=0.08719280810474439 and an even pad on indices 12–15. They preserve the original preparation and readout. Fixed-link RMS scales the quadratic intraside terms to the SYK RMS on each seed and preserves all eight paired inter-side coefficients and both initial kets.',
        '',
        '| Profile | Scale | Dynamics | Sampled lock | Continuous passive lock | Frozen window | Sampled ratio |',
        '|---|---|---|---:|---:|---|---:|',
    ]
    for r in pick(data,'baseline',seed=7):
        lines.append(f'| {PROFILES[r["profile"]]} | {r["normalization"]} | {r["family"]} | {num(r["T_lock"])} | '
                     f'{num(r["certified_T_lock"])} | {num(r["T_unlock"])}–{num(r["T_end"])} | {num(r["R_lock"])} |')
    lines.extend(['','The archived autonomous two-rail protocol is a separate replay at 1,000 preparations. Its worst-bit, worst-time IID-key correctness is shown below. The other access tests use the pad-only protocols.',
                  '','| Two-rail dynamics | Archived release window | Reproduced minimum |','|---|---|---:|'])
    for r in data['paired_reference']:
        lines.append(f'| {r["dynamics"]} | {num(r["t_start"])}–{num(r["t_end"])} | {r["reproduced_minimum"]:.9f} |')
    lines.extend(['','The twenty held-out disorders from 015B were rerun under both scales. Continuous passive certificates cover seed 7. A sampled window requires at least 95% frozen readout for at least 0.5 time units after the initial sampled prefix with optimal collective passive success bounded by 51%. The exact one-copy optimum is Helstrom on the given even algebra. The budget count is achievable, and the upper bound is the tighter of the telescoping trace distance and the fidelity bound.',
                  '','| Fixed-link RMS pairs | Mean quadratic minus SYK lock ratio | 95% paired bootstrap interval | Pairs |','|---|---:|---|---:|'])
    for p,title in PROFILES.items():
        r = pick(data,'robustness',profile=p,normalization=MATCH,comparison='paired passive replay',strategy='R_lock')[0]
        lines.append(f'| {title} | {num(r["mean"])} | [{num(r["lo"])}, {num(r["hi"])}] | {r["n"]} |')
    lines.extend([
        '',
        '## Models C and D — Expanded and full access',
        '',
        'The preparation scan exhausts every single and double addition at seed 7, then follows the encoder-first, right-only and right-plus-encoder paths. The data include an early snapshot and preparation budgets of 1, 10, 100 and each nominal budget. At nominal budgets a feasible lower bound above 51% establishes a bypass. The results apply to the stated even algebra. In particular, access to one more Majorana grants all even observables of the enlarged region.',
        '',
        '| Profile | Full one-copy optimum at preparation | Smallest tested addition and accessible indices | Achievable success at nominal budget |',
        '|---|---:|---|---:|',
    ])
    for p,title in PROFILES.items():
        copies = 100000 if p.startswith('009') else 1000
        rows = profiles(data,'access',p,family='quadratic',clock=0.,copies=copies)
        full = next(r for r in rows if r['route']=='full')
        candidates = [r for r in rows if r['budget_achievable']>.51+1e-10]
        smallest = min(r['extra_majoranas'] for r in candidates)
        attack = max((r for r in candidates if r['extra_majoranas']==smallest),key=lambda r:r['budget_achievable'])
        lines.append(f'| {title} | {num(full["one_copy"])} | +{smallest}, indices {attack["indices"]} | {num(attack["budget_achievable"])} |')
    lines.extend([
        '',
        'For global pure states the equal-prior optimum on m copies is (1 + √(1 − |⟨ψ₀|ψ₁⟩|^(2m)))/2. The two hypotheses occupy the same parity sector. The Helstrom effect acts in their span and remains implementable in principle by a parity-preserving basis change. Its existence needs no evolution or knowledge of the actual bit. Its hardware synthesis cost is a separate resource. The overlap, and hence the optimum, is invariant under common unitary evolution.',
        '',
        '## Models A and B — Passive snapshots and active local policies',
        '',
        'Model A gives a single snapshot or independent snapshots at the same time. Model B acts only in the pad. The single intervention measures a native pad bilinear at the midpoint. The adaptive sequence measures at one-third, uses the outcome to choose a second bilinear at two-thirds, then uses both records with the final pad. A coherent probe writes parity into a neutral qubit without measuring it until final readout. Continuous local controls add a pad bilinear of norm 0.1 J or 1 J throughout the drift.',
        '',
        'A final conditional binary effect scores each record and pad state. The budget decision uses the best tested binary grouping of those classical outcomes and an IID likelihood count. The coherent probe retains one qubit per preparation and the projective policies use one or two record bits. Disturbance is average full-register fidelity loss relative to the unperturbed pure state after discarding records and ancillas. The projective and coherent interventions are instantaneous in the numerical drift. The elapsed model charges 0.02 per projective intervention and π/2 at 10 J plus 0.02 for the coherent probe. Final readout overhead is unspecified.',
        '',
        '| Profile | Scale | Dynamics | Best finite strategy before passive endpoint | Guessing | Modeled elapsed | Disturbance |',
        '|---|---|---|---|---:|---:|---:|',
    ])
    for p,title in PROFILES.items():
        for norm in ('native',MATCH):
            for family in COLORS:
                r = max((x for x in pick(data,'active',profile=p,seed=7,normalization=norm,family=family)
                         if x['strategy']!='passive' and x['elapsed_with_hardware']<=x['passive_lock']+1e-12),
                        key=lambda x:x['budget_success'])
                lines.append(f'| {title} | {norm} | {family} | {r["strategy"]} | {num(r["budget_success"])} | '
                             f'{num(r["elapsed_with_hardware"])} | {num(r["disturbance"])} |')
    toy = data['process']
    late = [r for r in data['active'] if r['clock']>0]
    lines.extend([
        '',
        f'The causal tester on 8 Majoranas has one accessible mode, one intervention at the midpoint, unrestricted intermediate quantum memory and one final decision. Its parity relaxation gives an upper bound for parity-preserving testers in that slot. The positive tester obeys normalization Θ = I(final) ⊗ S, with Tr(returned) S = I(initial). Some solver runs flagged possible inaccuracy. Explicit eigenvalue shifts repair the dual witness. The largest repair was {num(max(r["dual_repair"] for r in toy))}; the largest gap against the solver’s primal estimate was {num(max(abs(r["repaired_dual_upper"]-r["relaxed_sdp_primal"]) for r in toy))}. These floating-point enclosures apply to that causal interface. [Quantum strategy discrimination](https://arxiv.org/abs/1008.4636)',
        '',
        f'A separate conservative Duhamel bound removes all terms crossing the pad boundary. For N copies its trace-distance upper bound is min(1, N [D(pad at preparation) + 2t × sum of absolute crossing coefficients]). Including finite local controls leaves the comparison drift on the inaccessible side. The bound is trivial at {sum(r["active_upper"]>=1.-1e-12 for r in late)} of {len(late)} nonzero tabulated strategy clocks. A negative finite-family result therefore gives no general active-security guarantee.',
        '',
        '## Direct effects and Hamiltonian shortcuts',
        '',
        'The release effect pulled back to an earlier time is U(T−t)† F U(T−t). Its probability, and the frozen count success, agree with the actual late measurement. Its nonidentity weights distinguish words touching the pad from words wholly in the pad. The tested truncations keep degrees through 2, 4 or 6, or retain 4, 16 or 64 leading words. An affine spectral rescaling enforces 0 ≤ F ≤ I. Projection onto the pad is a conditional expectation. The data give the frozen count and the separately calibrated count for all approximations.',
        '',
        '| Seed-7 matched profile | Family | Best native global word | Global pullback, frozen | Pad projection, refit |',
        '|---|---|---:|---:|---:|',
    ])
    for p,title in PROFILES.items():
        for family in COLORS:
            rows = profiles(data,'approximations',p,family=family,clock=0.)
            pull = next(r for r in rows if r['strategy']=='global pullback')
            pad = next(r for r in rows if r['strategy']=='pad projection')
            word = max(r['budget_refitted'] for r in rows if r['strategy'].startswith('strongest global'))
            lines.append(f'| {title} | {family} | {num(word)} | {num(pull["budget_frozen"])} | {num(pad["budget_refitted"])} |')
    lines.extend(['','The preparation-time word transfer needed no re-selection or count threshold refit.','',
                  '| Profile | Fixed seed-7 bilinear (Majorana indices) | Held-out mean at nominal budget | Seeds above 51% |',
                  '|---|---|---:|---:|'])
    for p,title in PROFILES.items():
        stat = pick(data,'robustness',profile=p,comparison='native direct recovery',word_degree=2,
                    strategy='seed-7 native word and decision')[0]
        word = pick(data,'native_words',profile=p,seed=7,word_degree=2,
                    strategy='seed-7 native word and decision')[0]
        lines.append(f'| {title} | {word["observable_majoranas"]} | {stat["mean"]:.9f} | {stat["exceeds_51"]}/{stat["n"]} |')
    lines.extend([
        '',
        'One native single-word parity readout suffices for the word strategy. In the waiting-cost figure the receiver has a neutral ancilla and a 10 J controlled-word readout primitive. A π/2 pulse plus 0.02 measurement overhead costs 0.1771 time units per lane. The optimized two-word family searches anticommuting pairs among sixteen large-contrast candidates. Its chosen effect uses one even word rotation and a parity measurement. An arbitrary truncated or pulled-back matrix still requires a physical circuit.',
        '',
        'The Bob-only QET-style measurement uses a pad bilinear outcome, a sign-controlled local rotation and a final pad observable. Thirteen angles were tested under the same access. Its snapshot success obeys the same Helstrom bound by data processing. Supplying an external Alice message or permitting a joint interaction-energy readout would change the access model.',
        '',
        'Quadratic evolution rotates the normalized Majoranas by exp(tK) with a real skew generator K. The grade-d evolution describes minors of this rotation via its exterior power. Adjacent Givens elimination compiles it into at most n(n−1)/2 even pulses, validated directly on the many-body space up to global phase. The circuit requires a chain on the ordered Majoranas over the whole register. The depth schedule overlaps only disjoint JW modes. Dense classical preprocessing costs O(n³) arithmetic at fixed precision. Many-body validation uses exponential space. [Fermionic linear optics and Givens rotations](https://www.nature.com/articles/s41534-025-01015-y)',
        '',
        'The quadratic gate-count bound is independent of target time. For G pulses, rounding angles at spacing π/2^b with b ≥ ceiling(log₂(πG/ε)) bounds accumulated unitary error by ε given sufficiently precise input phases. Much larger target times require more precision in the frequencies and phases. The data test 8, 12 and 16 Majoranas, three predefined seeds, times through 16 and error targets of 0.01 and 0.0001. Pulses cost angle divided by strength plus 0.01 per layer, at strengths of 0.1 J, 1 J and 10 J. This model assumes that the natural drift can be suppressed or refocused during circuit execution. Gating independent replicas in parallel uses a full lane per preparation. With one lane, the elapsed circuit cost grows linearly with the preparation count. Gate totals are reported separately.',
        '',
        'SYK exact diagonalization benchmarks the small register. The Lie and symmetric product formulas act on the unknown state using the calibrated Hamiltonian. Lie has the stated commutator-sum operator error bound. Reproducing the detector probability can be much easier than accurate state simulation. The serial SYK pulse model allows native even rotations on arbitrary listed supports up to quartic at 10 J, with 0.01 per pulse. It assigns no routing or decomposition overhead. Classical propagation of the two reference hypotheses calibrates the detector and does not obtain the unknown bit.',
        '',
        '| Fixed-link RMS | Quadratic natural wait | Compiled pulse time at 10 J | Gates / depth | SYK natural wait | Best tested product-formula success | Fastest qualifying SYK pulse time |',
        '|---|---:|---:|---|---:|---:|---:|',
    ])
    for p,title in PROFILES.items():
        qf = profiles(data,'flo',p,requested_unitary_precision=1e-4,control_strength=10.)[0]
        r = profiles(data,'baseline',p,family='SYK')[0]
        ingredients = [x for x in profiles(data,'shortcuts',p,family='SYK') if x['strategy'] in ('lie','symmetric')]
        fastest = min((x['serial_pulse_time'] for x in ingredients if x['budget_success']>=.95-1e-12),default=None)
        lines.append(f'| {title} | {num(qf["target"])} | {num(qf["pulse_time"])} | {qf["gates"]} / {qf["depth"]} | '
                     f'{num(r["T_unlock"])} | {num(max(x["budget_success"] for x in ingredients))} | {num(fastest)} |')
    lines.extend([
        '',
        '## Model E and scientific decision',
        '',
        'Globally replacing H by sH reproduces the release effect at T/s. It requires an additional centered generator norm (s−1) times half the spectral width. Both fixed speed multipliers and caps of 0.1 J and 1 J were tested. These operations require global Hamiltonian control and differ physically from the intra-pad perturbations of the same stated strength.',
        '',
        'Under the faster tested pulse hardware the quadratic dynamics can be accelerated. The fastest qualifying SYK product formula beats the nominal 009 wait in the idealized serial clock and takes longer for the 015 pad. Both comparisons exclude final readout. With enlarged or full access, a direct calibrated word measurement bypasses natural dynamics in both Hamiltonian families. The measured circuit costs distinguish particular simulation strategies. They establish no empirical hardness advantage for SYK as a decoder.',
        '',
        'Protected custody restricts the receiver to algebra elements and dynamical controls that may initially expose little of the deposit. Passive bounds certify that particular restriction. The active results show what can change when the receiver can disturb the device. The small causal bound, finite active trials, sampled small-system scaling and pulse assumptions do not establish a lower bound on general adversarial resources. The construction is a physical delayed-release mechanism. Computational time-lock security remains unsupported.',
        '',
        '## Reproducibility',
        '',
        'Run `python -m experiments.experiment_016_adversarial_release` to regenerate the tables and figures with NumPy, SciPy, Matplotlib and CVXPY with Clarabel. Run `python -m unittest discover -q` for the new tests and previous regressions. In the held-out active comparisons the reference clocks are the sampled lock endpoints; the bootstrap spread is across disorder, separate from deterministic passive certificates.',
        '',
        '[Metadata](experiment_016_metadata.json) · [Access](experiment_016_access.csv) · [Active](experiment_016_active.csv) · [Causal tester](experiment_016_process.csv) · [Gate sequence](experiment_016_gates.csv) · [Held-out statistics](experiment_016_robustness.csv) · [Native-word robustness](experiment_016_native_words.csv) · [Collaborator summary](experiment_016_collaborator_summary.md)',
        '',
    ])
    lines.extend(f'- [{title} (PDF)]({name}.pdf) · [PNG]({name}.png)' for title,name in figures)
    (output/'experiment_016_report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')


def publish(output,data):
    files, figures = [], []
    specifications = (
        ('access','Guessing versus access',show_access),('active','Passive and active readout',show_active),
        ('effect_support','Release effect support and degree',show_effects),
        ('approximation','Approximate decoder accuracy',show_approximations),('flo_cost','Quadratic circuit cost',show_flo),
        ('syk_shortcuts','SYK simulation shortcuts',show_shortcuts),('waiting_cost','Waiting versus recovery cost',show_waiting),
        ('robustness','Held-out robustness and scaling',show_robustness),
    )
    with plt.rc_context({'font.size':9.,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}):
        for key,title,draw in specifications:
            name = f'experiment_016_{key}'
            figure = draw(data)
            for extension in ('pdf','png'):
                filename = f'{name}.{extension}'
                figure.savefig(output/filename,dpi=300,facecolor='white')
                files.append(filename)
            plt.close(figure)
            figures.append((title,name))
    report(output,data,figures)
    (output/'experiment_016_collaborator_summary.md').write_text(
        '# Experiment 016 — Summary for collaborators\n\n'
        'The seed-7 full-register optimum is 100% at preparation in both encodings. '
        'Adding one appropriately chosen Majorana to the four-mode pad already defeats the passive 51% target. '
        'At the nominal budgets the observed access bypass exceeded 99.8% in both encodings. '
        'A seed-7 bilinear parity measurement with the same count decision recovers the bit above the hiding threshold '
        'on all 20 held-out disorders in both profiles without running the Hamiltonian.\n\n'
        'With the pad alone, a finite projective intervention exceeded 53.7% before the certified SYK endpoint in the 009 profile. '
        'A 1 J local pad perturbation exceeded 51% in the 015 profile. '
        'The seed-7 quadratic finite-control trials stayed below 51% at the sampled clocks. '
        'The twenty held-out runs use sampled timing and expose variability across disorder.\n\n'
        'Adjacent parity-preserving rotations accelerate the quadratic dynamics at 10 J under the stated pulse model. '
        'A small SYK product formula beats the 009 wait in that model, while the 015 pad requires a longer serial pulse sequence. '
        'Both comparisons exclude final readout. The information is already present in the deposited state, '
        'so the observed delay is best characterized as physical delayed release under protected custody.\n\n'
        '[Full report, datasets and figures](experiment_016_report.md)\n',encoding='utf-8')
    return files
