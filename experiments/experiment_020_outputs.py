"""Publication figures and report for the multi-bit delayed-release experiment."""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np

from experiments.experiment_020_codes import CODES, channel_of, reliability


COLORS = ('#126783','#9B473D','#158273','#826394','#B47826','#506678')
DARK = '#304450'
NAMES = {'uncoded':'Uncoded','repeat2':'Repeat ×2','repeat3':'Repeat ×3','repeat5':'Repeat ×5',
         'parity8':'Parity blocks','hamming4':'Extended Hamming'}


def pick(data,table,**fields):
    return [r for r in data[table] if all(r.get(k)==v for k,v in fields.items())]


def pane(title,n=2,height=4.3):
    f,ax = plt.subplots(1,n,figsize=(10.9,height),layout='constrained',squeeze=False)
    f.suptitle(title,fontweight='bold')
    for a in ax[0]:
        a.set_axisbelow(True)
        a.grid(axis='y',alpha=.30,linewidth=.6)
    return f,ax[0]


def architecture(data):
    f,(a,) = pane('Classical payload over independent protected dual-rail chains',1)
    a.axis('off')
    a.set(xlim=(0,10),ylim=(0,4.35))
    def box(x,y,w,h,title,detail,col):
        a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.04',facecolor='white',edgecolor=col,lw=1.4))
        a.text(x+w/2,y+h*.64,title,ha='center',color=col,fontweight='bold')
        a.text(x+w/2,y+h*.32,detail,ha='center',color=col,fontsize=8)
    box(.22,1.45,1.75,1.38,'Alice','encode a classical payload',COLORS[0])
    box(8.02,1.45,1.76,1.38,'Bob','capture, measure, decode',COLORS[1])
    for j,y in enumerate((.9,1.7,2.5,3.3)):
        for i in range(5):
            x = 2.55+i*.94
            col = COLORS[0] if i==0 else COLORS[1] if i==4 else COLORS[2]
            a.add_patch(FancyBboxPatch((x,y),.65,.43,boxstyle='round,pad=.025',facecolor='#F3F7F7',edgecolor=col))
            a.scatter([x+.33]*2,[y+.14,y+.30],s=12,color=col,zorder=3)
        a.plot((2.88,6.64),[y+.14]*2,color='#89A3AD',linewidth=.6)
        a.plot((2.88,6.64),[y+.30]*2,color='#89A3AD',linewidth=.6)
        a.annotate('',xy=(2.50,y+.21),xytext=(2.,2.14),arrowprops={'arrowstyle':'->','color':COLORS[0], 'lw':.8})
        a.annotate('',xy=(8.0,2.14),xytext=(7.12,y+.21),arrowprops={'arrowstyle':'->','color':COLORS[1],'lw':.8})
    a.text(4.82,3.98,'Protected interiors · no links between chains',ha='center',color=COLORS[2])
    a.text(4.82,.35,'Joint boundary access and private memory are included in the active bound',ha='center',color=DARK)
    return f


def single_vs_complete(data):
    f,(a,b) = pane('Single-symbol reliability and exact payload recovery')
    x = np.geomspace(1e-6,.1,250)
    for k,col in zip((1,32,128,256,257,512),COLORS):
        y = np.exp(k*np.log1p(-x))
        a.plot(x,y,color=col,label='1 bit' if k==1 else f'{k} bits')
    a.axhline(.95,ls=':',color=DARK)
    a.axhline(.99,ls=':',color=DARK)
    a.set(xscale='log',xlabel='Per-symbol erasure probability',ylabel='Complete exact recovery',
          title='An erasure in any uncoded symbol causes failure')
    a.legend(fontsize=7.8)
    for q,col in zip((.95,.99,.999,.9999),COLORS):
        r = sorted(pick(data,'ideal',code='uncoded',length=64,epsilon_pair=.02,q=q),key=lambda z:z['k'])
        b.plot([z['k'] for z in r],[-np.expm1(np.log(q)/z['k']) for z in r],'o-',ms=4,
               color=col,label=f'q = {q:g}')
    b.set(xscale='log',yscale='log',xlabel='Payload bits',ylabel='Maximum ideal erasure per symbol',
          title='Error budget for a complete-payload target')
    b.legend(fontsize=7.8)
    return f


def security_scaling(data):
    f,(a,b) = pane('Rigorous active hiding across size and privacy targets')
    for k,col in zip((1,32,128,257,512),COLORS):
        r = pick(data,'ideal',code='uncoded',k=k,epsilon_pair=.02,q=.95)
        a.plot([z['length'] for z in r],[z['Tcert'] for z in r],'o-',ms=3,color=col,
               label='1 bit' if k==1 else f'{k} bits')
    a.set(xlabel='Cells per chain',ylabel='Certified time τ',title='Quadratic certificate, pairwise ε=0.02')
    a.legend(fontsize=7.8)
    for eps,col in zip((.1,.02,.01,.001,1e-6),COLORS):
        r = pick(data,'ideal',code='uncoded',k=257,epsilon_pair=eps,q=.95)
        b.plot([z['length'] for z in r],[z['R_cert'] for z in r],'o-',ms=3,color=col,label=f'ε={eps:g}')
        if eps==.02:
            b.plot([z['length'] for z in r],[z['Tcert_017']/z['Tcomplete95'] for z in r],':',color=col,
                   label='017 bound at ε=0.02')
    b.set(xlabel='Cells per chain',ylabel='Certified time / complete 95% clock',
          title='257-bit payload')
    b.legend(fontsize=7.8)
    return f


def transition(data):
    f,ax = pane('Complete-payload hiding and honest release')
    for code,a in zip(('uncoded','hamming4'),ax):
        row = pick(data,'ideal',length=64,k=257,code=code,epsilon_pair=.02,q=.95)[0]
        r = [z for z in pick(data,'curves',length=64,k=257,code=code) if z['clock']<=1.1*row['nominal_clock']]
        t = [x['clock'] for x in r]
        for key,style,col,name in (('complete','-',COLORS[0],'Exact complete recovery'),
                                   ('passive_D',':',COLORS[2],'Exact passive pair distance'),
                                   ('active_D','--',COLORS[1],'Rigorous active pair upper')):
            a.plot(t,[x[key] for x in r],ls=style,color=col,label=name)
        a.axhline(.02,ls=':',color=DARK)
        a.axhline(.95,ls=':',color=DARK)
        a.axvspan(0.,row['Tcert'],color='#DCECE8',alpha=.7)
        a.axvspan(row['Tq'],row['nominal_clock']+row['clock_tolerance'],color='#EBD9B4',alpha=.55)
        a.axvline(row['Tcomplete95'],color=COLORS[0],ls=':',alpha=.65)
        a.set(xlabel='Physical clock τ',ylabel='Distance or probability',title=f'{NAMES[code]} · 257 bits · L=64')
    ax[0].legend(fontsize=7.5,loc='center left')
    return f


def codes(data):
    f,(a,b) = pane('Redundancy trades physical preparation cost against recovery')
    for code,col in zip(CODES,COLORS):
        r = pick(data,'ideal',length=64,k=257,code=code,q=.95,epsilon_pair=.02)[0]
        a.scatter(r['complex_modes'],r['clock_tolerance'],s=49,color=col,label=NAMES[code])
        y = pick(data,'robust',length=64,k=257,code=code,scenario='links',level=.01,correlation='shared')[0]
        b.scatter(r['complex_modes'],y['complete'],s=49,color=col)
        b.scatter(r['complex_modes'],y['rescheduled_frozen_decoder'],s=39,color=col,marker='x')
    a.set(xlabel='Complex modes prepared',ylabel='Ideal symmetric clock tolerance τ',
          title='95% complete target')
    b.axhline(.95,ls=':',color=DARK)
    b.set(xlabel='Complex modes prepared',ylabel='Full-payload recovery probability',
          title='Shared 1% link disorder · frozen (●) and rescheduled (×)')
    a.legend(fontsize=7.5,loc='best')
    return f


def disorder(data):
    f,ax = pane('Shared and independent disturbances')
    for a,scenario,title in zip(ax,('links','clock'),('Link disorder','Bounded clock offset')):
        for code,col in zip(('uncoded','parity8','hamming4'),COLORS):
            for corr,style in (('shared','-'),('independent','--')):
                r = pick(data,'robust',length=64,k=257,code=code,scenario=scenario,correlation=corr)
                a.plot([100*z['level'] for z in r],[z['complete'] for z in r],'o',ms=3,linestyle=style,
                       color=col,label=f'{NAMES[code]}, {corr}')
        a.axhline(.95,ls=':',color=DARK)
        a.set(xscale='log',xlabel='Envelope (%)',ylabel='Frozen full-payload recovery',
              title=f'{title} · 257 bits · L=64',ylim=(-.035,1.03))
    ax[0].legend(fontsize=6.9,loc='best',ncol=2)
    return f


def parasitic(data):
    f,(a,b) = pane('Parasitic hopping weakens early hiding before it harms late recovery')
    for code,col in zip(('uncoded','parity8','hamming4'),COLORS):
        r = [z for z in pick(data,'parasites',length=64,k=257,code=code,epsilon_pair=.02) if z['per_chain_norm']>0.]
        x = [z['per_chain_norm'] for z in r]
        a.plot(x,[z['Tcert_global'] for z in r],'o-',ms=3,color=col,label=NAMES[code])
        if code=='parity8':
            a.plot(x,[z['Tcert_hybrid'] for z in r],':',color=col,label='Parity, chain-local hybrid')
        b.plot(x,[max(1e-15,1-z['fixed_release_complete']) for z in r],'o-',ms=3,color=col)
    a.set(xscale='log',yscale='log',xlabel='Full parasitic norm per chain / gmax',ylabel='Certified time τ',
          title='Device-wide correction uses the sum of norms')
    b.set(xscale='log',yscale='log',xlabel='Full parasitic norm per chain / gmax',ylabel='Complete recovery loss',
              title='Frozen nominal readout · display floor 10⁻¹⁵')
    a.legend(fontsize=7.5)
    return f


def resources(data):
    f,aa = pane('Physical-resource Pareto sets',3)
    for k,a in zip((128,256,257),aa):
        for epsilon,mark,col in ((.02,'o',COLORS[0]),(1e-6,'^',COLORS[1])):
            for q,alpha in ((.95,.72),(.9999,.28)):
                r = [z for z in pick(data,'pareto',k=k,epsilon_pair=epsilon,q=q) if z['on_front']]
                a.scatter([z['complex_modes'] for z in r],[z['clock_tolerance'] for z in r],marker=mark,
                    s=[22+80*z['stress_complete'] for z in r],color=col,alpha=alpha,label=f'ε={epsilon:g}, q={q:g}')
        a.set(xscale='log',xlabel='Complex mode preparations',ylabel='Ideal clock tolerance τ',title=f'{k} payload bits')
    aa[0].legend(fontsize=7,loc='best')
    return f


def num(x,digits=6):
    return '—' if x is None else f'{x:.{digits}g}'


def report(output,data,figures):
    principal = [r for r in data['ideal'] if r['k']>1 and r['epsilon_pair']==.02 and r['q']==.95]
    maximum = max(principal,key=lambda r:r['R_cert'])
    preimages = [r for r in principal if r['k']==257]
    best = max(preimages,key=lambda r:r['R_cert'])
    simple = pick(data,'ideal',k=257,length=64,code='uncoded',epsilon_pair=.02,q=.95)[0]
    protected = pick(data,'ideal',k=257,length=64,code='hamming4',epsilon_pair=.02,q=.95)[0]
    isolate = pick(data,'parasites',k=257,length=64,code='uncoded',epsilon_pair=.02,per_chain_norm=1e-5)[0]
    stringent = pick(data,'parasites',k=257,length=64,code='uncoded',epsilon_pair=1e-6,per_chain_norm=0.)[0]
    jitter = pick(data,'robust',k=257,length=64,code='uncoded',scenario='clock',level=.01,correlation='shared')[0]
    baseline = pick(data,'robust',k=257,length=64,code='uncoded',scenario='links',level=.01,correlation='shared')[0]
    hardened = pick(data,'robust',k=257,length=64,code='hamming4',scenario='links',level=.01,correlation='shared')[0]
    lines = [
        '# Experiment 020 — Composable multi-bit physical delayed release',
        '',
        '**The ideal architecture releases an entire 257-bit preimage at its nominal clock.** The codeword travels on separate protected dual-rail chains. A single receiver can control every accessible output boundary jointly and keep private memory. The security certificate bounds statistical distinguishability of any pair of complete classical payloads. It also bounds the classical–quantum correlation for any classical payload distribution.',
        '',
        f'At pairwise ε=0.02 the largest certified ratio among the multi-bit rows is **{num(maximum["R_cert"])}**, using {maximum["k"]} bits, {maximum["length"]} cells and {NAMES[maximum["code"]]}. For 257 bits the maximum is **{num(best["R_cert"])}**, using {best["length"]} cells and {NAMES[best["code"]]}. These ratios divide the active-certified physical interval by the first **complete-payload** 95% clock. A ratio by itself omits preparation cost and robustness.',
        '',
        '## Security scope and composition',
        '',
        'The conditional physical preparation is a product, although the code bits are generally correlated. Both encoded rails occupy the same odd parity sector, and the complement of the changed input cell has the same initial state. A hybrid changes only the differing physical symbols. The other entire chains can be viewed as part of that changed chain’s enlarged boundary. This retains every requirement of the single-chain creator proof because the protected interior has no shortcuts via the other devices. Joint boundary operations and coherent adaptive memory remain allowed.',
        '',
        'The ideal active distance is bounded by min(1, H δ), where H is the maximum Hamming distance of the chosen code and δ is the Experiment 018 single-chain distance bound. Replacing H with chain count gives the requested conservative certificate. At pairwise ε=0.02 an equal-prior pair can be guessed with probability at most 0.51, an advantage of 0.01. The cq proof uses convexity over pairs and a separate expected-Hamming bound. It applies to any classical input prior and excludes unmodeled secret-dependent public information. [Composition theorem and proof](experiment_020_theorem.md) · [Experiment 017](experiment_017_theorem.md) · [Experiment 018](experiment_018_analytic_derivation.md)',
        '',
        'The passive ideal output states commute. A pair differs when any differing position is detected, so its exact distance is 1−(1−p)^h. For the uniform uncoded payload, the cq distance is exactly 1−(1−p/2)^k. Small joint Fock reductions independently check both expressions and a finite set of joint active probes lies below the analytic upper. The theorem supplies the guarantee for every allowed strategy and all continuous times. Finite tests alone do not.',
        '',
        '## Ideal whole-payload recovery',
        '',
        'With an uncoded transfer, exact recovery declares failure if any bit erases. Its success is p^k. Filling missing bits by fair guesses gives [(1+p)/2]^k for a uniform payload and is tracked separately. The exact transfer probability is verified independently by tridiagonal diagonalization for each length, at fixed maximum full Fock link norm gmax. Selected small systems check parity, the full link norm, and signed joint reductions independently. Time τ is gmax t/ℏ. [PST reference](https://arxiv.org/abs/quant-ph/0309131)',
        '',
        '| Target exact recovery for 257 bits | Required single-chain transfer | First ideal clock, L=64 | Symmetric tolerance |',
        '|---:|---:|---:|---:|',
    ]
    for q in (.95,.99,.999,.9999):
        r = pick(data,'ideal',code='uncoded',k=257,length=64,epsilon_pair=.02,q=q)[0]
        lines.append(f'| {100*q:g}% | {num(r["required_single_transfer"],10)} | {num(r["Tq"])} | {num(r["clock_tolerance"])} |')
    lines.extend([
        '',
        'The first ideal window extends one tolerance interval before and after the nominal perfect transfer. The operational receiver captures or measures its outputs at the frozen clock, then decodes the declared ternary outputs. There is no release message from Alice. The locally even output-to-vacuum swap on a small Fock system preserves the state captured into isolated memory. The modeled propagation time excludes capture, measurement and classical processing latency.',
        '',
        '| 257-bit architecture at L=64 | Chains / code diameter | Complex modes | Certified time | Complete 95% ratio | Guaranteed erasures per block |',
        '|---|---:|---:|---:|---:|---:|',
    ])
    for code in CODES:
        r = pick(data,'ideal',code=code,k=257,length=64,epsilon_pair=.02,q=.95)[0]
        lines.append(f'| {NAMES[code]} | {r["n"]} / {r["diameter"]} | {r["complex_modes"]:,} | {num(r["Tcert"])} | '
                     f'{num(r["R_cert"])} | {r["max_guaranteed_erasures_per_block"]} |')
    lines.extend([
        '',
        'The resource tables count two complex modes per cell, four Majoranas per cell and one independent preparation per encoded chain. Bob can use n two-mode readouts in sequence after simultaneous capture, or one parallel measurement round with n stations. Capture can require 2n additional private modes. All declared decoders cost linear time in the number of fixed-size blocks. The Hamming search has a larger fixed per-block constant. No timing conversion to a physical device is assumed.',
        '',
        '| At L=64 | Encoding | Chains | Complex modes | Majoranas | Certified time at ε=.02 | Certified time at ε=10⁻⁶ |',
        '|---:|---|---:|---:|---:|---:|---:|',
    ])
    for k in (128,256,257):
        for code in ('uncoded','hamming4'):
            r = pick(data,'ideal',k=k,code=code,length=64,epsilon_pair=.02,q=.95)[0]
            tight = pick(data,'ideal',k=k,code=code,length=64,epsilon_pair=1e-6,q=.95)[0]
            lines.append(f'| {k} | {NAMES[code]} | {r["n"]:,} | {r["complex_modes"]:,} | {r["majoranas"]:,} | '
                         f'{num(r["Tcert"])} | {num(tight["Tcert"])} |')
    lines.extend([
        '',
        '## Error correction, shared disorder and failure accounting',
        '',
        'Uncoded transfer and repeat factors 2, 3 and 5 use unique majority over conclusive observations, with ties declared failures. A parity block protects up to eight bits with one parity symbol, including a shorter final block. The extended [8,4,4] Hamming code is implemented as affine evaluation, shortened at the final block. Block decoding accepts a unique candidate within 2e+s<dmin. In particular, some patterns outside this guaranteed radius could have full surviving rank, but this decoder declares failure on those patterns. Codeword enumeration and independent GF(2) ranks verify the parameters and guaranteed erasures. [Extended Hamming reference](https://errorcorrectionzoo.org/c/extended_hamming)',
        '',
        'Exact conditional probabilities follow from enumerating each block’s ternary observations. A returned wrong payload is an undetected error. The tables preserve that outcome separately from declared failure. The block union lower bound uses known marginal block failures; the symbol union bound uses only the marginal wrong-or-erased probability and remains valid even if dependence within blocks is unknown. For shared hardware one evaluates the whole payload conditionally on each draw and then averages. For independent identically distributed hardware faults one can average each channel first. Similar single-bit averages do not resolve this distinction.',
        '',
        '| Frozen readout at L=64 and 257 bits | Uncoded | Parity blocks | Extended Hamming |',
        '|---|---:|---:|---:|',
    ])
    for scenario,level,corr,label in (('links',.01,'shared','Shared 1% link disorder'),('links',.01,'independent','Independent 1% link disorder'),
        ('links',.05,'shared','Shared 5% link disorder'),('clock',.01,'shared','Shared 1% clock offset'),
        ('clock',.01,'independent','Independent 1% clock offset'),('detector',.001,'independent','Independent 0.1% detector flip'),
        ('shared detector fault',.01,'shared','Shared 1% detector inversion')):
        vals = [num(pick(data,'robust',k=257,length=64,code=c,scenario=scenario,level=level,correlation=corr)[0]['complete'])
                for c in ('uncoded','parity8','hamming4')]
        lines.append(f'| {label} | {" | ".join(vals)} |')
    lines.extend([
        '',
        f'Across the declared shared 1% link draws, frozen success is {num(baseline["complete"])} uncoded and {num(hardened["complete"])} with Hamming. Rescheduling the uncoded reader to the best common grid clock raises it to {num(baseline["rescheduled_frozen_decoder"])}. Under a bounded shared 1% clock offset, uncoded success is {num(jitter["complete"])}. These are conditional-channel calculations aggregated over 24 held-out draws per stochastic condition and bounded models for explicitly specified faults. They are not worst-case hardware guarantees. The shared detector inversion causes an undetected error with probability 0.01 for the uncoded and Hamming 257-bit examples. The parity architecture declares failure on that event.',
        '',
        'Full link, onsite, bounded timing and calibration envelopes are documented in the numerical metadata and channel tables. Static recapping preserves the physical maximum link limit. Rail-label recalibration leaves the measured symmetric channels unchanged at the selected error levels. Rescheduling is reported separately, including an oracle for known static draws and a public common grid choice. Loss and dephasing are honest-only models. The dephasing calculation uses the single-particle density on eight cells. It supplies no active bound with an accessible environment. No calibration assumes hidden dynamic fault flags are available to the decoder.',
        '',
        '## Isolation budget and candidate architectures',
        '',
        f'With 257 uncoded chains at L=64, the nominal active certificate is {num(simple["Tcert"])}. A per-chain shortcut norm of 10⁻⁵ times gmax reduces its device-wide corrected time to {num(isolate["Tcert_global"])} even though nominal recovery remains {num(isolate["fixed_release_complete"],10)}. Retaining half the ideal time requires at most {num(isolate["max_per_chain_norm_for_half_ideal_global"])} gmax per chain under the global correction, or {num(stringent["max_per_chain_norm_for_half_ideal_global"])} gmax when ε=10⁻⁶. The proof also supplies a diameter-based correction for chain-local parasitic terms. Inter-chain parasitics require the full device norm. This is a strength requirement on the modeled perturbation, independent of its sign or late-time performance.',
        '',
        f'The low-cost candidate is uncoded L=64 with {simple["complex_modes"]:,} modes. It fits an ideal physical admission baseline and is sensitive to timing and loss. The reliability candidate uses shortened extended Hamming at L=64 with {protected["complex_modes"]:,} modes and {protected["n"]} preparations. It improves the frozen erasure-heavy readout at moderate disorder. Common whole-device inversions remain a concern, so a detection-first application can use the parity comparison as a control. Candidate selection is based on explicit tradeoffs. The Pareto sets compare at fixed privacy and recovery targets, keeping certified duration, ratio, clock tolerance, stressed and held-out recovery, modes, decoder work and allowed parasitic strength as separate objectives.',
        '',
        '## Preimage interface and next step',
        '',
        'The executable accepts a binary payload including a leading message bit followed by 256 randomness bits. The canonical byte encoding is a versioned domain marker, an unsigned eight-byte big-endian bit length, and MSB-first bits padded by zeros. The decoder sees ternary outcomes and returns a single payload candidate or failure. Two public illustrative 257-bit preimages round-trip at the ideal clock. The optional SHA-256 diagnostic compares canonical serialized data after reconstruction. It is absent from the privacy theorem and never changes the outcome assigned to a decode.',
        '',
        'Experiment 021 can use the engineered quadratic transport as its physical deposit and compare the uncoded and Hamming reference configurations. Physical admission still has to authenticate the deposited preimage and link it to an independent voluntary commitment. The modeled device supplies neither that guarantee nor computational time-lock security.',
        '',
        '## Reproduction',
        '',
        'Run `python -m experiments.experiment_020_multibit_timelock` for the tables and figures. Supplying `--payload 0101` runs the small command-line channel-and-decoder demo instead. Run `python -m unittest discover -q` for all regressions.',
        '',
        '[Metadata](experiment_020_metadata.json) · [Ideal timing and certificates](experiment_020_ideal.csv) · [Robustness](experiment_020_robust.csv) · [Off-graph bounds](experiment_020_parasites.csv) · [Pareto sets](experiment_020_pareto.csv) · [Preimage demonstrations](experiment_020_demo.csv)',
        '',
    ])
    lines.extend(f'- [{title} (PDF)](experiment_020_figures/{name}.pdf) · [PNG](experiment_020_figures/{name}.png)'
                 for name,title in figures)
    (output/'experiment_020_report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')


def publish(output,data):
    folder = output/'experiment_020_figures'
    folder.mkdir(exist_ok=True)
    jobs = (('01_architecture','Multi-bit physical architecture',architecture),
            ('02_correctness','Single-bit versus complete correctness',single_vs_complete),
            ('03_security','Complete-payload security scaling',security_scaling),
            ('04_transition','Complete-payload hiding and release',transition),
            ('05_codes','Error-correction tradeoff',codes),
            ('06_disorder','Shared versus independent disorder',disorder),
            ('07_parasitic','Parasitic coupling and security degradation',parasitic),
            ('08_pareto','Physical-resource Pareto front',resources))
    files,labels = [],[]
    with plt.rc_context({'font.size':9.,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}):
        for name,title,draw in jobs:
            fig = draw(data)
            for extension in ('pdf','png'):
                file = f'{name}.{extension}'
                fig.savefig(folder/file,dpi=300,facecolor='white')
                files.append(f'{folder.name}/{file}')
            plt.close(fig)
            labels.append((name,title))
    report(output,data,labels)
    return files
