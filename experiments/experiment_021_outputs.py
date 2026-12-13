"""Figures and numerical report for Experiment 021."""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from scipy.special import gammaln

from experiments.experiment_002_temporal_commitment import ROOT


BLUE,TEAL,RED,GOLD,SLATE = '#155876','#008373','#a74435','#ae7420','#465963'
CODES = {'uncoded':'Uncoded','hamming4':'Extended Hamming'}


def select(data,table,**criteria):
    return [r for r in data[table] if all(r.get(k)==v for k,v in criteria.items())]


def panel(title,columns=2):
    fig,axes = plt.subplots(1,columns,figsize=(9.2,3.7),layout='constrained',squeeze=False)
    fig.suptitle(title,fontsize=15,weight='bold',color=BLUE)
    return fig,axes[0]


def timeline(data):
    fig,ax = plt.subplots(figsize=(11,4.2),layout='constrained')
    ax.set(xlim=(0,10.4),ylim=(-2.1,2.25))
    ax.axis('off')
    fig.suptitle('Masked physical admission and autonomous release',fontsize=16,weight='bold',color=BLUE)
    nodes = ((1,0,'Load with links off\nFix labels + identifiers',BLUE),
             (3.2,0,'Transfer custody\nDraw uniform subset',BLUE),
             (5.4,1,'Open masked values\nMeasure source rails',TEAL),
             (5.4,-1,'Open retained masks\nKeep sources isolated',SLATE),
             (7.6,0,'Accept or abort\nStart protected clock',BLUE),
             (9.55,0,'Capture outputs\nValidate candidates',GOLD))
    links = ((0,1),(1,2),(1,3),(2,4),(3,4),(4,5))
    for i,j in links:
        x,y,*_ = nodes[i]
        x1,y1,*_ = nodes[j]
        ax.annotate('',xy=(x1-.88,y1),xytext=(x+.88,y),
            arrowprops={'arrowstyle':'->','color':SLATE,'lw':1.3})
    for x,y,label,color in nodes:
        ax.text(x,y,label,ha='center',va='center',fontsize=9,color='white',
            bbox={'boxstyle':'round,pad=.58','facecolor':color,'edgecolor':'none'})
    ax.text(5.4,1.66,'Detach sacrificed registers',ha='center',color=TEAL)
    ax.text(5.4,-1.66,'No further Alice input at forced opening',ha='center',color=SLATE)
    return fig


def soundness(data):
    fig,(ax,bx) = panel('Ideal joint acceptance and failure bound')
    r = select(data,'budgets',code='uncoded')
    palette = [(TEAL,'Balanced',lambda x:x['a']==x['K']//2),
               (BLUE,'About one third audited',lambda x:x['a']==max(1,x['K']//3)),
               (GOLD,'One audited',lambda x:x['a']==1)]
    for color,label,predicate in palette:
        rows = [x for x in r if predicate(x)]
        ax.semilogy([x['K'] for x in rows],[x['ideal'] for x in rows],'o-',ms=3,color=color,label=label)
    ax.set(xlabel='Deposited registers K',ylabel='Joint probability upper bound')
    ax.legend(frameon=False,fontsize=8)
    for K,color in ((8,BLUE),(16,TEAL),(32,RED)):
        a = np.arange(1,K)
        values = np.exp(gammaln(a+1)+gammaln(K-a+1)-gammaln(K+1))
        bx.semilogy(a/K,values,color=color,label=f'K = {K}')
    bx.set(xlabel='Sacrificed fraction a/K',ylabel='Joint probability upper bound')
    bx.legend(frameon=False)
    return fig


def spectra(data):
    fig,(ax,bx) = panel('Exact spectra and correlated deposits')
    rows = select(data,'spectra',kind='ideal pattern')
    ax.plot([r['proven'] for r in rows],[r['spectral'] for r in rows],'o',color=BLUE,ms=5,
        fillstyle='none',label='Exact diagonalization')
    ax.plot([0.,.55],[0.,.55],'--',color=TEAL,label='Binomial bound',zorder=0)
    ax.set(xlabel='Analytic bound',ylabel='Largest eigenvalue')
    ax.legend(frameon=False,fontsize=8)
    rows = [r for r in select(data,'attacks',K=4,a=2) if r['strategy'] not in ('all correct','one good')]
    rename = {'product saturator':'Product saturator','entangled saturator':'Entangled saturator',
              'classical mixture':'Classical mixture','one bad':'One bad','global inversion':'Global inversion'}
    y = np.arange(len(rows))
    bx.barh(y,[r['accept'] for r in rows],color='#d5e2e6',height=.66,label='Accept')
    bx.barh(y,[r['accept_and_fail'] for r in rows],color=RED,height=.35,label='Accept and fail')
    bx.axvline(1/6,color=BLUE,ls='--',lw=1.)
    bx.set(yticks=y,yticklabels=[rename.get(r['strategy'],'Good/bad GHZ') for r in rows],
           xlabel='Probability at K = 4, a = 2',xlim=(0,.81))
    bx.invert_yaxis()
    bx.legend(frameon=False,fontsize=8,loc='lower right')
    return fig


def hiding(data):
    fig,(ax,bx) = panel('Early hiding after the permitted audit transcript')
    for code,color in zip(CODES,(BLUE,TEAL)):
        rows = select(data,'transcript',code=code,kind='running clock')
        x = [r['clock_fraction'] for r in rows]
        ax.semilogy(x,np.maximum(1e-9,[r['active_complete_upper'] for r in rows]),color=color,
            label=CODES[code]+' active')
        ax.semilogy(x,np.maximum(1e-9,[r['passive_diameter_upper'] for r in rows]),color=color,
            ls=':',label=CODES[code]+' passive')
        rr = select(data,'transcript',code=code,kind='active during loading')
        bx.semilogy([r['clock_fraction'] for r in rr],np.maximum(1e-11,
            [r['exact_honest_full_audit_accept'] for r in rr]),'o-',ms=3,color=color,label=CODES[code])
    ax.axhline(1.,color=RED,ls='--',label='Unmasked or known-pair hash')
    ax.axhline(.02,color=SLATE,ls='--',lw=.8)
    ax.set(xlabel='Elapsed transfer clock fraction',ylabel='Pair trace distance / classical TV',ylim=(1e-9,1.5))
    ax.legend(frameon=False,fontsize=7.1,loc='lower left')
    bx.set(xlabel='Clock fraction elapsed before audit',ylabel='Honest pass at the full preparation test',
           ylim=(1e-11,1.5),xlim=(-.02,.53))
    bx.legend(frameon=False,fontsize=8)
    bx.text(.23,2.2e-11,'Display floor: $10^{-11}$',fontsize=7,color=SLATE)
    return fig


def recovery(data):
    fig,(ax,bx) = panel('Expected occupations and validated forced recovery')
    rows = select(data,'fock')
    labels = ['Honest','Inverted','Two bulk excitations','Source + bulk excitation','Wrong codeword symbol']
    for j,(key,name,color) in enumerate((('source_only','Source-only audit',BLUE),
                    ('full_projector','Full audit',TEAL),('exact_release','Correct forced rail',GOLD))):
        ax.barh(np.arange(len(rows))+(j-1)*.2,[r[key] for r in rows],height=.19,color=color,label=name)
    ax.set(yticks=np.arange(len(rows)),yticklabels=labels,xlabel='Effect probability',xlim=(0,1.05))
    ax.invert_yaxis()
    ax.legend(frameon=False,fontsize=7,loc='lower right')
    tests = ('honest','valid alternate codewords','all outputs inverted',
             'inverted physical symbols with inverted audit detector','intentionally nonbinding validator')
    labels = ('Honest','Alternate codeword','Inverted output','Inverted deposit + audit','Nonbinding validator')
    stats = {r['test']:r for r in select(data,'protocol',code='hamming4')}
    codes = {'recovered':0,'failed':1,'binding failure':2}
    colors = [TEAL,RED,GOLD]
    for j,test in enumerate(tests):
        item = stats[test]
        status = codes[item['decision']]
        if item['audit_accepts'] is not None:
            bx.scatter(int(not item['audit_accepts']),j,marker='s',color=BLUE,s=55)
        bx.scatter(status+2.5,j,color=colors[status],s=55)
    bx.axvline(1.74,ls=':',color=SLATE,lw=.8)
    bx.set(yticks=np.arange(len(labels)),yticklabels=labels,
           xticks=(0,1,2.5,3.5,4.5),xticklabels=('Pass','Abort','Recover','Fail','Conflict'),xlim=(-.45,4.96))
    bx.tick_params(axis='x',labelsize=7)
    bx.invert_yaxis()
    bx.set_xlabel('Audit and forced outcomes')
    return fig


def noise(data):
    fig,(ax,bx) = panel('Calibrated noise and coherent release errors')
    for K,color in ((4,BLUE),(12,TEAL),(24,RED)):
        rows = [r for r in select(data,'noise',K=K,alpha=.0001) if r['eta']>0.]
        ax.loglog([r['eta'] for r in rows],[r['proven'] for r in rows],'-o',color=color,ms=3,label=f'K = {K}')
        ax.axhline(rows[0]['ideal'],color=color,ls=':',lw=.8)
    ax.set(xlabel='Uniform good-state release error η',ylabel='Joint probability upper bound')
    ax.legend(frameon=False)
    rows = [r for r in select(data,'spectra',K=6,a=3,alpha=.0001,kind='coherent release') if r['eta']>0.]
    bx.semilogx([r['eta'] for r in rows],[r['spectral'] for r in rows],'o-',color=BLUE,label='Exact coherent spectrum')
    bx.semilogx([r['eta'] for r in rows],[r['proven'] for r in rows],'s--',color=TEAL,label='Proven majorant')
    bx.axhline(1/20,ls=':',color=SLATE,label='Ideal bound')
    bx.set(xlabel='Uniform good-state release error η',ylabel='Joint probability at K = 6, a = 3')
    bx.legend(frameon=False,fontsize=8)
    return fig


def resources(data):
    fig,(ax,bx) = panel('Physical resource cost and certified hiding')
    for code,color in zip(CODES,(BLUE,TEAL)):
        rows = [r for r in select(data,'budgets',code=code) if r['K']//2==r['a']]
        targets = select(data,'targets',code=code)
        ax.semilogx([r['chains'] for r in rows],[r['security_bits'] for r in rows],'o-',ms=3,color=color,label=CODES[code])
        ax.scatter([r['chains'] for r in targets],[r['security_bits'] for r in targets],
            edgecolor=color,facecolor='none',marker='D',s=36)
        rows = select(data,'budgets',code=code,pareto=True)
        bx.scatter([r['certified_post'] for r in rows],[r['security_bits'] for r in rows],
            s=18,color=color,label=CODES[code])
    ax.set(xlabel='Total prepared dual-rail chains',ylabel='Ideal joint soundness bits')
    ax.legend(frameon=False,fontsize=8,loc='upper left')
    ax.text(.06,.69,'Open diamonds: analytic targets',transform=ax.transAxes,fontsize=8,color=SLATE)
    bx.set(xlabel='Certified hiding duration at ε = .02',ylabel='Ideal soundness bits on the resource frontier')
    bx.legend(frameon=False,fontsize=8)
    return fig


def legacy(data):
    fig,(ax,bx) = panel('Earlier admission and consistency controls')
    rows = select(data,'comparisons')[:5]
    labels = ('021 masked PST','021 unmasked PST','014 projective GHZ','No physical admission','Trusted full preparation')
    for y,r in enumerate(rows):
        if 'ideal_K4_joint_upper' in r:
            ax.scatter(r['ideal_K4_joint_upper'],y,s=70,color=TEAL,marker='D',zorder=3)
        else:
            ax.scatter(r['demonstrated_witness_joint'],y,s=70,color=RED,marker='o',zorder=3)
        ax.scatter(r['early_classical_TV'],y,s=52,color=BLUE,marker='x',zorder=4)
    ax.set(yticks=np.arange(len(rows)),yticklabels=labels,xlim=(-.05,1.06),
           xlabel='Probability or total variation (distinct observables)')
    ax.invert_yaxis()
    ax.grid(axis='x',alpha=.2)
    handles = [Line2D([0],[0],color=c,marker=m,ls='',label=l,ms=7) for c,m,l in
               ((TEAL,'D','Ideal joint upper bound (K = 4, a = 2)'),
                (RED,'o','Joint bad event for one witness'),
                (BLUE,'x','Clear audit messages only: total variation'))]
    ax.legend(handles=handles,frameon=False,fontsize=7,loc='center right')
    previous = [select(data,'archive',reference=f'{i} collective bound')[0]['archived'] for i in ('012','013','014')]
    bx.barh(np.arange(len(previous)),previous,color=[BLUE,SLATE,RED],height=.38)
    bx.set(yticks=np.arange(3),yticklabels=('012 custody','013 local keys','014 masked snapshot'),
           xlabel='Archive consistency lower bound',xlim=(0,1.08))
    bx.invert_yaxis()
    for y,p in enumerate(previous):
        bx.text(p+.02,y,f'{p:.3f}',va='center',fontsize=8)
    return fig


FIGURES = (
    ('01_timeline','Masked admission timeline',timeline),
    ('02_ideal_soundness','Ideal soundness versus audit budget',soundness),
    ('03_quantum_spectra','Exact norms and correlated attacks',spectra),
    ('04_transcript_hiding','Hiding after the permitted transcript',hiding),
    ('05_validated_recovery','Physical admission and validated recovery',recovery),
    ('06_noisy_soundness','Imperfect admission and release',noise),
    ('07_resources','Resource cost and hiding duration',resources),
    ('08_previous_controls','Earlier verification controls',legacy),
)


def publish(output,data,plots):
    folder = output/'experiment_021_figures'
    files = []
    if plots:
        folder.mkdir(exist_ok=True)
        with plt.rc_context({'font.size':9.,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}):
            for name,_,draw in FIGURES:
                fig = draw(data)
                for extension in ('pdf','png'):
                    out = folder/f'{name}.{extension}'
                    fig.savefig(out,dpi=300,facecolor='white')
                    files.append(f'{folder.name}/{out.name}')
                plt.close(fig)
    for name in ('soundness_theorem','protocol_specification'):
        source = ROOT/'results'/f'experiment_021_{name}.md'
        target = output/source.name
        if source.resolve()!=target.resolve():
            target.write_text(source.read_text(encoding='utf-8'),encoding='utf-8')
    report(output,data,plots)
    return files


def report(output,data,plots):
    budget = select(data,'targets',target=.025,code='uncoded')[0]
    coded = select(data,'targets',target=.025,code='hamming4')[0]
    small = select(data,'spectra',kind='ideal pattern')
    max_error = max(abs(r['spectral']-r['proven']) for r in small)
    noisy = select(data,'noise',K=12,alpha=.0001,eta=.0001)[0]
    loading = select(data,'transcript',code='uncoded',kind='active during loading',clock_fraction=.01)[0]
    example = select(data,'attacks',K=4,a=2,strategy='entangled saturator')[0]
    replay = select(data,'archive',reference='014 projective GHZ reference')[0]
    lines = [
        '# Experiment 021 — Masked physical admission',
        '',
        'The expected-codeword PST audit closes the specific physical authentication gap in Experiment 014 under fixed classical labels, protected custody and exact readout. At the exact transfer clock, a correctly admitted preparation guarantees a valid forced candidate. Cut-and-choose bounds acceptance with no validated candidate by the reciprocal binomial coefficient, even for arbitrary entangled deposits. A hardware-level fixed-label protocol and a concrete post-quantum classical layer remain open.',
        '',
        '## Ideal soundness and forced consistency',
        '',
        f'Exact spectra at K = 2 through 6 agree with the theorem to {max_error:.2g}. For K = 4 and a = 2, the entangled saturator has joint acceptance and failure {example["accept_and_fail"]:.6f} and failure given acceptance {example["fail_given_accept"]:.0f}. The latter follows because the strategy accepts only on its targeted good-position patterns. The all-inverted deposit is detected with exact expected-word admission. Code membership alone accepts deliberately different valid words. The two-cell Fock test distinguishes the expected rail even though the energies of the inverted input have the same distribution and the two preparations have the same parity.',
        '',
        f'The Experiment 014 projective GHZ witness replays at {replay["replay"]:.8f} for the minimum joint acceptance and opposite result over all six audit subsets. Its separate parity-cat audit replay accepts with probability 0.95. The archived collective gap lower bound is 0.8342557873. Experiment 021 changes the measured observable and adds a trusted route to sacrificed inputs. The Experiment 014 result remains valid for its original architecture. Experiments 012 and 013 supplied consistency and preparation-key controls without this exact, authenticated source-projector guarantee.',
        '',
        'For exact PST, an admitted rail occupation and the matching output occupation are related by a full Fock-space mirror identity. The controls show that a source-only test can accept unauthenticated background excitations even when the ideal output is correct. A full preparation test rejects these. Trusted bulk initialization is explicit in the primary model, especially for hiding, effect calibration and any claim about the complete state.',
        '',
        'The forced verifier searches all retained words, applies each authenticated mask and validates the reconstructed preimage. One correct masked word suffices. The no-candidate event is distinct from two different valid preimages or disagreement with a valid voluntary disclosure. The latter cases require a classical binding guarantee. Aborted admissions, including refusals and incomplete openings, do not contribute to the joint failure event.',
        '',
        '## Hiding, clocks and hardware faults',
        '',
        'In the ideal classical functionality the exposed masked values and retained masks have total variation zero between honest preimage hypotheses. The certificate applies to the complete retained-chain transcript with Bob’s adaptive output access. It scales with the retained codeword diameter summed over registers. A direct unmasked audit or a deterministic digest distinguishing two known candidate preimages has total variation one. SHA-256 is an integrity demonstration here. A classical layer must justify the fixed-label and selective-opening properties in the presence of quantum side information and specify the early candidate-verification interface.',
        '',
        f'The loading control counts elapsed evolution from preparation. At 1% of the nominal mirror time before the audit, the uncoded K = 4 control passes an undisturbed full honest source audit with probability {loading["exact_honest_full_audit_accept"]:.6g}. The late start of an administrative clock cannot undo that transport or its leakage. The paused protocol avoids this effect. Leakage and completeness from active loading are reported as separate quantities.',
        '',
        f'With uniformly calibrated product effects at K = 12 and a = 6, α = η = 10⁻⁴, the proven joint bound is {noisy["proven"]:.6g}, versus {noisy["ideal"]:.6g} ideally and {noisy["additive"]:.6g} from the direct additive estimate. With a 1% independent common fault flag and no guarantee on that branch the bound becomes {noisy["with_independent_common_fault"]:.6g}. The coherent spectra and exact timing-offset Fock calculations check the mathematical bounds for specific effects. Experiment 020’s 99.9933% Hamming result under held-out shared 1% link disorder is a reliability result for that sampled model.',
        '',
        'The replay of Experiment 020’s 1% shared detector inversion gives 1% undetected decoder error for uncoded and Hamming release. In the new fixture, a shared inverted audit rejects an honest word. A correspondingly inverted deposit can pass that same faulty audit. Its wrong forced output fails the fixture’s preimage validation. That example gives joint accept-and-fail probability one conditional on the audit fault being present and on the matched malicious deposit. No small bound follows from allowing arbitrary shared hardware faults.',
        '',
        '## Physical budgets',
        '',
        f'The least-cost design for the 2.5% target uses K = {budget["K"]}. The target table uses the larger audit size among equally cheap solutions when available, to retain fewer leaking chains. At a = {budget["a"]} the joint bound is {budget["ideal"]:.6g} with {budget["chains"]:,} uncoded or {coded["chains"]:,} Hamming chains. A balanced K = 8, a = 4 allocation reaches 1/70 and uses the same number of preparations. Both codes have unit ideal honest completion at the nominal clock. Relative to each code’s first 95% complete-recovery time, the selected allocation has lock ratio {budget["lock_ratio"]:.4f} uncoded and {coded["lock_ratio"]:.4f} Hamming. Hamming can recover earlier in the erasure model, at the cost of more physical chains and a larger diameter.',
        '',
        '| Target | K | Audited | Retained | Ideal joint bound | Chains, uncoded / Hamming | Certified interval, uncoded / Hamming |',
        '|---|---:|---:|---:|---:|---:|---:|',
    ]
    target_labels = ('.025','.01','10⁻³','10⁻⁶','2⁻³²','2⁻¹²⁸')
    for label,r in zip(target_labels,select(data,'targets',code='uncoded'),strict=True):
        h = select(data,'targets',target=r['target'],code='hamming4')[0]
        lines.append(f'| {label} | {r["K"]} | {r["a"]} | {r["r"]} | {r["ideal"]:.4g} | '
                     f'{r["chains"]:,} / {h["chains"]:,} | {r["certified_post"]:.4f} / {h["certified_post"]:.4f} |')
    lines.extend([
        '',
        'Durations use the archived time units, with nominal length-64 transfer at 100.531. The table chooses the least total K by the central binomial coefficient, then maximizes the audited count within target. The Pareto flags in the budget CSV use chains, unconditional soundness and certified hiding duration. Any claim with hardware error must use the uniform calibration bounds and account for shared faults. K above 32 is analytic extrapolation, with no many-register Fock simulation or hardware demonstration. The code- and length-matched Experiment 020 one-register endpoints are reproduced in the archive table.',
        '',
        '## Decision for Experiment 022',
        '',
        'Proceed with conditional integration tests using the authenticated router model, exact fixed labels and a shared validation target for both opening paths. An end-to-end claim would require independently justified fixed-label commitments and a quantum-sound, selectively hiding relation proof, calibrated detector and source effects including correlated faults, a verified clock and route, and control of unauthorized interfaces. The operator proof establishes per-batch probabilistic admission soundness. It supplies no computational time-lock guarantee.',
        '',
        '## Reproduction and artifacts',
        '',
        'Run **python -m experiments.experiment_021_physical_admission** and **python -m unittest discover -q** from the repository root with the project dependencies available. The large budgets are closed-form calculations. The exact attacks use finite Hilbert-space diagonalization, a full two-cell Fock model and deterministic transcript fixtures.',
        '',
        '- [Mathematical proof](experiment_021_soundness_theorem.md) · [Protocol and assumptions](experiment_021_protocol_specification.md)',
        '- [Metadata and numerical residuals](experiment_021_metadata.json) · [Budgets](experiment_021_budgets.csv) · [Targets](experiment_021_targets.csv)',
        '- [Spectra](experiment_021_spectra.csv) · [Quantum attacks](experiment_021_attacks.csv) · [Physical source controls](experiment_021_fock.csv)',
        '- [Transcript guards](experiment_021_protocol.csv) · [Detector faults](experiment_021_detectors.csv) · [Early hiding](experiment_021_transcript.csv)',
        '- [Noisy bounds](experiment_021_noise.csv) · [Architecture controls](experiment_021_comparisons.csv) · [Archive regressions](experiment_021_archive.csv)',
    ])
    if plots:
        lines.extend(['','## Figures',''])
        for name,title,_ in FIGURES:
            prefix = f'experiment_021_figures/{name}'
            lines.append(f'- {title} · [PDF]({prefix}.pdf) · [PNG]({prefix}.png)')
    (output/'experiment_021_report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
