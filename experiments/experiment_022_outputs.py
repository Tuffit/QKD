"""Publication figures and concise numerical synthesis for Experiment 022."""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
import numpy as np

from experiments.experiment_002_temporal_commitment import ROOT


BLUE,TEAL,RED,GOLD,SLATE = '#155876','#008373','#a74435','#ae7420','#465963'
PRIMARY = (('A',BLUE,'Uncoded'),('B',TEAL,'Extended Hamming'))


def pick(data,table,**fields):
    return [r for r in data[table] if all(r.get(k)==v for k,v in fields.items())]


def panels(title,cols=2,width=9.5,height=4.05):
    fig,axes = plt.subplots(1,cols,figsize=(width,height),layout='constrained',squeeze=False)
    fig.suptitle(title,fontsize=15,weight='bold',color=BLUE)
    return fig,axes[0]


def box(ax,x,y,label,color,width=1.7,height=.56):
    ax.add_patch(FancyBboxPatch((x-width/2,y-height/2),width,height,
        boxstyle='round,pad=.04,rounding_size=.08',facecolor=color,edgecolor='none'))
    ax.text(x,y,label,ha='center',va='center',color='white',fontsize=8.6)


def arrow(ax,xy,xytext):
    ax.annotate('',xy=xy,xytext=xytext,arrowprops={'arrowstyle':'->','color':SLATE,'lw':1.4})


def activity(data):
    fig,(ax,) = panels('Authenticated timed escrow and the protected clock',1,10.6,3.8)
    ax.set(xlim=(0,12),ylim=(-1.75,1.85))
    ax.axis('off')
    steps = ('Prepare and deposit','Fix receipts and\nall-register relation','One challenge and\nsacrificial audits',
             'Accept and\nstart transport','First 95% honest\nrecovery','Mirror capture\nand validation')
    positions = (1.0,3.0,5.0,7.0,9.0,11.0)
    for j,(x,name) in enumerate(zip(positions,steps,strict=True)):
        box(ax,x,.58,name,BLUE if j<3 else TEAL if j==3 else (SLATE if j==4 else GOLD))
        if j:
            arrow(ax,(x-.88,.58),(positions[j-1]+.88,.58))
    ax.annotate('',xy=(7.,-.45),xytext=(.45,-.45),arrowprops={'arrowstyle':'|-|','color':BLUE,'lw':1.6})
    ax.text(3.65,-.79,'Transport paused in the ideal load and audit',ha='center',color=BLUE)
    ax.annotate('',xy=(11.5,-.45),xytext=(7.,-.45),arrowprops={'arrowstyle':'|-|','color':TEAL,'lw':1.6})
    ax.text(9.25,-.79,'Authenticated elapsed transport time',ha='center',color=TEAL)
    ax.text(8.1,-1.39,'Voluntary disclosure may occur after acceptance. The certified hiding window ends before capture.',
            ha='center',fontsize=8.5,color=SLATE)
    return fig


def pathways(data):
    fig,(ax,) = panels('Both opening paths validate the same session commitment',1,10.1,3.85)
    ax.set(xlim=(0,11),ylim=(-1.95,1.95))
    ax.axis('off')
    for y,color,labels in ((.9,BLUE,('Authenticate Alice','Parse canonical\npreimage','Validate against\nsession commitment')),
            (-.9,TEAL,('Capture retained\noutput occupations','Decode and apply\nopened masks','Validate every\ncandidate'))):
        for j,text in enumerate(labels):
            x = 1.5+j*2.45
            box(ax,x,y,text,color,width=1.9)
            if j:
                arrow(ax,(x-1.02,y),(x-1.42,y))
    box(ax,9.55,0.,'Unique validated\npreimage and message',GOLD,width=2.05)
    for y in (.9,-.9):
        arrow(ax,(8.45,0.),(7.43,y))
    ax.text(.55,1.46,'Voluntary',color=BLUE,weight='bold')
    ax.text(.55,-1.48,'Forced at mirror clock, with no later Alice message',color=TEAL,weight='bold')
    ax.text(9.55,-.78,'Zero candidates: failure\nDistinct valid candidates: binding failure',
            ha='center',va='top',color=SLATE,fontsize=8)
    return fig


def transition(data):
    fig,(ax,bx) = panels('Certified hiding and honest complete recovery')
    for config,color,name in PRIMARY:
        rows = pick(data,'hiding',config=config)
        times = [r['t'] for r in rows]
        ax.semilogy(times,np.maximum(1e-9,[r['active_ideal'] for r in rows]),color=color,label=name)
        ax.semilogy(times,np.maximum(1e-9,[r['passive_diameter'] for r in rows]),ls=':',color=color)
        t_hide,release,t95 = (rows[0][k] for k in ('T_hide','T_release','T95'))
        ax.plot(t_hide,.02,'o',color=color,ms=4)
        bx.plot(times,[r['honest_early_exact_recovery'] for r in rows],color=color,label=name)
        bx.plot(t95,.95,'o',color=color,ms=4)
    ax.axhline(.02,color=SLATE,lw=.75,ls='--')
    ax.text(1,.026,'Pair distance target 0.02',fontsize=8,color=SLATE)
    ax.set(xlabel='Elapsed transport time',ylabel='Pair trace distance bound',ylim=(1e-9,1.35))
    ax.legend(handles=[Line2D([0],[0],color=c,label=n) for _,c,n in PRIMARY]+[
        Line2D([0],[0],color=SLATE,ls=':',label='Passive diameter upper')],frameon=False,fontsize=8)
    bx.axvspan(53.5313,release,alpha=.12,color=GOLD)
    bx.axhline(.95,color=SLATE,lw=.75,ls='--')
    bx.axvline(release,color=GOLD,lw=1.)
    bx.set(xlabel='Elapsed transport time',ylabel='At least one correct complete readout',ylim=(0,1.04))
    bx.legend(frameon=False,fontsize=8,loc='upper left')
    bx.text(55,.49,'No certificate at the\nstated hiding target',fontsize=8,color=SLATE)
    bx.text(70,.12,'Exact erasure model\nDots mark first 95%',fontsize=8,color=SLATE)
    return fig


def games(data):
    fig,(ax,bx) = panels('Admission failure and validated disagreement are separate events')
    rows = pick(data,'quantum',study='audit quantum witness')
    yi = np.arange(len(rows))
    ax.barh(yi+.22,[r['accept'] for r in rows],height=.20,color='#a8bfca',label='Accept')
    ax.barh(yi,[r['joint_fail'] for r in rows],height=.20,color=RED,label='Accept and no valid candidate')
    ax.barh(yi-.22,[r['fail_given_accept'] for r in rows],height=.20,color=GOLD,label='Fail given accept')
    ax.axvline(1/6,color=BLUE,ls='--',lw=.9)
    ax.set(yticks=yi,yticklabels=[r['attack'].capitalize() for r in rows],xlabel='Exact probability at K = 4, a = 2')
    ax.invert_yaxis()
    ax.legend(frameon=False,fontsize=7.5,loc='upper right')
    bx.set(xlim=(0,1),ylim=(0,1))
    bx.axis('off')
    bx.text(.04,.87,'Malicious Alice · honest apparatus',color=BLUE,weight='bold')
    bx.text(.04,.72,'Accept and no valid forced candidate',weight='bold')
    bx.text(.04,.58,'Ideal bound: 1 / binomial(K, a)\nTight even for a coherent deposit.',color=SLATE)
    bx.text(.04,.36,'Two distinct validated preimages',weight='bold')
    bx.text(.04,.22,'Zero with ideal unique validation.\nClassical binding term in a replacement.',color=SLATE)
    return fig


def attacks(data):
    fig,(ax,bx) = panels('Attack controls and permitted receiver operations',width=10.2)
    entries = [
        ('Opposite physical message','Detected by audit',RED),
        ('Multiple physical payloads','Targeted accept, then fail',RED),
        ('Changed mask','Rejected',BLUE),
        ('Retained source request','Denied by router model',BLUE),
        ('Clock reset','Denied by clock model',BLUE),
        ('Public hash lookup','Perfect discrimination',GOLD),
        ('Correlated detector inversion','Detected at validation',RED),
    ]
    ax.set(xlim=(0,1),ylim=(-.7,len(entries)-.3))
    ax.axis('off')
    for j,(name,outcome,color) in enumerate(entries):
        ax.text(0.,j,name,va='center',fontsize=8.5)
        ax.text(.56,j,outcome,va='center',fontsize=8.5,color=color)
    ax.invert_yaxis()
    rows = [r for r in pick(data,'quantum',study='early two-boundary attacks') if r['strategy'] in
            ('passive','single projective','two adaptive interventions','adaptive controls and retained coherent probe')]
    names = ('Passive endpoint','Joint parity measure','Adaptive measurement','Adaptive with memory')
    bx.barh(np.arange(len(rows)),[r['trace_distance'] for r in rows],height=.4,color=TEAL)
    bx.axvline(rows[0]['proven'],color=BLUE,ls='--',label='Continuous certificate')
    bx.set(yticks=np.arange(len(names)),yticklabels=names,xlabel='Trace distance in exact two-cell example',xlim=(0,.55))
    bx.invert_yaxis()
    bx.legend(frameon=False,fontsize=7.5,loc='lower right')
    return fig


def hardware(data):
    fig,(ax,bx) = panels('Calibrated local effects and common hardware faults')
    for code,color,name in (('A',BLUE,'K = 8, a = 5'),('D0.001-hamming4',TEAL,'K = 13, a = 8'),
                            ('D1e-06-hamming4',RED,'K = 23, a = 13')):
        rows = sorted([r for r in pick(data,'calibration',config=code) if r['eta']==r['alpha']>0.],
                      key=lambda r:r['eta'])
        ax.loglog([r['eta'] for r in rows],[r['proven'] for r in rows],'-o',ms=3,color=color,label=name)
    ax.axhline(.01,color=GOLD,ls=':',label='1% independent fault floor')
    ax.set(xlabel='Equal uniform calibration limits α = η',ylabel='Proven joint upper bound')
    ax.legend(frameon=False,fontsize=7.5)
    for name,color,label in PRIMARY:
        rows = pick(data,'hardware',config=name,model='bounded shared readout clock')
        bx.plot([100*r['parameter'] for r in rows],[r['whole_honest_recovery'] for r in rows],'o-',ms=4,
                color=color,label=label)
    bx.axhline(.99,color=GOLD,ls=':',label='Recovery under 1% shared inversion')
    bx.set(xlabel='Maximum clock offset (% of mirror time)',ylabel='Honest recovery in the declared model',ylim=(0,1.06))
    bx.legend(frameon=False,fontsize=7.5,loc='lower left')
    return fig


def retries(data):
    fig,(ax,bx) = panels('Repeated attempts and physical cost')
    for config,color,name in (('A',BLUE,'K = 8'),('D0.001-uncoded',TEAL,'K = 13'),('D1e-06-uncoded',RED,'K = 23')):
        rr = pick(data,'repeated',config=config)
        x = [r['attempts'] for r in rr]
        ax.loglog(x,[r['independent_saturator'] for r in rr],'-o',ms=3,color=color,label=name)
        ax.loglog(x,[r['union'] for r in rr],':',color=color)
    ax.set(xlabel='Fresh sessions',ylabel='Probability of at least one joint failure')
    ax.legend(frameon=False,fontsize=7.5,loc='lower right')
    ax.text(2,1.8e-5,'Solid · independent saturator\nDotted · union bound',fontsize=7.6,color=SLATE)
    for (key,color,name),code in zip(PRIMARY,('uncoded','hamming4'),strict=True):
        rr = [r for r in pick(data,'resources',code=code) if 'C-' not in r['config']]
        bx.plot([r['chains'] for r in rr],[-np.log2(r['ideal_joint']) for r in rr],'-o',color=color,ms=4,label=name)
    bx.set(xlabel='Prepared dual-rail chains',ylabel='Ideal joint soundness bits')
    bx.legend(frameon=False,fontsize=8)
    return fig


def classical(data):
    fig,(ax,bx) = panels('Ideal selective disclosure and public SHA-256 verification')
    rows = data['classical']
    labels = ['Ideal classical view','Public known-pair hashes']
    ax.barh(np.arange(2),[r['known_preimage_TV'] for r in rows],color=(TEAL,RED),height=.34)
    ax.scatter([0,1],[0,1],color=(TEAL,RED),s=52,zorder=3)
    ax.set(yticks=np.arange(2),yticklabels=labels,xlabel='Initial classical total variation',xlim=(-.04,1.05))
    ax.invert_yaxis()
    bx.set(xlim=(0,1),ylim=(0,1))
    bx.axis('off')
    bx.text(.04,.85,'Shared in both implementations',weight='bold',color=BLUE)
    bx.text(.04,.65,'Canonical preimage and session identity\nValidated voluntary and forced opening\nExact physical admission',color=SLATE)
    bx.text(.04,.43,'Additional ideal functionality',weight='bold',color=TEAL)
    bx.text(.04,.19,'Private fixed-label relation and selective disclosure\nProtected validation at authorized openings\nNo early candidate-testing interface',color=SLATE)
    return fig


FIGURES = (
    ('01_timeline','End-to-end timeline',activity),('02_opening_paths','Opening paths',pathways),
    ('03_hiding_release','Certified hiding and honest recovery',transition),
    ('04_security_games','Admission and consistency games',games),('05_attacks','Attacks and failure modes',attacks),
    ('06_hardware','Noisy hardware',hardware),('07_repeated_resources','Retries and resource scaling',retries),
    ('08_classical_variants','Ideal and public digest variants',classical),
)


def publish(output,data,figures):
    artifacts = []
    if figures:
        folder = output/'experiment_022_figures'
        folder.mkdir(exist_ok=True)
        with plt.rc_context({'font.size':9.,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}):
            for name,_,draw in FIGURES:
                fig = draw(data)
                for ext in ('pdf','png'):
                    target = folder/f'{name}.{ext}'
                    fig.savefig(target,dpi=300,facecolor='white')
                    artifacts.append(f'{folder.name}/{target.name}')
                plt.close(fig)
    for name in ('security_theorem','protocol_specification','assumptions'):
        source = ROOT/'results'/f'experiment_022_{name}.md'
        target = output/source.name
        if source.resolve()!=target.resolve():
            target.write_text(source.read_text(encoding='utf-8'),encoding='utf-8')
    report(output,data,figures)
    return artifacts


def report(output,data,figures):
    A,B,C = (pick(data,'resources',config=key)[0] for key in ('A','B','C-uncoded'))
    mixed = pick(data,'quantum',attack='correlated mixture')[0]
    selective = pick(data,'quantum',attack='selective abort')[0]
    retry = pick(data,'repeated',config='A',attempts=100)[0]
    single = pick(data,'noisy_release',scenario='links',code='hamming4')[0]
    un = pick(data,'noisy_release',scenario='links',code='uncoded')[0]
    faulty = pick(data,'noisy_release',scenario='shared detector fault',code='hamming4')[0]
    leaking = pick(data,'hardware',config='A',model='active transport during loading',parameter=.01)[0]
    parasite = pick(data,'hardware',config='B',model='device-wide parasitic norm',parameter=1e-6)[0]
    certified_cal = pick(data,'calibration',config='D1e-06-hamming4',alpha=0.,eta=0.)[0]
    lines = [
        '# Experiment 022 — End-to-end physics-based timed escrow',
        '',
        'The ideal prototype completes voluntary and autonomous forced opening of the same 257-bit preimage. The forced path uses only previously authenticated masks and scheduled output capture. The physical admission theorem bounds the probability of accepting and then recovering no valid preimage. Distinct validated preimages are a separate classical binding event. The executable public SHA-256 variant preserves the validation demonstration and exposes an immediate known-preimage distinguishing attack.',
        '',
        '## End-to-end execution',
        '',
        'Both codes recovered every bit in the honest voluntary, forced and combined scenarios. The forced-only demo revoked Alice’s capability immediately after admission. When both paths ran, the complete byte strings matched. The verifier accepted valid voluntary requests at admission, within certified hiding, between the two deadlines and at capture. It rejected wrong messages, wrong randomness, malformed lengths, cross-session requests and wrong sender capabilities. A premature or forged request did not change the scheduled capture.',
        '',
        'Exact source checks aborted deposits encoding the opposite bit, altered opening witnesses or inverted codewords. A targeted mixture of physical words passed its chosen audit subset and gave no validated forced result. In the exact K = 4, a = 2 entangled attack, joint acceptance and failure was 1/6, with failure given acceptance equal to one. The small-system Fock calculation reproduced the source-to-terminal effect relation and binomial spectra checked the bound.',
        '',
        f'An exact classical mixture yields joint failure {mixed["joint_fail"]:.6f} and failure given acceptance {mixed["fail_given_accept"]:.6f}. Refusing to proceed on the good branch leaves the same joint mass and raises failure given acceptance to {selective["fail_given_accept"]:.6f}. This illustrates the distinction between the joint and conditional guarantees without relying on an already-failing reply.',
        '',
        '## Hiding and scheduled forced opening',
        '',
        'The active certificate bounds pairwise distance of the complete ideal view for honest deposits, including the allowed classical transcript, prior boundary observations, adaptive memory and the unconditioned accept-or-abort flag. The target is trace distance 0.02, or binary success at most 51% for equal priors. The one-register physical link assumptions and fixed-label waveform remain those of Experiments 018–021. Exact tests of joint and adaptive operations in a short chain lie below the continuous bound. The tests are finite controls and the certificate is mathematical.',
        '',
        f'For the two main configurations the certified window ends at {A["T_hide"]:.3f} and {B["T_hide"]:.3f}, with both forced captures scheduled at {A["T_release"]:.3f}. The respective gaps are {A["uncertified_interval"]:.3f} and {B["uncertified_interval"]:.3f} in the archived time units. The protocol provides no guarantee at the 0.02 target in those gaps. The passive receiver can reach 95% complete recovery before the exact mirror. The earlier 95% time is used only for the performance ratio and its modeled clock tolerance.',
        '',
        'A public deterministic digest gives total variation one for the explicit two known preimages at time zero. Physical shielding cannot hide the digest. Message-level secrecy averaged over a uniformly random 256-bit opening witness requires independently justified cryptography and transcript simulation. A gated ideal comparator with a private preimage is a different interface.',
        '',
        '## Resources, noise and repeated attempts',
        '',
        '| Configuration | K / a / retained | Prepared chains | Bob complex modes | Ideal joint failure upper | T hide | T complete 95 | Nominal ratio | 95% ratio |',
        '|---|---:|---:|---:|---:|---:|---:|---:|---:|',
    ]
    for row in data['resources']:
        lines.append(f'| {row["config"]} | {row["K"]} / {row["a"]} / {row["r"]} | {row["chains"]:,} | '
                     f'{row["bob_complex_modes"]:,} | {row["ideal_joint"]:.4g} | {row["T_hide"]:.3f} | '
                     f'{row["T_complete95"]:.3f} | {row["nominal_ratio"]:.4f} | {row["ratio95"]:.4f} |')
    lines.extend([
        '',
        f'A is the lower-cost requested reference, using {A["chains"]:,} dual-rail chains and {A["protected_loading_links"]:,} independently protected inter-cell links during loading. The balanced uncoded candidate C uses the same preparations and improves the ideal bound to {C["ideal_joint"]:.4%}. It exposes four retained registers and slightly shortens the hiding window. B is the reliability control, with {B["chains"]:,} chains and a modeled 95% erasure clock half-window of {B["erasure_clock_tolerance_for_95"]:.3f}, versus {A["erasure_clock_tolerance_for_95"]:.3f} for A. Both windows assume exact dynamics except the fixed readout offset. The stronger D rows are analytic estimates, with no many-register Fock simulation or build feasibility claim.',
        '',
        f'At nominal capture under the archived shared 1% link model, searching three retained candidates recovers {un["ideal_validated_exact"]:.4%} for uncoded and leaves a Hamming declared-failure probability of {single["ideal_declared_fail"]:.3g}. These values average conditional product calculations over the 24 archived draws. Under a common 1% terminal detector inversion, decoder-only output is wrong with probability {faulty["first_decoder_only_undetected"]:.2%}. Ideal validation turns that into a declared failure with the same probability and zero undetected error. An inverted malicious source also passes an inverted audit on the common audit fault branch and is unrecoverable. Redundancy cannot amplify away a common inversion.',
        '',
        f'For A, the calibrated joint bound is {A["noisy_example_joint_upper"]:.6g} at hypothetical whole-register α = η = 10⁻⁴, and {A["explicit_1pct_common_flag_upper"]:.6g} when a separate independent 1% common-fault flag is allowed. The resulting bound misses the 2.5% target for A. At the 10⁻⁶ target, even with ideal local effects the maximum separately allowed common-fault probability is {certified_cal["shared_fault_max_at_local_values"]:.3g}. These are requirements on hardware certification. Unrestricted shared faults make the bound vacuous.',
        '',
        f'At 1% of nominal time spent in unintended transport during loading, the undisturbed source-audit pass probability for A is {leaking["honest_audit_pass"]:.3g}. The physical clock must count that exposure. A device-wide parasitic bound of 10⁻⁶ per prepared chain shortens B’s certified window to {parasite["T_hide"]:.3f} under the global perturbation comparison. Inaccurate link estimates require justified upper bounds and a verified quadratic regime or the general locality fallback.',
        '',
        f'At 100 independent fresh attempts with the A saturator, the probability of at least one accepted failure is {retry["independent_saturator"]:.3%}. A bounded-attempt policy must count fresh authenticated sessions. On each accepted run of this attack the forced path fails. The general adaptive bound uses conditional freshness and a union bound, with no independence claim for the deposited states.',
        '',
        '## Review verdict',
        '',
        'The ideal functionality, explicit authenticated state machine, physical admission theorem and replay data are ready for independent theoretical and numerical review. Physical locality enforces the delay and selected source access. The classical interface enforces the fixed relation, selective disclosure and both opening validations. A concrete post-quantum layer, adversarial calibration of routing and timing hardware, and bounds on common faults and uncontrolled couplings remain open. PST uses direct Hamiltonian propagation and the voluntary path is classical. The integrated experiment supplies no QET security advantage or computational sequentiality claim.',
        '',
        '## Reproduction',
        '',
        'Run **python -m experiments.experiment_022_timed_escrow** and **python -m unittest discover -q** with the project dependencies. Numerical results separate exact finite controls, uniform conditional mathematical bounds and archived illustrative noise models.',
        '',
        '- [Protocol specification](experiment_022_protocol_specification.md) · [Security theorem](experiment_022_security_theorem.md) · [Assumptions and evidence](experiment_022_assumptions.md)',
        '- [Metadata and validation](experiment_022_metadata.json) · [Resources and isolation](experiment_022_resources.csv) · [Timeline](experiment_022_timeline.csv)',
        '- [Demonstrations](experiment_022_demonstrations.csv) · [Attacks](experiment_022_attacks.csv) · [Quantum controls](experiment_022_quantum.csv)',
        '- [Hiding and release](experiment_022_hiding.csv) · [Noisy recovery](experiment_022_noisy_release.csv) · [Hardware](experiment_022_hardware.csv) · [Calibration](experiment_022_calibration.csv)',
        '- [Repeated attempts](experiment_022_repeated.csv) · [Classical variants](experiment_022_classical.csv)',
    ])
    if figures:
        lines.extend(['','## Figures',''])
        for name,title,_ in FIGURES:
            root = f'experiment_022_figures/{name}'
            lines.append(f'- {title} · [PDF]({root}.pdf) · [PNG]({root}.png)')
    (output/'experiment_022_report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
