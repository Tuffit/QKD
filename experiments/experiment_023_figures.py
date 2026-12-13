"""Audit plots use native vector text and show the provenance of each comparison."""
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import numpy as np


NAVY = '#163852'
TEAL = '#087f76'
RED = '#b1402a'
GOLD = '#aa7218'
GREY = '#536877'


def panel(title):
    fig,axes = plt.subplots(1,2,figsize=(10,4.2),layout='constrained')
    fig.suptitle(title,weight='bold',fontsize=15,color=NAVY)
    return fig,axes


def reconstruction(data):
    fig,(ax,bx) = panel('Independent transfer and admission checks')
    rows = [r for r in data['independent_reproduction'] if r['source']=='018_timing'
            and r['metric']=='certified_quadratic' and r['case'].endswith(' M1')]
    x = [int(r['case'].split()[0][1:]) for r in rows]
    ax.plot(x,[r['reference'] for r in rows],color=TEAL,label='Independent calculation')
    ax.scatter(x,[r['archived'] for r in rows],marker='o',facecolors='none',edgecolors=NAVY,label='Archive 018')
    ax.set(xlabel='Cells per chain',ylabel='Active certificate endpoint, M = 1')
    ax.legend(frameon=False)
    rows = [r for r in data['admission'] if r['strategy']=='coherent' and r['a']==r['K']//2]
    x = [r['K'] for r in rows]
    bx.plot(x,[r['maximum'] for r in rows],color=TEAL,label='Independent operator norm')
    bx.scatter(x,[r['joint'] for r in rows],color=RED,marker='x',label='Coherent witness')
    bx.plot(x,[r['conditional'] for r in rows],'--',color=GOLD,label='Failure given acceptance')
    bx.set(xticks=x,xlabel='Registers, half audited (rounded down)',ylabel='Probability',ylim=(-.02,1.05))
    bx.legend(frameon=False,loc='center right',fontsize=8)
    return fig


def timing(data):
    fig,(ax,bx) = panel('Two deadlines and the uncertified interval')
    rows = data['resource_review'][:4]
    labels = ['A · uncoded','B · Hamming','C · uncoded','C · Hamming']
    for i,r in enumerate(rows):
        ax.barh(i,r['T_hide'],height=.55,color=TEAL)
        ax.barh(i,r['uncertified_interval'],left=r['T_hide'],height=.55,color='#e8ccb2')
        ax.plot(r['T_release'],i,'|',color=NAVY,ms=16,mew=2)
        ax.text(2,i,f'{r["T_hide"]:.2f}',color='white',va='center')
        bx.plot([r['T_complete95'],r['T_release']],[i,i],color=GREY,lw=1.3)
        bx.plot(r['T_complete95'],i,'o',color=RED)
        bx.plot(r['T_release'],i,'|',ms=16,mew=2,color=NAVY)
    for axis in (ax,bx):
        axis.set(yticks=range(4),yticklabels=labels)
        axis.invert_yaxis()
    ax.set(xlabel='Elapsed time in archived units',title='Certified prefix in green · pair distance ≤ 0.02')
    bx.set(xlabel='Elapsed time near scheduled capture',title='Independent first 95% (dot) and mirror time (bar)')
    return fig


def repetitions(data):
    fig,(ax,bx) = panel('Repeated admission risk under fresh independent challenges')
    rows = data['risk']
    x = [r['attempts'] for r in rows]
    ax.semilogx(x,[r['independent'] for r in rows],color=RED,label='Independent saturator')
    ax.scatter(x,[r['archived'] for r in rows],facecolors='none',edgecolors=NAVY,label='Archive 022')
    ax.semilogx(x,[r['union'] for r in rows],ls=':',color=TEAL,label='Union upper bound')
    ax.set(xlabel='Fresh attempts',ylabel='At least one accepted failure',title='K = 8, five sacrificed')
    ax.legend(frameon=False,loc='lower right')
    for count,col in ((1,TEAL),(1000,NAVY)):
        values = [r['minimum_K_union'] for r in data['attempt_budgets'] if r['sessions']==count]
        bx.plot(range(5),values,'o-',ms=4,color=col,label=f'{count:,} attempt'+('s' if count>1 else ''))
    bx.set(xticks=range(5),xticklabels=('1%','10⁻³','10⁻⁶','2⁻³²','2⁻¹²⁸'),
           xlabel='Global ideal admission target',ylabel='Minimum K for the union guarantee',
           title='Independent resource projection')
    bx.legend(frameon=False)
    return fig


def isolation(data):
    fig,(ax,bx) = panel('Preparation cost and device-wide isolation requirements')
    for code,c,label in (('uncoded',NAVY,'Uncoded'),('hamming4',TEAL,'Hamming')):
        rows = [r for r in data['resource_review'] if r['code']==code and not r['config'].startswith('C-')]
        ax.plot([r['K'] for r in rows],[r['chains'] for r in rows],'o-',ms=4,color=c,label=label)
        rows = [r for r in data['isolation'] if r['config']==('A' if code=='uncoded' else 'B')]
        bx.plot([100*r['fraction'] for r in rows],[r['per_loaded_chain']*1e9 for r in rows],
                'o-',ms=4,color=c,label=label)
    ax.set(xlabel='Prepared registers K',ylabel='Dual-rail chains including sacrifices',
           title='Independent counts at 257 bits and L = 64')
    bx.set(xlabel='Certificate duration preserved (%)',ylabel='Sufficient cap per chain (× 10⁻⁹)',
           title='Equal allocation over all loaded chains',xticks=(25,50,75,90))
    for axis in (ax,bx):
        axis.legend(frameon=False)
    return fig


def dependencies(data):
    fig,ax = plt.subplots(figsize=(10.2,4.5),layout='constrained')
    ax.axis('off')
    ax.set(xlim=(-.35,11),ylim=(-.9,5.05))
    fig.suptitle('Dependencies of the conditional escrow guarantees',fontsize=15,weight='bold',color=NAVY)
    inputs = ['Protected graph and clock','Honest masks and preparation','Selective disclosure and privacy',
              'Fixed relation and custody','Exact audit and mirror readout','Unique session validation']
    claims = [('Physical prefix',{0,1}),('Full early view',{0,1,2}),('Joint recovery',{0,3,4,5}),
              ('Agreement',{5})]
    for i,label in enumerate(inputs):
        ax.text(.05,3.75-i*.67,label,va='center',color=NAVY)
    for j,(name,reqs) in enumerate(claims):
        x = 4.2+1.87*j
        ax.text(x,4.38,name,ha='center',weight='bold',color=TEAL)
        for i in range(len(inputs)):
            ax.scatter(x,3.75-i*.67,s=74,color=TEAL if i in reqs else '#e1e8eb')
    ax.text(0,-.43,'Green marks an input to the argument. Hardware enforcement and cryptographic realization remain assumptions.',
            fontsize=9,color=GREY)
    return fig


def discrepancy(data):
    fig,(ax,bx) = panel('Dephasing discrepancy in the eight-cell control')
    for level,color in ((.001,TEAL),(.005,RED)):
        rows = [r for r in data['dephasing_grid'] if r['rate']==level]
        ax.plot([r['mirror_fraction'] for r in rows],[r['replay_minus_dense']*1e6 for r in rows],
                color=color,label=f'Rate {level}')
        rows = sorted((r for r in data['dephasing_corrections'] if r['rate']==level and
                       r['code']=='uncoded' and r['correlation']=='independent'),key=lambda r:r['k'])
        bx.plot([r['k'] for r in rows],[(r['corrected_correct']-float(r['archived_correct']))*1e6
                for r in rows],color=color,marker='o',ms=4,label=f'Rate {level}')
    ax.axhline(0.,lw=.7,color=GREY)
    ax.axvline(1.,ls=':',lw=.7,color=GREY)
    ax.set(xlabel='Time / mirror time',ylabel='Transfer difference in millionths',
           title='Archived routine replay minus dense exponential')
    bx.set(xlabel='Uncoded bits',ylabel='Complete recovery gain in millionths',
           title='Independent integration minus archive 020')
    for axis in (ax,bx):
        axis.legend(frameon=False)
    return fig


def figures(output,data):
    folder = output/'experiment_023_figures'
    folder.mkdir(exist_ok=True)
    with plt.rc_context({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False}):
        for i,draw in enumerate((reconstruction,timing,repetitions,isolation,dependencies,discrepancy),1):
            fig = draw(data)
            for ext in ('pdf','png'):
                fig.savefig(folder/f'{i:02}_{draw.__name__}.{ext}',dpi=300)
            plt.close(fig)
