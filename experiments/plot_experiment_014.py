"""Figures for Experiment 014."""

import matplotlib
matplotlib.use('Agg')

import matplotlib.pyplot as plt
import numpy as np


BLUE='#216589'
GREEN='#08796D'
RED='#B14B31'
PURPLE='#63528F'
GRAY='#526B78'
COLORS=(RED,BLUE,PURPLE,GREEN)
LABEL=('A · Disclosure','B · Masked audit','C · Parity','D · Certified')


def take(rows,**filters):
    return [r for r in rows if all(r[k]==v for k,v in filters.items())]


def pair(title):
    fig,axes=plt.subplots(1,2,figsize=(10.4,4.4),layout='constrained')
    fig.suptitle(title,fontweight='bold')
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#DFE8EB',lw=.7)
    return fig,axes


def legend(ax,cols=2):
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.19),ncol=cols,frameon=False,fontsize=8)


def architecture(_):
    fig,ax=plt.subplots(figsize=(10.5,4.2),layout='constrained')
    fig.suptitle('Audit selection follows protected deposit',fontweight='bold')
    ax.set(xlim=(0,10),ylim=(0,5))
    ax.axis('off')
    def node(x,y,label,color):
        ax.text(x,y,label,ha='center',va='center',fontsize=10,
                bbox={'boxstyle':'round,pad=.47','facecolor':color,'edgecolor':'#62808F'})
    def edge(a,b):
        ax.annotate('',xy=b,xytext=a,arrowprops={'arrowstyle':'->','color':GRAY,'lw':1.3})
    node(1.15,2.6,'Publish salted\ncommitments','#EBF3F6')
    node(3.25,2.6,'Deposit K registers\nBegin custody','#EBF3F6')
    node(5.4,2.6,'Choose a indices\nUniform challenge','#EBF3F6')
    node(7.8,3.73,'Audit selected sites\nAbort on failure','#F8EBE5')
    node(7.8,1.3,'Retain K − a sites\nPublish retained masks','#E5F5EF')
    node(9.3,3.0,'Early check','#E5F5EF')
    node(9.3,1.3,'Fixed later\nrelease','#E5F5EF')
    edge((1.95,2.6),(2.38,2.6))
    edge((4.16,2.6),(4.52,2.6))
    edge((6.23,2.85),(6.98,3.48))
    edge((6.23,2.35),(6.98,1.58))
    edge((7.8,3.39),(7.8,1.75))
    ax.text(7.91,2.61,'Pass',color=GRAY,fontsize=8,va='center')
    edge((8.33,1.65),(8.89,2.74))
    edge((8.69,1.3),(8.86,1.3))
    ax.text(5.4,.48,'Retained rails remain in custody. Forced opening requires no new message.',
            ha='center',color=GRAY,fontsize=9)
    return fig


def audit(data):
    fig,(ax,bx)=pair('Admission completeness and soundness')
    joint=take(data['controls'],dynamics='SYK',method='joint_qet')[0]
    direct=take(data['controls'],dynamics='SYK',method='direct')[0]
    rows=take(data['admission'],candidate='C',dynamics='SYK')
    x=np.arange(4)
    good=(direct['pass'],joint['pass'],min(r['honest'] for r in rows),1.)
    wrong=(direct['wrong_audit_pass'],joint['wrong_audit_pass'],min(r['global_wrong_accept'] for r in rows),0.)
    ax.bar(x-.17,good,.32,label='Honest',color=BLUE)
    ax.bar(x+.17,wrong,.32,label='Global bit inverted',color=RED)
    ax.set_xticks(x,['Direct','Joint QET','Pair parity','Certified'])
    ax.set(title='One measured audit unit',ylabel='Acceptance probability',ylim=(0,1.03))
    legend(ax)
    # The optimized parity detector’s contrast is visible at its proper scale.
    contrasts=[r['honest']-r['inconsistent_parity_accept'] for r in rows]
    bx.plot(np.arange(len(rows)),np.array(contrasts)*1e6,'.',color=PURPLE,label='One site inverted')
    bx.axhline(0.,color=RED,label='Both sites inverted')
    bx.set(title='Pair parity contrast by key pair and claim',xlabel='Key and parity configuration',
           ylabel='Acceptance difference (millionths)')
    legend(bx)
    return fig


def hiding(data):
    fig,(a,b)=pair('Honest hiding with the audit transcript')
    keys=('hash','deposit','selection','messages','pass')
    for c,label,color in zip('ABCD',LABEL,COLORS):
        m=take(data['hiding'],candidate=c,K=1100)
        h=[take(m,stage=k)[0]['upper'] for k in keys]
        a.plot(range(len(keys)),h,'o-',ms=3,label=label,color=color)
    pts=take(data['hiding'],candidate='B',K=1100,stage='through_lock')
    b.step([r['clock'] for r in pts],[r['upper'] for r in pts],where='post',color=BLUE,label='B, C and D')
    b.scatter([pts[-1]['clock']],[pts[-1]['upper']],color=BLUE,s=15,zorder=4)
    a.set_xticks(range(len(keys)),['Hash','Deposit','Select','Messages','Pass'])
    a.set(title='Protocol stages',ylabel='Passive guessing upper bound',ylim=(.49,1.02))
    b.set(title='Masked, parity and certified stages',xlabel=r'$Jt/\hbar$',ylabel='Passive guessing upper bound',
          ylim=(.499,.513))
    for ax in (a,b):
        ax.axhline(.51,ls=':',color=GRAY)
        legend(ax)
    return fig


def sampling(data):
    fig,(a,b)=pair('Classical sampling benchmark and physical attacks')
    for case,label,color in zip(('single','quarter','wrong_majority'),('One inconsistent','Quarter inconsistent','Wrong retained majority'),
                                (BLUE,RED,PURPLE)):
        pts=take(data['sampling'],K=8,case=case)
        t=[r['audit'] for r in pts]
        a.plot(t,[r['exact_miss'] for r in pts],'-',label=label,color=color)
        a.plot(t,[r['monte_carlo'] for r in pts],'.',color=color)
    a.set(title='Perfect classical audit, K = 8',xlabel='Audited',ylabel='Probability of no detection',ylim=(0,1.04))
    legend(a)
    pts=[r for r in data['postselection'] if r['type']=='whole-batch spectral witness, local_keys']
    collections=take(data['budget'],regime='equal total small',candidate='C')
    b.plot([r['a'] for r in pts],[r['admit'] for r in pts],'.-',color=RED,label='B, full-deposit witness')
    b.plot([r['audit'] for r in collections],[r['global_flip_audit_lower'] for r in collections],
           's-',ms=3,color=PURPLE,label='C, inverted whole batch')
    b.set(title='Tested physical deposits, K = 8',xlabel='Audited',ylabel='Audit pass probability',ylim=(0,1.04))
    legend(b)
    return fig


def errors(data):
    fig,(a,b)=pair('Unconditional security gaps versus audit budget')
    for ax,regime in ((a,'equal total reference'),(b,'equal retained reference')):
        bb=take(data['budget'],regime=regime,candidate='B')
        c=take(data['budget'],regime=regime,candidate='C')
        t=[r['audit'] for r in bb]
        ax.plot(t,[r['all_snapshot_verifiers_gap_lower'] for r in bb],'.-',color=BLUE,label='Any snapshot test, consistency')
        ax.plot(t,[r['consistency_lower_unconditional'] for r in c],'.-',color=RED,label='C, consistency attack')
        ax.plot(t,[r['physical_binding_lower_joint'] for r in bb],'.-',color=PURPLE,label='B, physical binding')
        ax.axhline(.025,color=GRAY,ls=':',label='Consistency target')
        ax.set(title=regime.capitalize(),xlabel='Audited',ylabel='Probability gap lower bound',ylim=(0,1.03))
        legend(ax)
    return fig


def resources(data):
    fig,(a,b)=pair('Audit cost and autonomous decoding')
    for ax,regime in ((a,'equal total reference'),(b,'equal retained reference')):
        pts=take(data['budget'],regime=regime,candidate='D')
        x=[r['rails'] if ax is b else r['audit'] for r in pts]
        ax.plot(x,[r['honest_forced_window_min'] for r in pts],'.-',lw=1.3,color=GREEN,label='Worst key, public swaps averaged')
        ax.plot(x,[r['certified_fixed_transcript_forced_lower'] for r in pts],'.-',lw=1.3,color=PURPLE,
                label='Certified source, worst fixed mask')
        ax.axhline(.95,color=GRAY,ls=':')
        low=min(r['certified_fixed_transcript_forced_lower'] for r in pts)
        ax.set(title='2,000 total rails' if ax is a else '1,000 retained composite trials',
               xlabel='Audited composite trials' if ax is a else 'Total physical rail preparations',
               ylabel='Forced correctness lower bound',ylim=(max(0.,min(.84,low-.045)),1.01))
        legend(ax,1)
    return fig


def trust(data):
    fig,(a,b)=pair('Physical admission versus trusted provenance')
    for ax,fields,labs,title in (
            (a,('honest_admit','global_flip_audit_lower'),('Honest admitted','Wrong batch admitted'),'Audit outcomes'),
            (b,('global_flip_joint_voluntary_lower','global_flip_joint_forced_opposite_lower'),
             ('Pass and voluntary accept','Pass and force opposite'),'Alternative branch outcomes')):
        row=[take(data['budget'],candidate=c,regime='equal retained reference',audit=100)[0] for c in 'ABCD']
        x=np.arange(4)
        for j,(key,label,color) in enumerate(zip(fields,labs,(BLUE,RED))):
            ax.bar(x+(j-.5)*.32,[r[key] for r in row],width=.30,color=color,label=label)
        ax.set_xticks(x,['A','B','C','D'])
        ax.set(title=title,ylabel='Unconditional probability or lower bound',ylim=(0,1.04))
        legend(ax)
    return fig


def controls(data):
    fig,(a,b)=pair('Matched dynamics and QET feedback')
    schemes=('SYK','quadratic','decoupled')
    X=np.arange(3)
    for j,(method,c) in enumerate(zip(('direct','joint_zero','joint_qet'),(BLUE,PURPLE,RED))):
        rows=[take(data['controls'],dynamics=k,method=method)[0] for k in schemes]
        a.bar(X+(j-1)*.22,[r['wrong_audit_pass'] for r in rows],width=.21,color=c,label=method.replace('_',' '))
    rows=[take(data['controls'],dynamics=k,candidate='D')[0] for k in schemes]
    b.bar(X,[r['forced'] for r in rows],width=.5,color=GREEN,label='Certified honest source')
    b.axhline(.95,color=GRAY,ls=':')
    for ax,title in ((a,'Minimum inverted-input audit acceptance'),(b,'Worst-key release across sampled window')):
        ax.set_xticks(X,['SYK','Quadratic','Decoupled'])
        ax.set(title=title,ylabel='Probability',ylim=(0,1.03))
        legend(ax)
    return fig


def plots(output,data):
    path=output/'experiment_014_figures'
    path.mkdir(exist_ok=True)
    charts=(('01_protocol',architecture),('02_admission',audit),('03_hiding',hiding),
            ('04_sampling',sampling),('05_consistency',errors),('06_resources',resources),
            ('07_certification',trust),('08_controls',controls))
    names=[]
    with plt.rc_context({'font.size':9.4,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}):
        for slug,draw in charts:
            fig=draw(data)
            for extension in ('pdf','png'):
                dest=path/f'experiment_014_{slug}.{extension}'
                fig.savefig(dest,dpi=300,facecolor='white')
                names.append(dest.relative_to(output).as_posix())
            plt.close(fig)
    return names
