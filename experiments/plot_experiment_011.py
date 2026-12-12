"""Publication figures for the voluntary and forced escrow branches."""

import matplotlib

matplotlib.use('Agg')

import matplotlib.pyplot as plt
import numpy as np


COLORS=('#12679D','#C54D26','#087A65','#795494')
KEYS=('A','B','C','D')


def frame(title,panels=2):
    fig,axes=plt.subplots(1,panels,figsize=(10.1,4.5),layout='constrained',squeeze=False)
    fig.suptitle(title,fontweight='bold')
    return fig,axes[0]


def grid(ax):
    ax.set_axisbelow(True)
    ax.grid(axis='y',linewidth=.7,c='#DDE5EA')


def verification_distributions(data):
    fig,axes=frame(r'Substituted pad with the genuine QET outcome held fixed, $Jt/\hbar=0.575$')
    for ax,(candidate,method,title) in zip(axes,(('D','qet','Independent registers, energy spectrum'),
                                                ('C','joint','Joint energy-sign and pad-sign readout'))):
        row=next(r for r in data['records'] if r['dynamics']=='SYK' and r['candidate']==candidate and
                 r['verifier']==method and r['clock']==.575 and r['claim']==0 and r['hypothesis']=='switched_pad')
        x=np.arange(row['bins'])
        ax.bar(x-.17,row['honest_pmf'],.33,color=COLORS[0],label='Honest pad')
        ax.bar(x+.17,row['attack_pmf'],.33,color=COLORS[1],label='Substituted pad')
        distance=.5*np.abs(np.asarray(row['honest_pmf'])-row['attack_pmf']).sum()
        total_variation='0 by construction' if candidate=='D' else f'{distance:.3g}'
        ax.set(title=f'{title}\nTotal variation {total_variation}',xlabel='Joint outcome / spectral bin',ylabel='Probability')
        ax.set_xticks(x[::max(1,len(x)//10)])
        ax.legend(fontsize=8)
        grid(ax)
    return fig


def architecture():
    fig,ax=plt.subplots(figsize=(10.4,4.8),layout='constrained')
    fig.suptitle('The same commitment feeds two alternative opening experiments',fontweight='bold')
    ax.set(xlim=(0,10),ylim=(0,5.1))
    ax.axis('off')
    def node(x,y,text,color):
        ax.text(x,y,text,ha='center',va='center',fontsize=10.5,
                bbox={'boxstyle':'round,pad=.52','facecolor':color,'edgecolor':'#435964','linewidth':.85})
    def edge(source,target):
        ax.annotate('',xy=target,xytext=source,arrowprops={'arrowstyle':'->','color':'#536977','lw':1.5})
    node(2,4.2,'Commit secret s\nPublish c = s XOR r', '#E8F2F8')
    node(2,2.55,'Prepare QET outcome m\nand timed pad register', '#E8F2F8')
    node(5.25,4.2,'Voluntary branch\nReveal r and m', '#FBECE7')
    node(8.25,4.2,'Verify claim\nAccept or reject', '#FBECE7')
    node(5.25,1.1,'Forced branch\nNo Alice message', '#E4F3ED')
    node(8.25,1.1,'Fixed decoder\nRecover r then s', '#E4F3ED')
    edge((2,3.83),(2,2.96))
    edge((3.3,2.78),(4.26,3.87))
    edge((3.3,2.26),(4.25,1.36))
    edge((6.45,4.2),(7.24,4.2))
    edge((6.43,1.1),(7.2,1.1))
    ax.text(6.93,2.55,'The two paths use the same prepared input.\nAn authenticated record must refer to the actual physical pad.',
            color='#314D59',ha='center',va='center',fontsize=10)
    return fig


def optimals(data):
    fig,axes=frame(r'Authentication at 95% honest acceptance, $Jt/\hbar=0.575$')
    methods=('messages','zero','qet','covariance','quantum')
    labels=('Messages','Zero rotation','QET feedback','Covariance energy','Accessible POVM')
    for ax,(flavor,title) in zip(axes,(('pairwise','Opposite pad with genuine outcome'),('family','Worst tested alternative on each fitted effect'))):
        x=np.arange(len(KEYS))
        for i,method in enumerate(methods):
            values=[]
            for c in KEYS:
                sub=[r['false_accept'] for r in data['verification'] if r['dynamics']=='SYK' and r['candidate']==c and
                       r['clock']==.575 and r['fit']==flavor and r['verifier']==method and
                       (flavor=='family' or r['hypothesis']=='switched_pad')]
                values.append(max(sub))
            ax.bar(x+(i-2)*.15,values,width=.143,color=(*COLORS,'#435A68')[i],label=labels[i])
        ax.axhline(.95,ls=':',c='#667D8B')
        ax.set(xticks=x,xticklabels=KEYS,ylim=(0,1.03),ylabel='False acceptance probability',title=title,xlabel='Candidate')
        grid(ax)
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=5,loc='outside lower center',fontsize=8)
    return fig


def choose(data,key,metric='inconsistency_gap',clock=None):
    options={'A':'quantum','B':'tag','C':'joint','D':'qet'}
    group=[r for r in data['adversarial'] if r['candidate']==key and r['dynamics']=='SYK' and
           r['verifier']==options[key] and (clock is None or r['clock']==clock) and
           r['fit']=='family' and r['copies']==1000]
    return max(group,key=lambda r:r[metric])


def consistency_plot(data):
    fig,axes=frame('Binding and consistency are distinct in the two-branch game')
    rows=[choose(data,c) for c in KEYS]
    binding=[choose(data,c,'binding_violation') for c in KEYS]
    for ax,fields,labels,title in (
            (axes[0],('binding_violation','inconsistency_gap'),('Same-strategy binding violation','Cross-branch inconsistency gap'),'Maximum over tested strategies and opening times'),
            (axes[1],('p0','p1','q0','q1'),('Voluntary p₀','Voluntary p₁','Forced q₀','Forced q₁'),'Marginals for each largest inconsistency gap')):
        x=np.arange(len(KEYS));n=len(fields)
        for i,(field,label) in enumerate(zip(fields,labels)):
            comparison=binding if field=='binding_violation' else rows
            ax.bar(x+(i-(n-1)/2)*.18,[r[field] for r in comparison],width=.17,color=COLORS[i],label=label)
        ax.set(xticks=x,xticklabels=KEYS,title=title,xlabel='Candidate',ylabel='Probability or violation',ylim=(0,1.06))
        ax.legend(fontsize=7.5,loc='upper center',bbox_to_anchor=(.5,-.21),ncol=2,frameon=False)
        grid(ax)
    return fig


def hiding_plot(data):
    fig,axes=frame('Additional evidence can change hiding or forced recovery')
    for c,mode,label,color in (('A','SYK','A, conditioned instrument',COLORS[0]),('B','SYK','B, readable tag',COLORS[1]),
                                ('D','SYK','D, SYK',COLORS[2]),('D','quadratic','D, quadratic',COLORS[3])):
        rows=[r for r in data['hiding'] if r['copies']==1000 and r['candidate']==c and r['dynamics']==mode]
        for ax,key in zip(axes,('passive_P_guess_upper','prescribed_forced_P_correct')):
            ax.plot([r['clock'] for r in rows],[r[key] for r in rows],color=color,label=label,lw=1.25)
    for ax,(threshold,title) in zip(axes,((.51,'Passive upper bound, with public transcript'),(.95,'Fixed autonomous decoder'))):
        ax.axhline(threshold,ls=':',c='#536977',lw=1)
        ax.set_xscale('symlog',linthresh=.01)
        ax.set_xticks((0,.1,1,10,100),('0','0.1','1','10','100'))
        ax.set(xlim=(0,100),ylim=(.475,1.025),title=title,xlabel=r'Elapsed time $Jt/\hbar$',ylabel='Probability')
        grid(ax)
    axes[0].legend(fontsize=8,loc='center left')
    return fig


def trust_plot(data):
    fig,axes=frame('Voluntary authenticity and physical custody')
    compared=[r for r in data['trusted_external'] if r['dynamics']=='SYK']
    base=choose(data,'D',clock=.575)
    labels=['Untrusted','Trusted / honest','Trusted / wrong input','Commitment / honest','Commitment / wrong input']
    values=[base,*compared]
    for ax,fields,legend,title in ((axes[0],('p0','p1'),('Voluntary 0','Voluntary 1'),'Voluntary openings'),
                                    (axes[1],('q0','q1','q_fail'),('Forced 0','Forced 1','Rejected input'),'Autonomous outcomes')):
        x=np.arange(len(labels));n=len(fields)
        for i,(key,name) in enumerate(zip(fields,legend)):
            probs=[r[key] if r else 0. for r in values]
            ax.bar(x+(i-(n-1)/2)*.22,probs,width=.205,color=COLORS[i],label=name)
        ax.set_xticks(x,labels,rotation=31,ha='right',fontsize=8)
        ax.set_ylim(0,1.06);ax.set_title(title);ax.set_ylabel('Probability')
        ax.legend(fontsize=7.7,loc='upper center',bbox_to_anchor=(.5,-.33),ncol=len(fields),frameon=False)
        grid(ax)
    return fig


def plots(output,data):
    target=output/'experiment_011_figures';target.mkdir(exist_ok=True)
    names=[]
    with plt.rc_context({'font.size':9.5,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}):
        figures=(('01_distributions',verification_distributions(data)),('02_architecture',architecture()),
                 ('03_verification',optimals(data)),('04_consistency',consistency_plot(data)),
                 ('05_hiding_and_forcing',hiding_plot(data)),('06_certification_controls',trust_plot(data)))
        for label,fig in figures:
            for ext in ('pdf','png'):
                path=target/f'experiment_011_{label}.{ext}'
                fig.savefig(path,dpi=300,facecolor='white')
                names.append(path.relative_to(output).as_posix())
            plt.close(fig)
    return names
