"""Publication figures for Experiment 013."""

import csv

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from experiments.experiment_002_temporal_commitment import ROOT


COLORS=('#17658C','#087B68','#B94C32')
GRAY='#596D77'
LABEL={'reference':'Existing encoding','local_keys':'Local rotations','masked_keys':'Masked rotations'}
SUITES=tuple(LABEL)


def select(rows,**filters):
    return [r for r in rows if all(r[k]==v for k,v in filters.items())]


def frame(title,shape=(1,2),height=4.3):
    fig,axes=plt.subplots(*shape,figsize=(10.5,height),layout='constrained',squeeze=False)
    fig.suptitle(title,fontweight='bold')
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#DFE8ED',lw=.65)
    return fig,list(axes.flat)


def architecture(_):
    fig,ax=plt.subplots(figsize=(10.5,4.3),layout='constrained')
    fig.suptitle('One deposit, two alternative opening branches',fontweight='bold')
    ax.axis('off')
    ax.set(xlim=(0,10),ylim=(0,5))
    def node(x,y,s,color):
        ax.text(x,y,s,ha='center',va='center',fontsize=10.3,
                bbox={'boxstyle':'round,pad=.54','facecolor':color,'edgecolor':'#648090'})
    def edge(src,dst):
        ax.annotate('',xy=dst,xytext=src,arrowprops={'arrowstyle':'->','color':GRAY,'lw':1.45})
    node(1.45,2.5,'Prepare both rails\nFix mask and swaps','#E8F3F8')
    node(4.05,2.5,'Protected custody\nEvolve under fixed H','#E8F3F8')
    node(6.56,3.82,'Reveal bit and key','#F8EDE8')
    node(8.81,3.82,'Verify against\naccessible deposit','#F8EDE8')
    node(6.56,1.18,'No message','#E5F3EF')
    node(8.81,1.18,'Apply frozen decoder\nat release','#E5F3EF')
    edge((2.44,2.5),(3.0,2.5))
    edge((5.02,2.74),(5.8,3.66))
    edge((5.02,2.26),(5.8,1.34))
    edge((7.34,3.82),(7.96,3.82))
    edge((7.2,1.18),(7.77,1.18))
    ax.text(4.05,1.49,'Alice may retain a private reference',ha='center',va='center',color=GRAY,fontsize=9)
    ax.text(7.69,2.55,'Bob has the same physical access in both branches',ha='center',va='center',color=GRAY,fontsize=9)
    return fig


def time_curves(data):
    fig,(a,b)=frame('Early hiding and key-blind release in SYK')
    for c,s in zip(COLORS,SUITES):
        rows=select(data['curves'],dynamics='SYK',suite=s,copies=1000)
        early=[r for r in rows if r['clock']<=.8]
        a.plot([r['clock'] for r in early],[r['passive_guess_upper'] for r in early],'.-',ms=2,label=LABEL[s],c=c)
        late=[r for r in rows if 3.9<=r['clock']<=6.]
        b.plot([r['clock'] for r in late],[r['forced_worst_full_key'] for r in late],'.-',ms=2,label=LABEL[s],c=c)
        if s=='reference':
            b.plot([r['clock'] for r in late],[r['forced_iid_keys'] for r in late],'--',lw=1,c=c,label='Existing, IID keys')
    a.axvline(.575,color=GRAY,ls=':')
    a.axhline(.51,color=GRAY,ls='--',lw=.9)
    a.set(title='Passive guessing upper bounds',xlabel=r'$Jt/\hbar$',ylabel='Guessing probability',ylim=(.499,.53))
    b.axvspan(4.475,5.575,alpha=.12,color=COLORS[0])
    b.axhline(.95,color=GRAY,ls='--',lw=.9)
    b.set(title='Worst complete key, plus reference average',xlabel=r'$Jt/\hbar$',ylabel='Decoding correctness',ylim=(.45,1.015))
    a.legend(fontsize=8)
    b.legend(loc='lower right',fontsize=8)
    return fig


def verification(data):
    fig,axes=frame('Direct verification and crossed openings')
    for ax,s in zip(axes,('reference','masked_keys')):
        rows=select(data['verifiers'],dynamics='SYK',suite=s,method='direct')
        times=sorted({r['clock'] for r in rows})
        for field,out,c,choose in (('honest','Honest minimum',COLORS[0],min),
                                    ('opposite_same_key','Same key, opposite bit',COLORS[1],max),
                                    ('best_opposite','Best substituted key',COLORS[2],max)):
            ax.plot(times,[choose(r[field] for r in select(rows,clock=t)) for t in times],'.-',color=c,label=out)
        ax.axvline(.575,color=GRAY,ls=':',lw=.9)
        joint=select(data['verifiers'],dynamics='SYK',suite=s,method='joint_qet',clock=.575)
        ax.scatter([.575],[max(r['best_opposite'] for r in joint)],color=GRAY,marker='x',zorder=5,label='Joint QET check at 0.575')
        ax.set(title=LABEL[s],xlabel=r'Opening clock $Jt/\hbar$',ylabel='One-copy acceptance',ylim=(.9,.954))
        ax.legend(loc='upper center',bbox_to_anchor=(.5,-.22),fontsize=8,ncol=2,frameon=False)
    return fig


def frontier(data):
    fig,axes=frame('Completeness versus consistency at the common opening clock')
    with (ROOT/'results'/'experiment_012_frontier.csv').open(newline='') as stream:
        previous=list(csv.DictReader(stream))
    for ax,n in zip(axes,(1,1000)):
        for s,c in zip(SUITES,COLORS):
            group=select(data['frontier'],dynamics='SYK',suite=s,copies=n)
            ax.plot([r['alpha'] for r in group],[r['epsilon_lower'] for r in group],'.-',color=c,label=LABEL[s])
        if n==1:
            group=[r for r in previous if r['dynamics']=='SYK' and r['candidate']=='D' and r['claim']=='0']
            ax.plot([float(r['alpha']) for r in group],[float(r['epsilon_lower']) for r in group],'--',color=GRAY,label='012, QET rail only')
        else:
            ax.plot([.95],[.883531287170025],marker='s',color=GRAY,linestyle='none',label='012, both rails')
        ax.scatter([.95],[.025],marker='x',color='black',label='Target',zorder=6)
        ax.set(title=f'{n:,} preparation'+('s' if n>1 else ''),xlabel='Required honest completeness',
               ylabel='Lower bound on optimal consistency error',ylim=(0,1.02))
        ax.legend(fontsize=8,loc='upper left')
    return fig


def attacks(data):
    fig,(a,b)=frame('Key substitution and arbitrary input attacks')
    x=np.arange(3)
    state=[]
    steer=[]
    cross=[]
    spectral=[]
    for s in SUITES:
        rows=select(data['attacks'],dynamics='SYK',suite=s,method='direct',copies=1,strategy='key search from honest deposit')
        state.append(max(r['binding_lower'] for r in rows))
        steer.append(select(data['collective'],dynamics='SYK',suite=s,copies=1,case='all keys, steering SDP')[0]['binding_lower'])
        rows=select(data['attacks'],dynamics='SYK',suite=s,method='direct',copies=1000)
        cross.append(max(r['epsilon_lower'] for r in rows if r['strategy']=='key search from honest deposit'))
        spectral.append(max(r['epsilon_lower'] for r in rows if r['strategy']=='repeated spectral eigenstate'))
    for ax,left,right,names,title,target in (
            (a,state,steer,('Key search','Steering SDP'),'One-copy binding violation',.05),
            (b,cross,spectral,('Key search','Repeated eigenstate'),'1,000-copy consistency error',.025)):
        ax.bar(x-.18,left,.34,label=names[0],color=COLORS[0])
        ax.bar(x+.18,right,.34,label=names[1],color=COLORS[2])
        ax.axhline(target,color=GRAY,ls=':',lw=1)
        ax.set_xticks(x,['Existing','Local','Masked'])
        ax.set(title=title,ylabel='Achievable lower bound',ylim=(0,1.04))
        ax.legend(fontsize=8,loc='upper center',bbox_to_anchor=(.5,-.15),ncol=2,frameon=False)
    return fig


def feasibility(data):
    fig,axes=frame('Joint early-opening criteria at 1,000 composite preparations',(1,3),4.4)
    for ax,s in zip(axes,SUITES):
        r=select(data['operating'],dynamics='SYK',suite=s,method='direct')[0]
        values=[r[k] for k in ('hiding_upper_prefix','honest_worst','worst_key_bit_time','epsilon_lower','binding_lower')]
        targets=(.51,.95,.95,.025,.05)
        x=np.arange(len(values))
        ax.bar(x,values,color=[COLORS[0]]*3+[COLORS[2]]*2)
        ax.scatter(x,targets,marker='_',s=240,color='black',label='Threshold',zorder=5)
        ax.set_xticks(x,['Hiding\nupper','Voluntary\nminimum','Forced\nworst key','Consistency\nlower','Binding\nlower'],
                      fontsize=7)
        ax.set(title=LABEL[s],ylim=(0,1.05),ylabel='Probability or violation' if s=='reference' else '')
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,fontsize=8,loc='outside lower center',frameon=False)
    return fig


def controls(data):
    fig,(a,b)=frame('Matched dynamics and QET ablation at the opening clock')
    kinds=('SYK','quadratic','decoupled')
    X=np.arange(3)
    variants=('direct','joint_zero','joint_qet')
    for i,(m,col) in enumerate(zip(variants,COLORS)):
        y=[max(r['best_opposite'] for r in select(data['verifiers'],dynamics=k,suite='reference',clock=.575,method=m)) for k in kinds]
        a.bar(X+(i-1)*.22,y,.21,color=col,label=('Direct pad','Joint, zero rotation','Joint, QET')[i])
    for i,(s,col) in enumerate(zip(SUITES,COLORS)):
        y=[select(data['operating'],dynamics=k,suite=s,method='direct')[0]['worst_key_bit_time'] for k in kinds]
        b.bar(X+(i-1)*.22,y,.21,color=col,label=LABEL[s])
    for ax,title in ((a,'Worst substituted-key acceptance'),(b,'Worst-key forced correctness')):
        ax.set(ylim=(0,1.05),title=title,ylabel='Probability')
        ax.set_xticks(X,['SYK','Quadratic','Decoupled'])
        ax.legend(fontsize=8,loc='upper center',bbox_to_anchor=(.5,-.15),ncol=2,frameon=False)
    return fig


def robustness(data):
    fig,axes=frame('Transfer to 20 held-out disorders')
    for ax,field,title,target in zip(axes,('passive_upper_at_open','worst_key_bit_time'),
                                    ('Passive bound at opening','Worst-key autonomous correctness'),(.51,.95)):
        rows=select(data['heldout'],suite='local_keys')
        for i,(region,mode) in enumerate((('I','frozen'),('I','recalibrated'),('II','frozen'),('II','recalibrated'))):
            sub=select(rows,region=region,calibration=mode)
            points=[r[field] for r in sub if r['seed']!=7]
            ax.scatter(np.linspace(i-.13,i+.13,len(points)),points,s=14,c=COLORS[i//2],alpha=.55)
            ax.scatter([i],[sub[0][field]],marker='D',s=34,c='black',label='Seed 7' if i==0 else None)
        ax.axhline(target,color=GRAY,ls='--',lw=.9)
        ax.set_xticks(np.arange(4),['I frozen','I recalibrated','II frozen','II recalibrated'],rotation=14)
        ax.set(title=title,ylabel='Probability')
        ax.legend(fontsize=8)
    return fig


def plots(output,data):
    directory=output/'experiment_013_figures'
    directory.mkdir(exist_ok=True)
    functions=(('01_protocol',architecture),('02_timing',time_curves),('03_verification',verification),
               ('04_frontier',frontier),('05_attacks',attacks),('06_feasibility',feasibility),
               ('07_controls',controls),('08_robustness',robustness))
    names=[]
    with plt.rc_context({'font.size':9.3,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}):
        for slug,draw in functions:
            fig=draw(data)
            for ext in ('pdf','png'):
                path=directory/f'experiment_013_{slug}.{ext}'
                fig.savefig(path,dpi=300,facecolor='white')
                names.append(path.relative_to(output).as_posix())
            plt.close(fig)
    return names
