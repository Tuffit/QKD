"""Six publication figures for the protected-custody numerical comparison."""

import matplotlib

matplotlib.use('Agg')

import matplotlib.pyplot as plt
import numpy as np


BLUE='#17658C'
RED='#BD482D'
GREEN='#087D6B'
PURPLE='#695095'
GRAY='#546873'


def frame(title):
    fig,axes=plt.subplots(1,2,figsize=(10.3,4.45),layout='constrained')
    fig.suptitle(title,fontweight='bold')
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#DAE5EC',lw=.75)
    return fig,axes


def select(rows,**labels):
    return [r for r in rows if all(r[k]==v for k,v in labels.items())]


def grouped(data,kind,candidate,method,t):
    return select(data['spectra'],dynamics=kind,candidate=candidate,method=method,clock=t)


def magnitude(rows,field):
    return max(r[field] for r in rows)


def time_plot(data):
    fig,axes=frame('Full-space inconsistency under protected custody')
    for ax,c,title in zip(axes,'AD',('A  Conditioned instrument','D  Independent rails')):
        methods=(('qet','QET energy',RED),('messages','Messages alone',GRAY))
        methods+=((('povm','Accessible POVM',BLUE),) if c=='A' else (('pulse',r'$\pi/8$ feedback',BLUE),))
        for method,name,color in methods:
            ss=select(data['spectra'],dynamics='SYK',candidate=c,method=method)
            ts=sorted({r['clock'] for r in ss})
            ax.plot(ts,[magnitude(select(ss,clock=t),'epsilon_full') for t in ts],'.-',label=name,color=color,lw=1.3)
        ax.axhline(.025,color=GREEN,ls=':',label='Target 0.025')
        ax.set_xscale('symlog',linthresh=.01)
        ax.set(xlim=(0,4.25),ylim=(0,1.03),title=title,
               xlabel=r'Voluntary opening time $Jt/\hbar$',ylabel=r'Maximum $\lambda_+(E-F)$')
        ax.set_xticks([0,.01,.1,1,4],['0','0.01','0.1','1','4'])
        ax.legend(loc='lower center',fontsize=8,ncol=2)
    return fig


def frontier_plot(data):
    fig,axes=frame(r'Completeness and consistency at $Jt/\hbar=0.575$')
    for ax,c,title in zip(axes,'AD',('A  Full accessible algebra','D  Energy-meter support')):
        records=select(data['frontier'],dynamics='SYK',candidate=c)
        alpha=sorted({r['alpha'] for r in records})
        lo=[magnitude(select(records,alpha=a),'epsilon_lower') for a in alpha]
        hi=[magnitude(select(records,alpha=a),'epsilon_upper') for a in alpha]
        ax.fill_between(alpha,lo,hi,color=BLUE,alpha=.15,label='Certified interval')
        ax.plot(alpha,lo,'.--',color=BLUE,label='Dual lower bound')
        ax.plot(alpha,hi,'.-',color=RED,label='Feasible POVM')
        if c=='D':
            joint=select(data['joint_access'],dynamics='SYK')
            bound=[magnitude(select(joint,alpha=a),'epsilon_lower') for a in alpha]
            ax.plot(alpha,bound,'--',color=PURPLE,label='Both rails, lower bound')
        ax.scatter([.95],[.025],marker='x',s=45,color=GREEN,label='Research target',zorder=5)
        ax.set(title=title,xlabel='Honest acceptance required',ylabel=r'Optimal consistency error $\epsilon$',ylim=(0,1.02))
    for ax in axes:
        ax.legend(fontsize=8,loc='upper left')
    return fig


def attack_plot(data):
    fig,axes=frame('Protected custody still permits inconsistent openings')
    labels=['A, POVM','A, constrained','D, QET energy','D, constrained']
    entries=(('A','povm'),('A','sdp'),('D','qet'),('D','sdp'))
    x=np.arange(len(entries))
    largest=[magnitude(grouped(data,'SYK',c,m,.575),'epsilon_full') for c,m in entries]
    witnessed=[]
    for c,m in entries:
        rows=grouped(data,'SYK',c,m,.575)
        a=[next(r for r in rows if r['claim']==b) for b in (0,1)]
        witnessed.append(max(0.,*(r['honest_crossed_accept']+a[b^1]['honest_forced_correct']-1 for b,r in enumerate(a))))
    axes[0].bar(x-.17,witnessed,width=.33,color=GRAY,label='Crossed honest input')
    axes[0].bar(x+.17,largest,width=.33,color=RED,label='Full-space eigenstate')
    axes[0].set(title='One-copy inconsistency at 0.575',ylabel='Inconsistency gap',ylim=(0,1.02))
    steering=[select(data['steering'],dynamics='SYK',candidate=c,method=m,clock=.575,copies=1)[0] for c,m in entries]
    axes[1].bar(x-.17,[r['lower'] for r in steering],width=.33,color=BLUE,label='Feasible steering attack')
    axes[1].bar(x+.17,[r['upper'] for r in steering],width=.33,color=GREEN,label='Binding SDP certificate')
    axes[1].set(title='One-copy binding at 0.575',ylabel='Binding violation',ylim=(0,1.02))
    for ax in axes:
        ax.set_xticks(x,labels,rotation=22,ha='right')
        ax.legend(fontsize=8,loc='upper center',bbox_to_anchor=(.5,-.22),ncol=2,frameon=False)
    return fig


def span_plot(data):
    fig,axes=frame('Restricting Alice to the honest span can miss the worst case')
    colors={'povm':BLUE,'qet':RED,'sdp':GREEN,'messages':GRAY,'pulse':PURPLE}
    for ax,c,title in zip(axes,'AD',('A  64-dimensional deposit','D  16,384-dimensional deposit')):
        rows=select(data['spectra'],dynamics='SYK',candidate=c)
        ax.plot([0,1],[0,1],':',color='#8C9BA3',lw=1.)
        for method,color in colors.items():
            r=select(rows,method=method)
            if r:
                ax.scatter([x['epsilon_honest_span'] for x in r],[x['epsilon_full'] for x in r],
                           color=color,s=22,alpha=.65,label=method.upper() if method in ('qet','povm','sdp') else method)
        ax.set(title=title,xlabel='Maximum on the honest preparation span',ylabel='Maximum on the full allowed space',
               xlim=(-.025,1.025),ylim=(-.025,1.025))
        ax.legend(fontsize=8,loc='upper left',ncol=2)
    return fig


def controls_plot(data):
    fig,axes=frame(r'QET and matched Hamiltonian controls at $Jt/\hbar=0.575$')
    names=('SYK','quadratic','decoupled')
    x=np.arange(3)
    methods=(('zero','Zero rotation',GRAY),('qet','Calibrated QET',RED),('pulse',r'$\pi/8$ pulse',PURPLE),('sdp','Constrained POVM',BLUE))
    for i,(m,desc,color) in enumerate(methods):
        values=[magnitude(grouped(data,k,'A',m,.575),'epsilon_full') for k in names]
        axes[0].bar(x+(i-1.5)*.18,values,width=.17,label=desc,color=color)
        if m!='sdp':
            values=[max(abs(r['mean_meter_energy_reduction']) for r in select(data['work'],dynamics=k,candidate='A',method=m)) for k in names]
            axes[1].bar(x+(i-1)*.2,values,width=.19,label=desc,color=color)
    axes[0].set(title='A  Worst-case inconsistency',ylabel=r'Full-space $epsilon$',ylim=(0,1.04))
    axes[1].set(title='A  Magnitude of mean meter energy change',ylabel='Energy in model units')
    for ax in axes:
        ax.set_xticks(x,['SYK','Quadratic','Decoupled'])
        ax.legend(loc='upper center',bbox_to_anchor=(.5,-.13),fontsize=8,ncol=2,frameon=False)
    return fig


def trust_plot(data):
    fig,axes=frame('What custody and certification change')
    rows=select(data['trust'],dynamics='SYK')
    pick=[select(rows,trust_model='I')[0],select(rows,architecture='independent')[0],
          select(rows,trust_model='II + Pedersen',case='inconsistent_physical_input')[0],
          select(rows,trust_model='III',case='honest')[0],select(rows,architecture='same_readout')[0]]
    names=('Unrestricted','Protected','Protected +\nPedersen','Certified','Protected,\nat release')
    x=np.arange(len(pick))
    for ax,fields,title in ((axes[0],('p0','p1'),'Voluntary open probabilities'),
                             (axes[1],('q0','q1'),'Alternative autonomous outcomes')):
        for i,(field,color) in enumerate(zip(fields,(BLUE,RED))):
            ax.bar(x+(i-.5)*.29,[r[field] for r in pick],width=.28,color=color,label=f'Bit {i}')
        ax.set_xticks(x,names)
        ax.set(title=title,ylabel='Probability',ylim=(0,1.04))
        ax.legend(loc='upper center',bbox_to_anchor=(.5,-.15),fontsize=8,ncol=2,frameon=False)
    return fig


def plots(output,data):
    target=output/'experiment_012_figures'
    target.mkdir(exist_ok=True)
    names=[]
    figures=(('01_consistency_time',time_plot),('02_verifier_frontier',frontier_plot),
             ('03_attacks_and_bounds',attack_plot),('04_span_comparison',span_plot),
             ('05_dynamics_and_qet',controls_plot),('06_custody_and_certification',trust_plot))
    with plt.rc_context({'font.size':9.4,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}):
        for slug,render in figures:
            fig=render(data)
            for ext in ('pdf','png'):
                path=target/f'experiment_012_{slug}.{ext}'
                fig.savefig(path,dpi=300,facecolor='white')
                names.append(path.relative_to(output).as_posix())
            plt.close(fig)
    return names
