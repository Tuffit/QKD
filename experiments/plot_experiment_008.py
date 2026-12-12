"""Seven publication figures for Experiment 008."""

import matplotlib

matplotlib.use('Agg')

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from experiments.experiment_008_states import PRIMARY
from experiments.experiment_008_windows import COPIES, amplification


COLORS=('#2469A0','#D55021','#007A60','#8C58A2','#6F757B','#BA8A1E')
ENCODINGS=(*PRIMARY,'III_opposite_A1','matched_support_unitary')
NAMES=('I · nonselective','II · local unitary','III · quartic rotation','IV · public outcome',
       'III · bilinear rotation','Matched support')
REGIONS={'I':'Restricted right','II':'Full right','III':'Paired left-right'}


def decorate(ax,x,y=None):
    ax.set_xlabel(x)
    if y:
        ax.set_ylabel(y)
    ax.set_axisbelow(True)
    ax.grid(axis='y',linewidth=.65,color='#DCE4E9')


def points(rows,encoding,access):
    return sorted((r for r in rows if r['config']=='B' and r['encoding']==encoding and r['access']==access),key=lambda r:r['Jt'])


def dynamics(rows):
    fig,axes=plt.subplots(1,3,figsize=(11.2,4.3),sharey=True,layout='constrained')
    fig.suptitle('Autonomous single-copy guessing · Configuration B',fontweight='bold')
    for ax,(access,title) in zip(axes,REGIONS.items()):
        for encoding,label,color in zip(ENCODINGS,NAMES,COLORS):
            r=points(rows,encoding,access)
            ax.plot([d['Jt'] for d in r],[d['P_guess'] for d in r],label=label,color=color,linewidth=1.24,
                    linestyle='--' if encoding in (PRIMARY[3],'matched_support_unitary') else '-')
        ax.axhline(.90,linestyle=':',color='#42535E',linewidth=1.1)
        ax.axhline(.51,linestyle=':',color='#85949D')
        ax.set(xlim=(0,100),ylim=(.492,.925),title=title)
        decorate(ax,r'Elapsed time $Jt/\hbar$')
    axes[0].set_ylabel('Helstrom guessing probability')
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=3,loc='outside lower center',fontsize=8)
    return fig


def short_time(rows,scalings):
    fig,axes=plt.subplots(1,3,figsize=(11.2,4.55),sharey=True,layout='constrained')
    fig.suptitle('Short-time distinguishability and direct commutator expansion',fontweight='bold')
    for ax,(access,title) in zip(axes,REGIONS.items()):
        for encoding,label,color in zip(ENCODINGS,NAMES,COLORS):
            r=[x for x in points(rows,encoding,access) if 1e-5<=x['Jt']<=.1 and x['D']>1e-13]
            t=np.array([x['Jt'] for x in r])
            ax.loglog(t,[x['D'] for x in r],color=color,label=label,linewidth=1.35)
            if encoding in PRIMARY[:3]:
                row=next(x for x in scalings if x['config']=='B' and x['encoding']==encoding and x['access']==access)
                j=row['leading_order']
                if j is not None:
                    ax.loglog(t,row['coeff_D_0_to_4'][j]*t**j,color=color,linestyle=':',linewidth=1.1,alpha=.84)
        ax.axhline(.02,color='#8997A2',linewidth=.9,linestyle='--')
        ax.set(title=title,ylim=(1e-13,1.),xlim=(1e-5,.1))
        decorate(ax,r'Elapsed time $Jt/\hbar$')
    axes[0].set_ylabel('Accessible trace distance')
    handles,labels=axes[0].get_legend_handles_labels()
    handles.append(Line2D([0],[0],linestyle=':',color='#243743'))
    labels.append('Leading Taylor coefficient')
    fig.legend(handles,labels,ncol=4,loc='outside lower center',fontsize=8)
    return fig


def frontier(rows):
    fig,axes=plt.subplots(1,2,figsize=(10.2,4.65),layout='constrained')
    fig.suptitle('Sampled hiding-to-decoding trade-offs · 1% early advantage and 95% late success',fontweight='bold')
    valid=[r for r in rows if r['epsilon']==.01 and r['delta']==.05 and r['qualifies']]
    for (access,label),color,marker in zip(REGIONS.items(),COLORS,('o','s','D')):
        subset=[r for r in valid if r['access']==access]
        for ax,keyx,keyy in ((axes[0],'early_max_P_guess_upper','minimum_late_P_guess'),
                              (axes[1],'delta_transition','delta_unlock')):
            x=[r[keyx]-(.5 if keyx=='early_max_P_guess_upper' else 0.) for r in subset]
            y=[r[keyy] for r in subset]
            ax.scatter(x,y,color=color,alpha=.22,marker=marker,s=21)
            front=[i for i,r in enumerate(subset) if r['pareto']]
            ax.scatter([x[i] for i in front],[y[i] for i in front],marker=marker,
                       edgecolor=color,facecolor='none',s=39,linewidth=1,label=label)
    axes[0].axvline(.01,ls=':',color='#647681');axes[0].axhline(.95,ls=':',color='#647681')
    axes[1].set(xscale='log',yscale='log')
    decorate(axes[0],'Maximum early guessing advantage upper bound','Minimum late guessing probability')
    decorate(axes[1],r'Transition width $J\Delta t/\hbar$',r'Decoding-window duration $J\Delta t/\hbar$')
    axes[1].legend(fontsize=8,loc='best',title='Outlined Pareto points',title_fontsize=8)
    if not valid:
        for ax in axes:
            ax.text(.5,.55,'No sampled profile meets both targets',ha='center',transform=ax.transAxes)
    return fig


def feasibility(rows,candidates):
    fig,axes=plt.subplots(1,len(candidates),figsize=(10.5,4.75),layout='constrained',squeeze=False,sharey=True)
    fig.suptitle('Passive unlocking at a common independent-preparation budget',fontweight='bold')
    palette=['#F1F3F5','#409BB8','#0A535A']
    for ax,r in zip(axes.flat,candidates):
        values=points(rows,r['encoding'],r['access'])
        t=np.asarray([d['Jt'] for d in values])
        signal={short:np.asarray([d[long] for d in values]) for short,long in (
            ('D','D'),('F','F_squared'),('p0','P_plus_given_bit0'),('p1','P_plus_given_bit1'),('fidelity_root_gap','fidelity_root_gap'))}
        matrix=[]
        for copies in COPIES:
            m=amplification(signal,copies)
            hidden=np.logical_and.accumulate(m['snapshot_P_guess_upper']<=.51+1e-12)
            decoded=m['independent_P_guess']>=.95-1e-12
            matrix.append(hidden.astype(int)+2*decoded.astype(int))
        ax.pcolormesh(t,np.arange(len(COPIES)),matrix,shading='nearest',
                      cmap=ListedColormap(palette),norm=BoundaryNorm([-.5,.5,1.5,2.5],3),rasterized=True)
        if r['qualifies']:
            ax.axvline(r['T_lock'],ls='--',c='#162D35',lw=1)
            ax.axvline(r['T_unlock'],ls=':',c='#162D35',lw=1.2)
        ax.set_xscale('symlog',linthresh=.001)
        ax.set(xlim=(0,100),xticks=(0,.001,.01,.1,1,10,100),
               xticklabels=('0','0.001','0.01','0.1','1','10','100'),
               yticks=np.arange(len(COPIES)),yticklabels=[f'{n:,}' for n in COPIES],
               title=f'{r["encoding"].replace("_"," ")} · {REGIONS[r["access"]]}')
        ax.set_xlabel(r'Elapsed time $Jt/\hbar$')
    axes[0,0].set_ylabel('Independent preparations')
    patches=[Patch(color=c,label=s) for c,s in zip(palette,('Neither','Hidden prefix','95% decoded'))]
    lines=[Line2D([0],[0],color='#162D35',ls='--',label='Selected lock end'),
           Line2D([0],[0],color='#162D35',ls=':',label='Selected decode start')]
    fig.legend(handles=patches+lines,loc='outside lower center',ncol=5,fontsize=8)
    return fig


def decoders(rows,energies):
    fig,axes=plt.subplots(1,3,figsize=(11.25,4.65),layout='constrained')
    fig.suptitle('Secret-independent decoding and fixed-rotation work · B local-unitary encoding',fontweight='bold')
    for ax,a in zip(axes,('II','III')):
        data=points(rows,'II_unitary',a)
        for j,(field,label) in enumerate((('Helstrom','Helstrom'),('energy','Local energy'),('covariance_energy','Covariance energy'),
                                          ('energy_fixed_rotation','Energy after fixed rotation'),('fixed_even_word','Even Majorana word'))):
            if field in data[0]:
                ax.plot([r['Jt'] for r in data],[r[field] for r in data],color=COLORS[j],label=label,linewidth=1.18)
        ax.axhline(.9,ls=':',c='#8997A2')
        ax.set(title=REGIONS[a],ylim=(.49,.92),xlim=(0,100))
        decorate(ax,r'Elapsed time $Jt/\hbar$','Guessing probability')
    data=points(energies,'II_unitary','III')
    for j in (0,1):
        axes[2].plot([r['Jt'] for r in data],[r[f'fixed_rotation_total_work{j}'] for r in data],
                     label=f'Preparation {j}',linewidth=1.18,color=COLORS[j])
    axes[2].axhline(0,ls=':',c='#8997A2')
    axes[2].set(title='Fixed Bob rotation',xlim=(0,100))
    decorate(axes[2],r'Elapsed time $Jt/\hbar$','Total extracted work / J')
    axes[2].legend(fontsize=8)
    handles,labels=axes[1].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=3,loc='outside lower center',fontsize=8)
    return fig


def attacks(rows,controls):
    fig,axes=plt.subplots(1,2,figsize=(10.5,4.55),layout='constrained')
    fig.suptitle('Coherent early access and rescaled physical dynamics · Configuration B',fontweight='bold')
    methods=('passive','two_projective','three_adaptive_weak','coherent_memory','early_fixed_local_pulse')
    labels=('Passive snapshot','Two projective probes','Three adaptive weak probes','Coherent memory','Fixed local pulse')
    for method,label,color in zip(methods,labels,COLORS):
        r=[r for r in rows if r['encoding']=='II_unitary' and r['access']=='III' and r['copies']==1 and r['attack']==method
           and r.get('evaluation_phase','early')=='early']
        r=sorted(r,key=lambda x:x['early_cutoff_Jt'])
        axes[0].semilogx([d['early_cutoff_Jt'] for d in r],[d['P_guess'] for d in r],marker='o',ms=3,label=label,color=color)
    axes[0].axhline(.51,ls=':',c='#647784')
    axes[0].legend(fontsize=8)
    decorate(axes[0],r'Early cutoff $Jt/\hbar$','Guessing probability, paired access')
    for scale,color in zip((1.,2.,10.),COLORS):
        r=[d for d in controls if d['model'] in ('A_trusted','C_full_H_control') and d['scale']==scale and
           d['encoding']=='II_unitary' and d['access']=='II']
        r=sorted(r,key=lambda x:x['laboratory_Jt'])
        axes[1].semilogx([d['laboratory_Jt'] for d in r],[d['P_guess'] for d in r],marker='o',ms=4,label=fr'${scale:g}H$',color=color)
    r=[d for d in controls if d['model']=='decoupled_after_preparation' and d['encoding']=='II_unitary' and d['access']=='II' and
       0<d['laboratory_Jt']<=10]
    axes[1].semilogx([d['laboratory_Jt'] for d in r],[d['P_guess'] for d in r],ls='--',label='Decoupled',color=COLORS[4])
    axes[1].axhline(.51,ls=':',c='#647784')
    axes[1].legend(fontsize=8)
    decorate(axes[1],r'Laboratory time $Jt/\hbar$','Guessing probability, full-right access')
    return fig


def robustness(rows):
    fig,axes=plt.subplots(1,2,figsize=(11,4.65),layout='constrained')
    fig.suptitle('Disorder transfer and normalized errors at the selected release schedules',fontweight='bold')
    subset=[r for r in rows if r['setting']=='heldout_disorder']
    ids=sorted({r['candidate'] for r in subset})
    offsets=np.linspace(-.18,.18,len(ids)) if len(ids)>1 else np.zeros(len(ids))
    order=('frozen','recalibrated','time_calibrated_Helstrom')
    for i,mode in enumerate(order):
        for candidate,offset,color in zip(ids,offsets,COLORS):
            v=[r for r in subset if r['mode']==mode and r['candidate']==candidate]
            if v:
                x=i+offset+np.linspace(-.06,.06,len(v))
                axes[0].scatter(x,[r['minimum_late_guess'] for r in v],color=color,s=21,
                                label=f'Schedule {candidate+1}, {REGIONS[v[0]["access"]].lower()}' if i==0 else None)
                y=np.median([r['minimum_late_guess'] for r in v])
                axes[0].plot([i+offset-.08,i+offset+.08],[y,y],color=color,linewidth=1.4)
    ylow=min([.47,*[r['minimum_late_guess']-.04 for r in subset]])
    axes[0].set(xticks=range(3),xticklabels=('Frozen effect\nand count rule','Recalibrated effect\nand count rule','Time-specific\nHelstrom'),
                ylim=(max(0.,ylow),1.012),title='Held-out disorder')
    if ids:
        axes[0].legend(fontsize=7.8,loc='lower left')
    axes[0].axhline(.95,ls=':',c='#647784')
    decorate(axes[0],'Four independent seeds per schedule','Minimum late guessing probability')
    v=[r for r in rows if r['candidate']==0 and r['setting']!='heldout_disorder' and r['mode']=='time_calibrated_Helstrom']
    ordered=[r['setting'].replace('_',' ') for r in v]
    y=np.arange(len(v))
    axes[1].scatter([r['early_guess_upper'] for r in v],y,marker='o',label='Early upper bound',color=COLORS[0])
    axes[1].scatter([r['minimum_late_guess'] for r in v],y,marker='s',label='Late minimum',color=COLORS[1])
    axes[1].set(yticks=y,yticklabels=ordered,xlim=(.49,1.012),title='Schedule 1, normalized controls')
    axes[1].invert_yaxis()
    axes[1].axvline(.51,ls=':',c='#647784');axes[1].axvline(.95,ls=':',c='#647784')
    axes[1].legend(fontsize=8,loc='lower center')
    decorate(axes[1],'Guessing probability')
    if not rows:
        for ax in axes:
            ax.text(.5,.52,'No qualifying reference schedule',ha='center',transform=ax.transAxes)
    return fig


def plots(output,data,candidates):
    dest=output/'experiment_008_figures'
    dest.mkdir(exist_ok=True)
    made=[]
    with plt.rc_context({'font.size':9.7,'axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42}):
        figures=(('01_guessing_over_time',dynamics(data['dynamics'])),
                 ('02_short_time_scaling',short_time(data['dynamics'],data['short_time'])),
                 ('03_pareto_frontier',frontier(data['parameter_optimization'])),
                 ('04_unlocking_feasibility',feasibility(data['dynamics'],candidates)),
                 ('05_autonomous_decoders',decoders(data['decoders'],data['dynamics'])),
                 ('06_early_access_and_control',attacks(data['early_access_attacks'],data['hamiltonian_controls'])),
                 ('07_disorder_robustness',robustness(data['robustness'])))
        for name,figure in figures:
            for ext in ('pdf','png'):
                path=dest/f'experiment_008_{name}.{ext}'
                figure.savefig(path,dpi=300,facecolor='white')
                made.append(path.relative_to(output).as_posix())
            plt.close(figure)
    return made
