"""Publication figures for engineering temporal release."""

import matplotlib

matplotlib.use('Agg')

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np


PALETTE=('#2166A5','#C7502A','#00816A','#7A5195','#AD791E','#536775')
REGIONS={'I':'Restricted right','II':'Full right','III':'Paired left-right'}


def figure(title,columns=2,size=(10.8,4.65)):
    fig,axes=plt.subplots(1,columns,layout='constrained',figsize=size,squeeze=False)
    fig.suptitle(title,fontweight='bold')
    return fig,axes[0]


def axes_labels(ax,x,y):
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#DDE5EA',linewidth=.65)


def ordered(rows,candidate,key='Jt'):
    return sorted((r for r in rows if r['candidate']==candidate),key=lambda r:r[key])


def reference_curves(rows,schedules,baselines):
    fig,axes=figure('Autonomous release at the same early and late copy budget',len(baselines)+1,(12.3,4.55))
    selected=max(schedules,key=lambda s:s['R_lock'])
    panels=[(b,b['baseline'],f'Experiment 008 / schedule {i+1}') for i,b in enumerate(baselines)]
    panels.append((selected,selected['candidate'],f'Optimized / {REGIONS[selected["access"]].lower()}'))
    for ax,(s,key,subtitle) in zip(axes,panels):
        values=ordered(rows,key)
        x=[r['Jt'] for r in values]
        ax.plot(x,[r['passive_upper'] for r in values],color=PALETTE[0],label='Passive upper bound',linewidth=1.2)
        ax.plot(x,[r['time_calibrated'] for r in values],color=PALETTE[2],label='Time-calibrated outcome',linewidth=1.15)
        if 'fixed_interval' in values[0]:
            ax.plot(x,[r['fixed_interval'] for r in values],color=PALETTE[1],label='Frozen interval decoder',linewidth=1.15)
        ax.axvspan(s['T_unlock'],s['T_end'],color='#D7EBE3',alpha=.55,label='Decoding window')
        ax.axvline(s['T_lock'],ls='--',color='#374C59',linewidth=1,label='Sampled lock end')
        if s.get('T_lock_certified',0)>0:
            ax.axvline(s['T_lock_certified'],ls=':',color='#111D25',linewidth=1.2,label='Certified lock end')
        ax.axhline(.51,ls=':',color='#748893');ax.axhline(.95,ls=':',color='#748893')
        ax.set_xscale('symlog',linthresh=.003)
        ax.set(xlim=(0,100),ylim=(.475,1.02),title=f'{subtitle}\n{s["copies"]:,} preparations')
        ax.set_xticks((0.,.01,.1,1.,10.,100.),('0','0.01','0.1','1','10','100'))
        axes_labels(ax,r'Elapsed time $Jt/\hbar$','Guessing probability')
    handles,labels=axes[-1].get_legend_handles_labels()
    fig.legend(handles,labels,loc='outside lower center',ncol=3,fontsize=8.3)
    return fig


def leakage(rows):
    fig,axes=figure('Operator geometry and short-time leakage')
    names=('III_opposite_A0','III_opposite_A1','matched_support_unitary','tangent_min_I_2','commuting_bilinear_pair')
    labels=('Quartic rotation','Bilinear rotation','Matched-support unitary','Response-minimized bilinears','Commuting bilinear pair')
    for ax,region in zip(axes,('I','III')):
        times=np.geomspace(1e-4,.003,60)
        for recipe,label,color in zip(names,labels,PALETTE):
            select=[r for r in rows if r['recipe']==recipe and r['config']=='B' and r['access']==region]
            if not select or select[0]['first_resolved_order'] is None:
                continue
            row=select[0]; k=row['first_resolved_order']
            ax.loglog(times,row['leading_Taylor_D']*times**k,alpha=.87,color=color,label=f'{label} ($k={k}$)')
            tags=row['convergence']
            ax.loglog([r['Jt'] for r in tags],[r['observed_D'] for r in tags],ls='',marker='o',ms=3.5,color=color)
        ax.set_title(REGIONS[region])
        axes_labels(ax,r'Elapsed time $Jt/\hbar$','Accessible trace distance')
        ax.legend(fontsize=7.7,loc='best')
    fig.supxlabel('Lines show leading commutator terms. Dots show independent exponential evolution.',fontsize=8.3)
    return fig


def frequencies(rows,schedules):
    picked=max(schedules,key=lambda s:s['R_lock'])
    row=next(r for r in rows if r['candidate']==picked['candidate'])
    fig,axes=figure('Spectral reconstruction of the optimized accessible readout')
    coeff=row['coefficients'][:20]
    x=[c['omega'] for c in coeff]
    y=[c['power_fraction'] for c in coeff]
    axes[0].vlines(x,0,y,color=PALETTE[0],linewidth=1.5)
    axes[0].scatter(x,y,color=PALETTE[0],s=18)
    axes[0].axvline(row['gap'],color=PALETTE[1],ls='--',label='Ground-state gap')
    axes[0].legend(fontsize=8)
    axes_labels(axes[0],r'Positive angular frequency $\omega/J$','Fraction of grouped spectral power')
    values=row['curve']
    t=[r['Jt'] for r in values]
    axes[1].plot(t,[r['direct'] for r in values],color=PALETTE[0],lw=2,label='Direct evolution')
    axes[1].plot(t,[r['reconstructed'] for r in values],color='#BFD6E4',lw=.85,ls='--',label='All spectral terms')
    axes[1].plot(t,[r['top12'] for r in values],color=PALETTE[1],lw=1.05,label='12 strongest frequencies + DC')
    axes[1].legend(fontsize=8)
    axes_labels(axes[1],r'Elapsed time $Jt/\hbar$',r'Readout contrast $\Delta_O(t)$')
    return fig


def frontier(rows,decision):
    fig,axes=figure('Temporal-lock Pareto frontier at 1% hiding and 95% decoding',3,(12.5,4.65))
    group=[r for r in rows if r['feasible'] and r['epsilon']==.01 and r['delta']==.05 and r['minimum_duration']==.5
           and r['minimum_relative_duration']==0.]
    for region,color in zip(REGIONS,PALETTE):
        row=[r for r in group if r['access']==region]
        for ax,(field,scale,label) in zip(axes,(('late_minimum',1.,'Worst late guessing probability'),
                                             ('copies',1.,'Independent preparations'),
                                             ('early_max_advantage',1.,'Maximum early advantage upper bound'))):
            values=[r[field]*scale for r in row]
            ax.scatter([r['R_lock'] for r in row],values,color=color,alpha=.22,s=16)
            f=[i for i,r in enumerate(row) if r['pareto']]
            ax.scatter([row[i]['R_lock'] for i in f],[values[i] for i in f],facecolor='none',edgecolor=color,
                       s=32,linewidth=.85,label=REGIONS[region])
            fixed=[i for i,r in enumerate(row) if r['decoder']=='fixed_interval']
            ax.scatter([row[i]['R_lock'] for i in fixed],[values[i] for i in fixed],color=color,marker='x',s=29,linewidth=1.)
            axes_labels(ax,r'Lock ratio $R_{\mathrm{lock}}$',label)
    axes[1].set_yscale('log')
    for ax in axes:
        ax.axvline(decision['A_threshold_R_lock'],color='#6F818B',ls=':',linewidth=1)
        ax.axvline(.1,color='#384C54',ls='--',linewidth=1)
    handles,labels=axes[0].get_legend_handles_labels()
    handles.extend([Line2D([0],[0],ls=':',color='#6F818B'),Line2D([0],[0],ls='--',color='#384C54'),
                    Line2D([0],[0],marker='x',ls='',color='#384C54')])
    labels+=['5× archived ratio','Milestone B ratio','Fixed interval decoder']
    fig.legend(handles,labels,ncol=3,fontsize=8,loc='outside lower center')
    return fig


def robustness(rows,schedules):
    fig,axes=figure('Joint targets under blind transfer and normalized perturbations',2,(12.1,5.45))
    colors=['#EDF0F3','#A1CEE2','#E6B980','#14695F']
    modes=('frozen','physical_readout_calibrated','public_model_rescheduled')
    labels=('Frozen','Readout calibrated','Rescheduled')
    nominees=[r['candidate'] for r in schedules]
    for ax,perturb in zip(axes,(False,True)):
        group=[r for r in rows if (r['perturbation']!='none')==perturb]
        grid=sorted({r['perturbation'] if perturb else r['seed'] for r in group})
        key=lambda r:r['perturbation'] if perturb else r['seed']
        value={(r['candidate'],r['mode'],key(r)):int(r['hides'])+2*int(r['decodes']) for r in group}
        v=np.array([[value.get((c,m,g),0) for g in grid] for c in nominees for m in modes])
        ax.imshow(v,aspect='auto',cmap=ListedColormap(colors),norm=BoundaryNorm([-.5,.5,1.5,2.5,3.5],4))
        ax.set_yticks(range(len(nominees)*3),[f'{c.replace("_"," ")}  ·  {label}' for c in nominees for label in labels])
        ax.set_xticks(range(len(grid)),[str(x).replace('_',' ') for x in grid],rotation=55 if perturb else 58,
                      ha='right',fontsize=7.8)
        ax.set_title('Reference-seed perturbations' if perturb else 'Held-out disorder seed')
    fig.legend(handles=[Patch(color=c,label=l) for c,l in zip(colors,('Neither target','Hiding only','Decoding only','Both targets'))],
               loc='outside lower center',ncol=4,fontsize=8.1)
    return fig


def match(rows,schedules):
    fig,axes=figure('Coupled SYK and simpler dynamics with the same encoded input',2,(11,4.85))
    top=max(schedules,key=lambda s:s['R_lock'])
    v=[r for r in rows if r['candidate']==top['candidate']]
    y=np.arange(len(v))
    names=[r['model'].replace('_',' ') for r in v]
    for ax in axes:
        ax.set_yticks(y,names)
        ax.invert_yaxis()
    ratios=[r['R_lock'] or 0. for r in v]
    certificate=[r['R_certified'] or 0. for r in v]
    axes[0].barh(y-.17,ratios,height=.31,color=PALETTE[0],label='Sampled fixed window')
    axes[0].barh(y+.17,certificate,height=.31,color=PALETTE[2],label='Continuous passive hiding')
    for i,r in enumerate(v):
        if not r['qualifying_fixed_interval']:
            axes[0].text(.003,i,'No qualifying window',va='center',fontsize=8)
    axes[0].axvline(.1,ls=':',c='#647883')
    axes[0].legend(fontsize=7.8,loc='best')
    axes[1].scatter([r['time_calibrated_peak'] for r in v],y,color=PALETTE[1],s=30)
    axes[1].axvline(.95,ls=':',c='#647883');axes[1].set_xlim(.48,1.02)
    axes_labels(axes[0],r'Lock ratio $R_{\mathrm{lock}}$','Post-preparation Hamiltonian')
    axes_labels(axes[1],'Peak time-calibrated success','')
    return fig


def active(rows,control,schedules):
    fig,axes=figure('Finite early interventions and acceleration of the encoded trajectory')
    top=max(schedules,key=lambda s:s['R_lock'])
    names=('passive','two_projective','three_adaptive_weak','coherent_memory','bounded','three_adaptive_projective')
    labels=('Passive','Two projective probes','Three weak probes','Coherent probe memory','Best bounded Hamiltonian','Three adaptive projective probes')
    selected=[r for r in rows if r['candidate']==top['candidate']]
    for name,label,color in zip(names,labels,PALETTE):
        result={}
        matched=[r for r in selected if r['policy'].startswith('bounded_local_H')] if name=='bounded' else [
            r for r in selected if r['policy']==name]
        for r in matched:
            result[r['T']]=max(result.get(r['T'],.5),r['P_guess'])
        t=sorted(result)
        axes[0].plot(t,[result[x] for x in t],color=color,marker='o',ms=3,label=label)
    axes[0].axhline(.51,ls=':',c='#647883')
    if top['T_lock_certified']>0.:
        axes[0].axvline(top['T_lock_certified'],ls='--',c='#647883',linewidth=.85)
    axes[0].legend(fontsize=7.8,loc='best')
    v=[r for r in control if r['candidate']==top['candidate'] and r['model']=='uniform_H_rescaling']
    x=[r['laboratory_Jt'] for r in v]
    y=[r['P_guess'] for r in v]
    axes[1].semilogx(x,y,ls='-',marker='o',color=PALETTE[0])
    for r in v:
        axes[1].annotate(f'{r["scale"]:g}× H',(r['laboratory_Jt'],r['P_guess']),xytext=(0,9),textcoords='offset points',ha='center')
    axes[1].axhline(.95,ls=':',c='#647883')
    axes[1].set_ylim(min(.935,min(y)-.008),max(.98,max(y)+.02))
    axes_labels(axes[0],r'Early cutoff $Jt/\hbar$','Achievable guessing probability')
    axes_labels(axes[1],r'Laboratory time $Jt/\hbar$','Guessing at the same dynamical point')
    return fig


def energy(rows,schedules):
    fig,axes=figure('Secret-independent energy readouts and passive discrimination')
    top=max(schedules,key=lambda s:s['R_lock'])
    v=[r for r in rows if r['candidate']==top['candidate'] and r['access']=='III']
    modes={'passive_time_calibrated':'Time-calibrated passive','passive_fixed_effect':'Frozen passive effect',
           'energy_zero_rotation':'Energy, zero rotation','energy_fixed_rotation':'Energy, fixed rotation',
           'covariance_energy':'Covariance energy'}
    for (name,label),color in zip(modes.items(),PALETTE):
        r=[r for r in v if r['method']==name]
        if r:
            axes[0].plot([x['Jt'] for x in r],[x['P_guess'] for x in r],color=color,label=label,linewidth=1.3)
    axes[0].axhline(.95,ls=':',c='#647883')
    axes[0].set_title('Paired-access readout control')
    axes[0].legend(fontsize=7.8)
    fixed=[x for x in v if x['method']=='energy_fixed_rotation']
    for b,c in enumerate(PALETTE[:2]):
        axes[1].plot([x['Jt'] for x in fixed],[x[f'W{b}'] for x in fixed],label=f'Encoded bit {b}',color=c)
    axes[1].axhline(0.,ls=':',c='#647883')
    axes[1].legend(fontsize=8)
    axes_labels(axes[0],r'Elapsed time $Jt/\hbar$','Achievable guessing probability')
    axes_labels(axes[1],r'Elapsed time $Jt/\hbar$','Mean work from fixed Bob rotation / J')
    return fig


def plots(output,data,schedules,baselines,decision):
    dest=output/'experiment_009_figures'
    dest.mkdir(exist_ok=True)
    results=[]
    with plt.rc_context({'font.size':9.7,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}):
        charts=(('01_release_curves',reference_curves(data['release_curves'],schedules,baselines)),
                ('02_short_time',leakage(data['commutators'])),('03_spectral',frequencies(data['spectral'],schedules)),
                ('04_pareto',frontier(data['temporal_lock'],decision)),('05_robustness',robustness(data['heldout'],schedules)),
                ('06_matched_models',match(data['matched_models'],schedules)),
                ('07_active_and_acceleration',active(data['active_attacks'],data['physical_controls'],schedules)),
                ('08_qet_readouts',energy(data['qet_comparison'],schedules)))
        for name,chart in charts:
            for extension in ('pdf','png'):
                path=dest/f'experiment_009_{name}.{extension}'
                chart.savefig(path,facecolor='white',dpi=300)
                results.append(path.relative_to(output).as_posix())
            plt.close(chart)
    return results
