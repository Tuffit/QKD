"""Vector PDF and print-resolution PNG figures for Experiment 006."""

import matplotlib

matplotlib.use('Agg')

from matplotlib import pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np


COLORS={'A':'#525E6A','B':'#0072B2','C':'#D55E00'}
LABELS={'A':'A · N=8 baseline','B':'B · N=10 anticommuting','C':'C · N=10 commuting'}
STYLE=['-','--']


def axes(ax,x,y):
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.grid(axis='y',color='#DAE1E8',linewidth=.65)
    ax.set_axisbelow(True)


def local_figure(data):
    fig,grid=plt.subplots(3,3,figsize=(10.2,8.2),layout='constrained')
    fig.suptitle('Individual shifted pairing terms at zero delay',fontweight='bold')
    fields=('Mean gap / J','Pooled standard deviation / J','Standardized separation')
    for i,tag in enumerate('ABC'):
        for d,style in enumerate(STYLE):
            rows=[r for r in data if r['config']==tag and r['declared_bit']==d and r['strategy']=='crossed']
            for col,(axis,title,compute) in enumerate(zip(grid[i],fields,(
                    lambda r:abs(r['honest_mean']-r['crossed_mean']),
                    lambda r:np.sqrt(.5*(r['honest_variance']+r['crossed_variance'])),lambda r:r['S_honest_crossed']))):
                axis.plot([r['j'] for r in rows],[compute(r) for r in rows],color=COLORS[tag],marker='o',linestyle=style,
                          linewidth=1.3,markersize=3,label=f'Declare {d}')
                axis.set_xticks([r['j'] for r in rows])
                axes(axis,'Pair index $j$' if i==2 else '',title)
                if col==0:
                    axis.set_title(LABELS[tag],loc='left')
    grid[0,2].legend(fontsize=8)
    return fig


def optimizer_figure(data,regions):
    names=('full_energy','best_TV_subset','best_SNR_subset','covariance_each','covariance_common')
    labels=('Full energy','Best TV subset','Best SNR subset','Covariance per bit','Common covariance')
    fig,grid=plt.subplots(1,2,figsize=(10.2,4.2),layout='constrained')
    fig.suptitle('Fixed local witnesses at zero delay',fontweight='bold')
    for i,tag in enumerate('ABC'):
        chosen={name:[r for r in data if r['config']==tag and r['Jt']==0 and r['strategy']=='crossed' and r['verifier']==name] for name in names}
        singles=[r for r in regions if r['config']==tag and r['measured_pair_terms']==1]
        for axis,key,base,title in zip(grid,('S_honest_crossed','TV_vs_honest'),('S_min','TV_min'),('Minimum standardized separation','Minimum energy-only TV')):
            score=[max(r[base] for r in singles)]+[min(r[key] for r in chosen[name]) for name in names]
            axis.bar(np.arange(len(score))+(i-1)*.24,score,width=.23,color=COLORS[tag],label=LABELS[tag])
            axis.set_xticks(range(len(score)),('Best single term',*labels),rotation=29,ha='right')
            axes(axis,'',title)
    grid[0].legend(fontsize=8)
    return fig


def information_figure(data):
    fig,grid=plt.subplots(1,2,figsize=(10,4.0),layout='constrained',sharey=True)
    fig.suptitle('Information retained by the measured outcome record',fontweight='bold')
    for d,ax in enumerate(grid):
        names=('full_energy','full_joint','full_joint_plus_m','announced_m_only')
        for i,tag in enumerate('ABC'):
            selected=[next(r for r in data if r['config']==tag and r['Jt']==0 and r['declared_bit']==d and r['strategy']=='crossed' and r['verifier']==v) for v in names]
            score=[r['TV_vs_honest'] for r in selected]+[selected[2]['cq_helstrom_upper']]
            ax.bar(np.arange(5)+(i-1)*.24,score,width=.23,color=COLORS[tag],label=LABELS[tag])
        axes(ax,'','Total variation or CQ trace distance')
        ax.set_title(f'Declare {d}',loc='left')
        ax.set_xticks(range(5),('Total energy','Joint and no $m$','Joint plus $m$','$m$ only','Accessible CQ bound'),rotation=22,ha='right')
        ax.set_yscale('log')
    grid[0].legend(fontsize=8)
    return fig


def angle_figure(rows):
    fig,grid=plt.subplots(2,2,figsize=(9.5,5.8),layout='constrained')
    fig.suptitle('Configuration B · conditional rotation on the selected subset',fontweight='bold')
    for d in range(2):
        data=[r for r in rows if r['config']=='B' and r['declared_bit']==d]
        sweep=[r for r in data if r['method']=='sweep']
        for row,field,label in ((0,'TV','Energy-only TV'),(1,'honest_physical_W','Honest physical work / J')):
            ax=grid[row,d]
            ax.plot([r['theta'] for r in sweep],[r[field] for r in sweep],color=COLORS['B'],linewidth=1.6)
            for kind,color,marker in (('energy_optimal','#006B52','o'),('TV','#D55E00','s'),('theta_zero','#525E6A','x')):
                point=next(r for r in data if r['method']==kind)
                ax.scatter(point['theta'],point[field],marker=marker,c=color,s=33,label=kind.replace('_',' '),zorder=3)
            if row==0:
                ax.set_title(f'Declare {d}',loc='left')
            axes(ax,r'Bob angle $\theta$ (rad)' if row else '',label)
    grid[0,0].legend(fontsize=8)
    return fig


def tradeoff_figure(rows,temporal):
    fig,grid=plt.subplots(2,3,figsize=(12.8,6.8),layout='constrained')
    fig.suptitle('Configuration B · hiding and verification at sampled opening times',fontweight='bold')
    controlled={}
    for r in temporal:
        if r['config']=='B' and r['strategy'] in ('delayed_local_measurement','coherent_A0_erase_choose'):
            key=(r['Jt'],r['verifier'])
            controlled.setdefault(key,[]).append(r['TV_vs_honest'])
    color_norm=LogNorm(vmin=1e-3,vmax=100.)
    for row,access in enumerate(('fixed_physical','trusted_interface')):
        selected=[r for r in rows if r['config']=='B' and r['access']==access]
        for col,(label,values) in enumerate((('Honest vs crossed',[r['V_min'] for r in selected]),
                     ('Worst tested adversary',[r['V_adv_min'] for r in selected]),
                     ('Delayed local and coherent',[min(controlled[r['Jt'],r['verifier']]) for r in selected]))):
            ax=grid[row,col]
            x=np.array([r['L_sampled'] for r in selected])
            times=np.maximum(1e-3,[r['Jt'] for r in selected])
            image=ax.scatter(x,values,c=times,norm=color_norm,cmap='viridis',s=6,alpha=.45,edgecolors='none',rasterized=True)
            if col==0:
                front=[i for i,r in enumerate(selected) if r['pareto']]
                ax.scatter(x[front],np.asarray(values)[front],facecolors='none',edgecolors='#26323A',s=16,linewidth=.6,rasterized=True)
            for line in (1e-4,1e-3,1e-2,.05):
                ax.axvline(line,color='#87939D',linestyle=':',linewidth=.65)
            ax.set_xscale('symlog',linthresh=1e-4)
            ax.set_xlim(left=-1e-5)
            ax.set_title(label,loc='left')
            axes(ax,'Worst pre-opening leakage $L$' if row else '',('Fixed physical\n' if row==0 else 'Trusted interface\n')+'Minimum TV' if col==0 else 'Minimum TV')
    fig.colorbar(image,ax=grid,label='$Jt$ (zero grouped at $10^{-3}$)',shrink=.9)
    return fig


def copies_figure(rows):
    fig,grid=plt.subplots(1,2,figsize=(10.6,4.1),layout='constrained')
    fig.suptitle('Verification budgets and accumulated leakage',fontweight='bold')
    for tag in 'ABC':
        points=[r for r in rows if r['config']==tag and r['target']==.01 and r['Jt']==.01 and r['budget_method']=='binary_LR_feasible_N']
        x=[r['instances'] for r in points]
        grid[0].scatter(x,[r['additive_D_upper'] for r in points],facecolors='none',edgecolors=COLORS[tag],s=27,label=LABELS[tag])
        grid[1].scatter(x,[2*(r['independent_measurement_P_guess']-.5) for r in points],color=COLORS[tag],s=23,alpha=.7)
    for ax,text in zip(grid,('Additive upper bound on total D','Achievable total D from independent readout')):
        ax.set_xscale('log');ax.set_ylim(-.02,1.04)
        axes(ax,'Fixed-sample instances at target 1%',text)
    grid[0].legend(fontsize=8)
    return fig


def sprt_figure(rows):
    fig,grid=plt.subplots(1,2,figsize=(10.4,4.4),layout='constrained')
    fig.suptitle('Configuration B · preliminary sequential likelihood test',fontweight='bold')
    for verifier,color in (('full_joint_plus_m','#0072B2'),('best_TV_subset','#D55E00')):
        chosen=sorted((r for r in rows if r['config']=='B' and r['Jt']==0 and r['declared_bit']==1 and r['verifier']==verifier),key=lambda r:r['target'])
        x=[r['target'] for r in chosen]
        grid[0].loglog(x,[r['mean_N_honest'] for r in chosen],color=color,marker='o',label=verifier)
        grid[0].loglog(x,[r['fixed_exact_binary_N'] or np.nan for r in chosen],color=color,linestyle='--')
        grid[1].plot(x,[max(r['false_accept'],r['false_reject']) for r in chosen],color=color,marker='o')
        grid[1].plot(x,[max(r['fixed_cap_false_accept'],r['fixed_cap_false_reject']) for r in chosen],color=color,linestyle='--')
    grid[1].plot([.001,.1],[.001,.1],':',color='#65737F')
    grid[1].set_xscale('log')
    axes(grid[0],'Target error','Mean sequential N / checked binary N (dashed)')
    axes(grid[1],'Target error','Larger observed error (fixed cap dashed)')
    grid[0].legend(fontsize=8)
    return fig


def robustness_figure(rows):
    fig,grid=plt.subplots(1,2,figsize=(9.4,4),layout='constrained')
    fig.suptitle('Frozen verification on independent disorder',fontweight='bold')
    for eta,ax in zip((.9,1.),grid):
        for tag in 'ABC':
            chosen=[r for r in rows if r['config']==tag and int(r['seed'])!=7 and r['status']=='ok' and r['mode']=='frozen' and float(r['eta'])==eta]
            mus=sorted({float(r['mu']) for r in chosen})
            values=[[float(r['V_min']) for r in chosen if float(r['mu'])==mu] for mu in mus]
            if values:
                ax.plot(mus,[np.median(y) for y in values],marker='o',color=COLORS[tag],label=LABELS[tag])
                ax.fill_between(mus,[min(y) for y in values],[max(y) for y in values],color=COLORS[tag],alpha=.13)
            ax.set_title(rf'$\eta={eta:g}$',loc='left')
            axes(ax,r'Coupling $\mu/J$','Minimum energy-only TV')
    if any(int(r['seed'])!=7 for r in rows):
        grid[0].legend(fontsize=8)
    return fig


def make_plots(output,datasets,transfer):
    folder=output/'experiment_006_figures'
    folder.mkdir(exist_ok=True)
    with plt.rc_context({'font.size':9.5,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42}):
        temporal=datasets['temporal_verification']
        figures=[('01_local_contributions',local_figure(datasets['local_terms'])),
                 ('02_observable_optimization',optimizer_figure(temporal,datasets['region_scan'])),
                 ('03_information_aggregation',information_figure(temporal)),
                 ('04_angle_optimization',angle_figure(datasets['angle_optimization'])),
                 ('05_hiding_verification_tradeoff',tradeoff_figure(datasets['tradeoff_pareto'],temporal)),
                 ('06_cost_and_leakage',copies_figure(datasets['accumulated_leakage'])),
                 ('07_fixed_and_sequential',sprt_figure(datasets['preliminary_sprt'])),
                 ('08_disorder_robustness',robustness_figure(transfer))]
        paths=[]
        for stem,fig in figures:
            for suffix in ('pdf','png'):
                path=folder/f'experiment_006_{stem}.{suffix}'
                fig.savefig(path,dpi=300,facecolor='white')
                paths.append(path.relative_to(output).as_posix())
            plt.close(fig)
    return paths
