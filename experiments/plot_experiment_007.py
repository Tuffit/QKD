"""Publication figures for timing, causal constraints, and tested attacks."""

import matplotlib

matplotlib.use('Agg')

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, TwoSlopeNorm
import numpy as np

from experiments.experiment_007_protocol import MODES


COLORS=('#0072B2','#D55E00','#007A59','#8B54A1','#56636F')
LABELS=('Unrestricted','Early immutable message','Timed instrument, free basis','Timed coherent pulse','Private basis certificate')


def style(ax,x,y):
    ax.set_xlabel(x);ax.set_ylabel(y);ax.grid(axis='y',color='#DCE3E8',linewidth=.65);ax.set_axisbelow(True)


def heatmaps(rows):
    fig,axes=plt.subplots(2,2,figsize=(9.4,7),layout='constrained')
    fig.suptitle('Configuration B, declaration 0 · measurement and verification clocks',fontweight='bold')
    rows=[r for r in rows if r['config']=='B' and r['declared_bit']==0 and r['Jt_B']<=2 and r['grid_stage']=='initial_grid']
    tx=sorted({r['Jt_A'] for r in rows}); ty=sorted({r['Jt_B'] for r in rows})
    lookup={(r['Jt_A'],r['Jt_B']):r for r in rows}
    for ax,(field,title) in zip(axes.flat,(('honest_W','Honest work at scheduled measurement'),('delayed_W','Work after delayed measurement'),
                                         ('TV_joint_plus_m','Honest vs delayed joint-record TV'),('causal','Measurement after operation'))):
        if field=='causal':
            arr=np.array([[not lookup[x,y]['causal'] for x in tx] for y in ty])
            image=ax.pcolormesh(tx,ty,arr,shading='nearest',cmap='Greys',vmin=0,vmax=1,rasterized=True)
            ax.text(.97,.04,'Dark cells are invalid',ha='right',transform=ax.transAxes,fontsize=8,color='white')
        else:
            arr=np.array([[lookup[x,y].get(field,np.nan) for x in tx] for y in ty])
            if field.endswith('_W'):
                scale=np.nanmax(abs(arr)); norm=TwoSlopeNorm(vcenter=0,vmin=-scale,vmax=scale)
                image=ax.pcolormesh(tx,ty,arr,shading='nearest',cmap='RdBu_r',norm=norm,rasterized=True)
            else:
                image=ax.pcolormesh(tx,ty,arr,shading='nearest',cmap='viridis',rasterized=True)
            fig.colorbar(image,ax=ax,label='$W/J$' if field.endswith('_W') else 'TV',shrink=.83)
        ax.plot([0,2],[0,2],color='#88939C',linewidth=.8,linestyle='--')
        ax.set_title(title,loc='left');ax.set_xlabel('Alice measurement $Jt_A$');ax.set_ylabel('Bob operation $Jt_B$')
    return fig


def spacetime(events):
    fig,ax=plt.subplots(figsize=(8.6,6),layout='constrained')
    fig.suptitle('Two-site causal schedule in units of one signal latency',fontweight='bold')
    for x,side in ((0,'Site 1 · A1 and B1'),(1,'Site 2 · A2 and B2')):
        ax.axvline(x,color='#ADB8C1',linewidth=1.3)
        ax.text(x,3.5,side,ha='center',fontweight='bold')
    for x, y, label, color in ((0,0,'Challenge B1',COLORS[0]),(1,0,'Challenge B2',COLORS[0]),
                                (0,1/3,'A1 response',COLORS[2]),(1,1/3,'A2 response',COLORS[2]),
                                (0,.5,'B1 receipt',COLORS[2]),(1,.5,'B2 receipt',COLORS[2]),
                                (0,2,'A1 opens',COLORS[1]),(1,2,'A2 opens',COLORS[1]),
                                (0,2.1,'B1 opening receipt',COLORS[1]),(1,2.1,'B2 opening receipt',COLORS[1]),
                                (0,3.2,'B1 verifies',COLORS[0]),(1,3.2,'B2 verifies',COLORS[0])):
        ax.scatter(x,y,s=28,color=color,zorder=4)
        dy=.09 if 'receipt' in label else -.09 if ' opens' in label else 0.
        ax.text(x+(-.07 if x==0 else .07),y+dy,label,ha='right' if x==0 else 'left',va='center',fontsize=8.5)
    for x in (0,1):
        for low,high in ((0,1/3),(1/3,.5),(2,2.1),(2.1,3.2)):
            ax.annotate('',xy=(x,high),xytext=(x,low),arrowprops={'arrowstyle':'->','color':COLORS[2],'lw':1.5})
    for x,y in ((0,1),(1,0)):
        ax.plot([x,y],[0,1],linestyle=':',color='#596772',linewidth=1.15)
        ax.annotate('',xy=(y,1/3),xytext=(x,0),arrowprops={'arrowstyle':'-|>','color':'#C8453F','linestyle':'--','lw':1.25})
        ax.annotate('',xy=(y,3.15),xytext=(x,2.05),arrowprops={'arrowstyle':'-|>','color':COLORS[2],'lw':1.25})
    ax.text(.5,1.16,'Opposite challenge first arrives at time 1',ha='center',fontsize=9)
    ax.text(.5,-.18,'Dashed red messages cannot arrive by the response',ha='center',fontsize=9,color='#B33F3D')
    ax.text(.5,-.7,'Shared randomness and entanglement may be prepared earlier',ha='center',fontsize=9)
    ax.set(xlim=(-.63,1.63),ylim=(-.89,3.68),xticks=[0,1],xticklabels=['0','$L$'],xlabel='Laboratory position',
           ylabel=r'Time in units of $L/c$')
    return fig


def tradeoff(rows):
    fig,grid=plt.subplots(1,2,figsize=(10,4.4),layout='constrained')
    fig.suptitle('Configuration B · binding and pre-opening leakage at the verifier budget',fontweight='bold')
    family={'local_energy':'o','joint_plus_m':'s','outcome_only':'^'}
    for variant,color,label in zip(MODES,COLORS,LABELS):
        for ver,marker in family.items():
            matches=[r for r in rows if r['config']=='B' and r['target']=='A_moderate' and r['variant']==variant and r['verifier']==ver]
            for i,(ax,col) in enumerate(zip(grid,('TV_attack_min','epsilon_bind_tested'))):
                ax.scatter([r['upper_advantage'] for r in matches],[r[col] for r in matches],color=color,s=22,alpha=.55,marker=marker,
                           label=label if i==0 and ver=='local_energy' else None)
    for ax,y in zip(grid,('Minimum honest vs attack TV','Tested binding violation')):
        ax.axvline(.05,color='#87939D',linestyle=':')
        style(ax,'Pre-opening guessing advantage upper bound',y)
    grid[1].axhline(.05,color='#87939D',linestyle=':')
    grid[0].legend(fontsize=7,loc='best')
    fig.supxlabel('Circles: local energy     Squares: joint plus outcome     Triangles: outcome only',fontsize=8.5)
    return fig


def cost(rows):
    fig,grid=plt.subplots(1,2,figsize=(10,4.2),layout='constrained')
    fig.suptitle('Configuration B · verification instances and accumulated leakage',fontweight='bold')
    # Draw the conditional certificate series first so it cannot hide coincident data.
    styles=list(zip(MODES,COLORS,LABELS,('o','s','^','D','x')))
    for variant,color,label,marker in reversed(styles):
        chosen=[r for r in rows if r['config']=='B' and r['target']=='A_moderate' and r['variant']==variant and
                r['Jt_open']>0 and r['checked_crossed_budget'] is not None]
        for ax,metric in zip(grid,('achievable_advantage','upper_advantage')):
            ax.scatter([r['instances'] for r in chosen],[r[metric] for r in chosen],color=color,s=19,alpha=.58,
                       marker=marker,label=label)
    for ax,label in zip(grid,('Achievable guessing advantage','Upper bound on guessing advantage')):
        ax.set_xscale('log');ax.axhline(.05,color='#87939D',linestyle=':')
        style(ax,'Independently prepared instances',label)
    handles,labels=grid[0].get_legend_handles_labels()
    grid[0].legend(handles[::-1],labels[::-1],fontsize=7,loc='best')
    return fig


def feasible_figure(rows):
    fig,grid=plt.subplots(1,2,figsize=(10.6,4.6),layout='constrained',sharey=True)
    fig.suptitle('Configuration B · joint feasibility by timing assumption',fontweight='bold')
    for ax,target in zip(grid,('A_moderate','B_stronger')):
        subset=[r for r in rows if r['config']=='B' and r['target']==target]
        values=sorted({r['Jt_B'] for r in subset})
        counts=np.array([[sum(r['passes_sampled_joint_targets'] for r in subset if r['Jt_B']==t and r['variant']==mode)
                          for t in values] for mode in MODES])
        art=ax.imshow(counts,aspect='auto',cmap='YlGnBu',vmin=0,vmax=max(1,counts.max()))
        for i,j in np.ndindex(counts.shape):
            value=counts[i,j]
            ax.text(j,i,str(value),ha='center',va='center',fontsize=7.5,color='white' if value>.5*counts.max() else '#24343D')
        ax.set_xticks(range(len(values)),[f'{v:g}' for v in values],rotation=35,ha='right')
        ax.set_yticks(range(len(MODES)),LABELS)
        ax.set_xlabel('Bob operation $Jt_B$');ax.set_title('Target A' if target=='A_moderate' else 'Target B',loc='left')
        fig.colorbar(art,ax=ax,label='Passing sampled settings',shrink=.78)
    return fig


def attacks(rows):
    fig,axes=plt.subplots(1,2,figsize=(10,5.9),layout='constrained')
    fig.suptitle('Configuration B · two openings of the same commitment strategy',fontweight='bold')
    cases=(('unrestricted','joint_plus_m',.01,0.,'No early record, joint plus outcome'),
           ('early_message','full_joint',.5,.05,'Early message, joint spectrum'))
    for ax,(mode,readout,t,slack,heading) in zip(axes,cases):
        chosen=sorted((r for r in rows if r['config']=='B' and r['verifier']==readout and r['variant']==mode and
                       r['slack']==slack and r['latency']==0 and r['Jt_B']==t),key=lambda r:r['p0_plus_p1'],reverse=True)
        y=np.arange(len(chosen))
        for col,color,marker,name,dy in (('p0',COLORS[0],'o','$p_0$',-.16),('p1',COLORS[1],'s','$p_1$',.16),
                                         ('p0_plus_p1',COLORS[2],'^','$p_0+p_1$',0.)):
            ax.scatter([r[col] for r in chosen],y+dy,color=color,marker=marker,s=23,label=name)
        ax.set_yticks(y,[r['shared_strategy'].replace('_',' ') for r in chosen],fontsize=7.2)
        ax.invert_yaxis();ax.axvline(1,color='#87939D',linestyle=':');ax.set_xlim(-.04,2.04)
        ax.set_title(heading+f'\n$Jt_B={t:g}$, $Jt_{{open}}={t-slack:g}$',loc='left')
        ax.set_xlabel('Acceptance probability or sum')
    axes[1].legend(fontsize=8,loc='lower right')
    return fig


def robustness(rows):
    fig,axes=plt.subplots(2,2,figsize=(9.5,6.35),layout='constrained')
    fig.suptitle('Configuration B · independent disorder at $Jt_B=0.01$',fontweight='bold')
    modes=('frozen','honest_angle_recalibrated','honest_crossed_decoder_reoptimized')
    for ax,field,title in zip(axes.flat,('min_W','TV_attack_min','achievable_advantage','epsilon_bind_tested'),
                             ('Minimum honest work / J','Honest vs attack TV','Achievable guessing advantage','Tested binding violation')):
        for i,mode in enumerate(modes):
            for ver,color,offset in (('local_energy',COLORS[0],-.1),('joint_plus_m',COLORS[1],.1)):
                values=[r[field] for r in rows if r['mode']==mode and r['verifier']==ver]
                x=i+offset+np.linspace(-.045,.045,len(values))
                ax.scatter(x,values,s=17,color=color,label=ver if i==0 else None,alpha=.75)
                ax.plot([i+offset-.045,i+offset+.045],[np.median(values)]*2,color=color,linewidth=2.)
        ax.set_xticks(range(3),('Frozen','Honest angle','Reoptimized decoder'),rotation=13)
        style(ax,'',title)
    axes[0,0].legend(fontsize=8)
    axes[0,1].text(.97,.97,'Values are at numerical precision',ha='right',va='top',transform=axes[0,1].transAxes,
                   fontsize=8,color='#56636F')
    return fig


def plots(output,data,events):
    dest=output/'experiment_007_figures';dest.mkdir(exist_ok=True)
    with plt.rc_context({'font.size':9.5,'axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42}):
        figures=(('01_delayed_measurement',heatmaps(data['delayed_measurement_map'])),('02_spacetime',spacetime(events)),
                 ('03_hiding_binding',tradeoff(data['feasible_regions'])),('04_cost_and_leakage',cost(data['feasible_regions'])),
                 ('05_joint_feasibility',feasible_figure(data['feasible_regions'])),
                 ('06_adversarial_strategies',attacks(data['adversarial_optimization'])),('07_disorder_robustness',robustness(data['robustness'])))
        paths=[]
        for label,fig in figures:
            for extension in ('pdf','png'):
                path=dest/f'experiment_007_{label}.{extension}'
                fig.savefig(path,dpi=300,facecolor='white')
                paths.append(path.relative_to(output).as_posix())
            plt.close(fig)
    return paths
