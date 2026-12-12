"""Static comparison of the hybrid commitment and escrow pathways."""

import matplotlib

matplotlib.use('Agg')

import matplotlib.pyplot as plt
import numpy as np


COLORS=('#17669c','#c84c29','#087d67','#805592')


def curve(rows,**keys):
    return sorted((r for r in rows if all(r[k]==v for k,v in keys.items())),key=lambda r:r['Jt'])


def plot(output,data):
    fig,axes=plt.subplots(1,3,figsize=(13,4.5),layout='constrained')
    fig.suptitle('Hybrid timed opening on the same secret bit',fontweight='bold')
    case='six_per_side_quartic'
    for access,name,color in zip(('I','II','energy_support'),
                                 ('Restricted right','Full right','Energy meter support'),COLORS):
        points=curve(data['curves'],case=case,encoding='direct_mask',access=access,dynamics='SYK',copies=1)
        axes[0].plot([r['Jt'] for r in points],[r['P_guess_achievable'] for r in points],label=name,c=color)
    axes[0].set_title('Direct mask, one preparation')
    for dynamics,color in zip(('SYK','quadratic','decoupled'),COLORS):
        points=curve(data['curves'],case=case,encoding='two_rail',access='QET energy_support + pad I',dynamics=dynamics,copies=1000)
        t=[r['Jt'] for r in points]
        axes[1].plot(t,[r['P_fixed_decoder'] for r in points],label=dynamics,c=color)
        if dynamics=='SYK':
            axes[1].plot(t,[r['P_guess_upper'] for r in points],label='SYK passive upper bound',c=color,ls='--',lw=1)
    axes[1].set_title('Two rails with energy-meter access\n1,000 preparations')
    for ax in axes[:2]:
        ax.axhline(.51,ls=':',c='#788994')
        ax.axhline(.95,ls=':',c='#788994')
        ax.set_xscale('symlog',linthresh=.01)
        ax.set_xticks((0,.1,1,10,100),('0','0.1','1','10','100'))
        ax.set(xlim=(0,100),ylim=(.485,1.01),xlabel=r'Elapsed time $Jt/\hbar$',ylabel='Secret guessing probability')
        ax.legend(fontsize=8)
    labels=['Feedback','Zero rotation','Blind rotation']
    tests=('feedback','zero','blind_pi_over_8')
    target=np.arange(3)
    for clock,shift,color,label in ((0.,-.16,COLORS[0],'False acceptance at preparation'),
                                    (4.,.16,COLORS[1],'False acceptance at time 4')):
        false=[]
        for operation in tests:
            actual=[r['false_announcement_acceptance'] for r in data['voluntary_verification'] if
                    r['case']==case and r['verifier']==operation and r['Jt']==clock]
            false.append(max(actual))
        axes[2].barh(target+shift,false,color=color,height=.29,label=label)
    axes[2].invert_yaxis()
    axes[2].axvline(.95,ls=':',c='#788994',label='Honest acceptance')
    axes[2].set(yticks=target,yticklabels=labels,xlim=(0,1.02),xlabel='One-shot acceptance probability',
                title='Voluntary energy verification over time')
    handles,labels=axes[2].get_legend_handles_labels()
    fig.legend(handles,labels,loc='outside lower center',ncol=3,fontsize=8.5)
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(axis='y',c='#DFE7EC',lw=.7)
        ax.spines[['top','right']].set_visible(False)
    name='experiment_010_hybrid_paths.png'
    fig.savefig(output/name,dpi=300,facecolor='white')
    plt.close(fig)
    return name
