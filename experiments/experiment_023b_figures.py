"""Generate matched vector and 300 dpi raster figures for the review."""
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
from experiments.experiment_023b_physics import T,CODES

INK = '#14324c'
SEA = '#00796c'
ORANGE = '#c95326'
OCHRE = '#976711'
PLUM = '#79549f'
GREY = '#657384'
PALE = '#e9f2f5'
COLORS = (SEA,ORANGE)


def frame(title,columns=2,figsize=(10.6,4.85)):
    fig,axes = plt.subplots(1,columns,figsize=figsize,layout='constrained')
    fig.suptitle(title,fontsize=15,color=INK,fontweight='bold')
    for ax in np.atleast_1d(axes):
        ax.grid(axis='y',alpha=.16)
        ax.set_axisbelow(True)
    return fig,axes


def normalization(d):
    f,(ax,bx) = frame('Full interaction norm sets the transfer clock')
    j = np.arange(1,64)
    J = np.sqrt(j*(64-j))/64
    ax.plot(j,2*J,color=INK,label='Full two-rail norm')
    ax.plot(j,J,color=SEA,label='Single hopping amplitude')
    ax.set(title='Engineered links at 64 cells',xlabel='Bond index',ylabel='Energy in units of maximum full norm')
    ax.legend(frameon=False,loc='lower center')
    x = [r['t']/T for r in d['curves']]
    for field,color,label in [('source',INK,'Source'),('terminal',SEA,'Terminal')]:
        bx.plot(x,[r[field] for r in d['curves']],color=color,label=label+' theory')
    bx.scatter([1.,2.],[d['normalization'][-1][k] for k in ('terminal_at_T','source_at_2T')],
               s=58,edgecolors=ORANGE,facecolors='none',label='Dense propagation',clip_on=False,zorder=3)
    bx.set(xlabel='Time / mirror time',ylabel='Occupation probability',
           title='Arrival at T and source revival at 2T',ylim=(-.025,1.07))
    bx.legend(frameon=False,loc='center left')
    return f


def hiding(d):
    f,(ax,bx) = frame('Passive distance and active upper bounds for configuration A')
    rows = [r for r in d['curves'] if r['t']<=T]
    x = [r['t'] for r in rows]
    for key,color,style,label in [('one_passive',GREY,'-','One passive chain'),
            ('A_passive',SEA,'-','771 passive differences'),('A_quadratic',ORANGE,'--','Quadratic upper bound'),
            ('A_general',PLUM,'--','General upper bound')]:
        ax.semilogy(x,np.maximum(1e-100,[r[key] for r in rows]),color=color,ls=style,label=label)
    ax.axhline(.02,color=INK,ls=':',lw=1)
    ax.text(2,.028,'Target 0.02',fontsize=8)
    ax.set(xlabel='Elapsed time',ylabel='Trace distance or upper bound',title='Ideal passive curves and certified envelopes',
           xlim=(0,102),ylim=(1e-8,2))
    ax.legend(frameon=True,edgecolor='none',facecolor='white',framealpha=1,loc='lower left')
    c = d['certificates'][1]
    t95 = d['access'][0]['T_complete95']
    items = [('General hiding',c['general'],PLUM),('Quadratic hiding',c['quadratic'],ORANGE),
             ('Passive, 771',c['passive'],SEA),('Passive, one',d['certificates'][0]['passive'],GREY),
             ('95% recovery',t95,INK),('Mirror',T,INK)]
    for i,(label,val,color) in enumerate(items):
        bx.barh(i,val,height=.52,color=color)
        bx.text(val+1,i,f'{val:.3f}',va='center',fontsize=8)
    bx.set(yticks=np.arange(len(items)),yticklabels=[x[0] for x in items],xlabel='Elapsed time',xlim=(0,120),
           title='Thresholds and honest readout')
    bx.invert_yaxis()
    return f


def precision(d):
    f,(ax,bx) = frame('Sampling and binary64 clock resolution')
    for config,color in zip(('A','B'),COLORS):
        rows = [r for r in d['time_grid'] if r['config']==config]
        ax.loglog([r['spacing'] for r in rows],[r['grid_shortfall'] for r in rows],
                  'o-',color=color,label=config)
    ax.plot([.001,1],[.001,1],':',color=GREY,label='One grid step')
    ax.invert_xaxis()
    ax.set(xlabel='Sampling step',ylabel='Analytic endpoint minus last passing sample',
           title='Rounded display can conceal a noninteger gap')
    ax.legend(frameon=False)
    k = np.arange(0,64)
    bx.semilogy(k,np.spacing(2.**k),color=INK,label='One timestamp ULP')
    bx.axhline(T,ls=':',color=ORANGE,label='Required duration')
    bx.axhline(T*1e-9,ls='--',color=SEA,label='Maximum accepted ULP')
    bx.scatter([61],[512],marker='x',color=ORANGE,zorder=3,s=60,label='Legacy zero-wait case')
    bx.set(xlabel='Exponent of absolute origin (base 2)',ylabel='Elapsed time units',title='Resolution check at start')
    bx.legend(frameon=False,loc='lower right')
    return f


def error_types(d):
    f,(ax,bx) = frame('The same marginal error rate can produce different word outcomes')
    for panel,code,label in zip((ax,bx),CODES,('Uncoded, 257 symbols','Shortened Hamming, 517 symbols')):
        cases = [r for r in d['channels'] if r['code']==code and r['channel'][0] in 'ABCF']
        left = np.zeros(4)
        for field,text,color in [('complete','Correct',SEA),('undetected','Wrong',ORANGE),('declared_failure','Refused',GREY)]:
            y = np.array([r[field] for r in cases])
            panel.barh(range(4),y,left=left,height=.56,label=text,color=color)
            left += y
        for i,r in enumerate(cases):
            panel.text(1.02,i,f"{100*r['complete']:.3f}%",va='center',fontsize=8)
        panel.set(yticks=range(4),yticklabels=['Erasures','Flips','Mixed','Joint inversion'],
                  title=label,xlim=(0,1.26),xticks=[0,.25,.5,.75,1],xlabel='Outcome share    ·    Correct at right')
        panel.xaxis.set_major_formatter(PercentFormatter(1))
        panel.set_ylim(4.25,-.6)
        panel.legend(frameon=False,ncol=3,loc='lower left')
    return f


def links(d):
    f,(ax,bx) = frame('Complete recovery with 1% static link disorder')
    for panel,code,color,title in zip((ax,bx),CODES,COLORS,('Uncoded','Shortened Hamming')):
        x = [r['seed'] for r in d['disorder']]
        y = np.array([r[code] for r in d['disorder']])
        panel.plot(x,100*y,'o',color=color,ms=4,label='Reconstructed draw')
        r = next(r for r in d['channels'] if r['code']==code and r['channel'][0]=='D')
        panel.axhline(100*r['decode_before_average'],color=INK,label='Shared draw mean')
        panel.axhline(100*r['average_before_decode'],color=PLUM,ls='--',label='Independent redraws')
        panel.set(xlabel='Archived disorder seed',ylabel='Complete word recovery (%)',title=title,
                  xticks=[2001,2006,2012,2018,2024])
        panel.ticklabel_format(useOffset=False,style='plain')
        panel.legend(frameon=False,loc='best')
    return f


def audits(d):
    f,(ax,bx) = frame('Ideal admission tradeoffs at scheduled mirror capture')
    for K,color in zip((8,16,24,32,64,132),(INK,SEA,ORANGE,PLUM,GREY,OCHRE)):
        rows = [r for r in d['budgets'] if r['K']==K and r['code']=='uncoded']
        for selected in (False,True):
            pts = [r for r in rows if r['pareto_fixed_K']==selected]
            ax.plot([r['hide'] for r in pts],[-np.log2(r['joint_bound']) for r in pts],
                    '-' if selected else ':',color=color,alpha=1 if selected else .55,
                    label=f'K = {K}' if selected else None)
    ax.set(xlabel='Certified hiding duration, uncoded',ylabel='−log₂ of joint bound',
           title='Solid lines mark each fixed-K frontier')
    ax.legend(frameon=False,ncol=2)
    for code,color,name in zip(CODES,COLORS,('Uncoded','Hamming')):
        rows = [r for r in d['budgets'] if r['code']==code and 2*r['a']==r['K']]
        bx.plot([r['K'] for r in rows],[r['prepared_chains'] for r in rows],'o-',color=color,label=name)
    bx.set(xlabel='Total registers K',ylabel='Prepared chains including sacrifices',
           title='Preparation cost at 257 bits')
    bx.legend(frameon=False)
    return f


def repeated(d):
    f,(ax,bx) = frame('Repeated opportunities for accepted failure')
    for panel,K,a in ((ax,8,5),(bx,64,32)):
        rows = [r for r in d['repeated'] if (r['K'],r['a'])==(K,a)]
        x = [r['sessions'] for r in rows]
        panel.loglog(x,[float(r['independent']) for r in rows],'o-',color=SEA,label='Independent saturator')
        panel.loglog(x,[r['adaptive_union'] for r in rows],'s--',color=ORANGE,
                     markerfacecolor='none',ms=7,label='Adaptive union bound')
        panel.set(title=f'K = {K}, audited = {a}',xlabel='Maximum fresh attempts',ylabel='At least one joint failure')
        panel.legend(loc='lower right' if K==8 else 'upper left',frameon=False)
    return f


def exceptions(d):
    f,axes = frame('Held-out lock ratios under fixed-link RMS matching')
    for panel,profile,color in zip(axes,('009','015'),COLORS):
        pts = [r for r in d['exception_pairs'] if r['normalization']=='fixed_link_rms' and r['profile'].startswith(profile)]
        panel.plot([0,.52],[0,.52],':',color=GREY,label='Equal ratios')
        for j,r in enumerate(pts):
            x,y = r['ratio_Q'],r['ratio_SYK']
            special = r['replay_exception']
            panel.scatter(x,y,color=ORANGE if special else INK,marker='D' if special else 'o',s=38 if special else 19)
            if special:
                panel.annotate(str(r['seed']),(x,y),xytext=(4,6),textcoords='offset points',color=ORANGE)
        panel.set(title=f'Profile {profile}  ·  20 paired seeds',xlabel='Quadratic frozen ratio',ylabel='SYK frozen ratio',
                  xlim=(0,.52),ylim=(0,.52),aspect='equal')
        panel.text(.025,.46,'SYK higher',color=ORANGE)
        panel.text(.485,.024,'Quadratic higher',color=INK,ha='right',fontsize=8)
    return f


def scope(d):
    f,ax = frame('What the current physical escrow model establishes',1,(11,5.25))
    ax.set_axis_off()
    headers = ['Assumed interface','Conditional result','Open requirement']
    lines = [
        ['Protected chain and clock\nOne terminal per chain','Bounded early distinguishability\nfor an honest deposit','Calibrate leakage and timing\non an actual device'],
        ['Frozen labels and custody\nIndependent challenge','Joint admission and failure\nat most 1 / binomial(K, a)','Enforce fresh attempts\nand uniform effect bounds'],
        ['Private relation service\nUnique witness validation','Agreement when both\nopenings validate','Realize private validation\nand selective opening'],
        ['Exact transfer and\nhonest scheduled capture','Recovery without a further\nmessage from Alice','Quantify common faults\nand service availability']]
    for j,(name,color) in enumerate(zip(headers,(INK,SEA,ORANGE))):
        ax.text(j+.5,4.35,name,ha='center',color=color,weight='bold',fontsize=12)
        for i,line in enumerate(lines):
            ax.add_patch(plt.Rectangle((j+.02,3.08-i),.96,.83,color=[PALE,'#e2f4ee','#fff0e7'][j]))
            ax.text(j+.5,3.49-i,line[j],ha='center',va='center',color=INK,linespacing=1.42,fontsize=10)
    ax.set(xlim=(0,3),ylim=(0,4.7))
    return f


def render(data,folder):
    target = folder/'experiment_023b_figures'
    target.mkdir(exist_ok=True)
    files = []
    with plt.rc_context({'axes.spines.top':False,'axes.spines.right':False,'font.size':9,
                         'axes.titlepad':11,'pdf.fonttype':42,'axes.titlecolor':INK,'legend.fontsize':8}):
        for i,fn in enumerate((normalization,hiding,precision,error_types,links,audits,repeated,exceptions,scope),1):
            f = fn(data)
            for ext in ('pdf','png'):
                path = target/f'{i:02}_{fn.__name__}.{ext}'
                f.savefig(path,dpi=300,metadata={'CreationDate':None} if ext=='pdf' else None)
                files.append(path.relative_to(folder).as_posix())
            plt.close(f)
    return files
