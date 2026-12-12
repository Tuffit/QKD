"""Sampled lock and release intervals at common independent-instance budgets."""

from itertools import product

import numpy as np
from scipy.stats import binom


COPIES = (1,10,100,1000,10000,100000,1000000)
EPSILONS = (.001,.01,.05)
DELTAS = (.01,.05,.1)


def independent_guess(p0,p1,copies):
    """Vectorized binary likelihood decision, with exact binomial tails."""
    low,high=np.minimum(p0,p1),np.maximum(p0,p1)
    with np.errstate(divide='ignore',invalid='ignore'):
        gain=np.log1p((high-low)/low)
        loss=np.log1p((high-low)/(1-high))
        threshold=np.ceil(copies*loss/(gain+loss))
    threshold=np.where(low==0,1,np.where(high==1,copies,threshold))
    guess=.5*(binom.sf(threshold-1,copies,high)+binom.cdf(threshold-1,copies,low))
    return np.where(abs(high-low)<=1e-15,.5,guess)


def fit_count_decision(p0,p1,copies):
    """Public calibration of the threshold and which bit owns the upper tail."""
    low,high=sorted((float(p0),float(p1)))
    direction=1 if p0>p1 else -1
    if high-low<=1e-15:
        return None,0
    if low==0.:
        return 1,direction
    if high==1.:
        return copies,direction
    gain=np.log1p((high-low)/low)
    loss=np.log1p((high-low)/(1-high))
    return int(np.ceil(copies*loss/(gain+loss))),direction


def fixed_count_guess(p0,p1,copies,decision):
    threshold,direction=decision
    if direction==0:
        return np.full_like(p0,.5,dtype=float)
    return .5+.5*direction*(binom.sf(threshold-1,copies,p0)-binom.sf(threshold-1,copies,p1))


def amplification(metrics,copies):
    D=metrics['D']
    gap=np.where(D<=1e-14,0.,metrics['fidelity_root_gap'])
    with np.errstate(divide='ignore'):
        log_f=2*copies*np.log1p(-gap)
    product_F=np.exp(log_f)
    additive=np.minimum(1.,copies*D)
    fidelity_D=np.sqrt(-np.expm1(log_f))
    lower=-np.expm1(log_f/2)
    independent=independent_guess(metrics['p0'],metrics['p1'],copies)
    if copies==1:
        upper=.5+.5*D
        lower=D
        independent=upper
    else:
        upper=.5+.5*np.minimum(additive,fidelity_D)
    return {'product_F_squared':product_F,'additive_D_upper':additive,'fidelity_D_upper':fidelity_D,
            'fidelity_D_lower':lower,'independent_P_guess':independent,'snapshot_P_guess_upper':upper}


def intervals(mask):
    diff=np.diff(np.r_[False,mask,False].astype(int))
    return list(zip(np.flatnonzero(diff==1),np.flatnonzero(diff==-1)-1))


def unlocking(times,early,late,optimistic,epsilon,delta):
    """End of the hidden prefix and all subsequent contiguous sampled decodes."""
    fail=np.flatnonzero(early>.5+epsilon+1e-12)
    lock=int(fail[0])-1 if len(fail) else len(times)-1
    comparison=1-delta
    runs=[(a,b) for a,b in intervals(late>=comparison-1e-12) if b>a and a>lock]
    possible=[(a,b) for a,b in intervals(optimistic>=comparison-1e-12) if b>a and a>lock]
    result={'T_lock':float(times[lock]) if lock>=0 else None,
            'early_max_P_guess_upper':float(np.max(early[:lock+1])) if lock>=0 else None,
            'peak_P_guess_independent':float(late.max()),'peak_P_guess_upper':float(optimistic.max()),
            'contiguous_late_windows':len(runs),'possible_late_windows_from_upper_bound':len(possible),
            'qualifies':bool(lock>0 and runs),'starts_hidden':bool(lock>=0)}
    if runs:
        first,last=runs[0]
        first_next=last+1
        early_adv=None if lock<0 else float(max(0.,np.max(early[:lock+1])-.5))
        late_min=float(late[first:last+1].min())
        result.update(T_unlock=float(times[first]),T_end=float(times[last]),
                      delta_transition=float(times[first]-times[lock]) if lock>=0 else None,
                      delta_unlock=float(times[last]-times[first]),minimum_late_P_guess=late_min,
                      longest_late_duration=float(max(times[b]-times[a] for a,b in runs)),
                      late_to_early_advantage_ratio=(late_min-.5)/early_adv if early_adv else None,
                      later_loss=bool(first_next<len(times)),
                      later_recurrence=bool(len(runs)>1),
                      first_late_window_points=int(last-first+1))
    return result


def crossing_times(times, signals, depth=1):
    """Select midpoints around threshold crossings in the pilot solutions."""
    thresholds=(.002,.02,.1,.8,.9,.98)
    pending=set()
    for signal in signals:
        fields=[signal['D']]
        for copies in (100,10000,1000000):
            amp=amplification(signal,copies)
            fields.extend(2*(amp[name]-.5) for name in ('independent_P_guess','snapshot_P_guess_upper'))
        for series in fields:
            for level in thresholds:
                idx=np.flatnonzero((series[:-1]>=level)!=(series[1:]>=level))
                for i in idx:
                    lo,hi=times[i:i+2]
                    if hi-lo>1e-5:
                        pending.update(round(lo+(hi-lo)*j/(depth+1),12) for j in range(1,depth+1))
    return sorted(pending)


def summarize_windows(common,times,metrics):
    rows=[]
    for copies in COPIES:
        amp=amplification(metrics,copies)
        for epsilon,delta in product(EPSILONS,DELTAS):
            result=unlocking(times,amp['snapshot_P_guess_upper'],amp['independent_P_guess'],
                             amp['snapshot_P_guess_upper'],epsilon,delta)
            rows.append({**common,'copies':copies,'epsilon':epsilon,'delta':delta,**result})
    for epsilon,delta in product(EPSILONS,DELTAS):
        selected=[r for r in rows if r['epsilon']==epsilon and r['delta']==delta]
        late_pass=[r['copies'] for r in selected if r['contiguous_late_windows']]
        both=[r['copies'] for r in selected if r['qualifies']]
        for row in selected:
            row['first_tested_late_budget']=min(late_pass,default=None)
            row['first_tested_joint_budget']=min(both,default=None)
    return rows


def pareto(rows):
    """Pareto-filter qualifying profiles across cost, access, leakage and timing."""
    for row in rows:
        row['pareto']=False
    groups={}
    for row in rows:
        if row['qualifies']:
            groups.setdefault((row['epsilon'],row['delta']),[]).append(row)
    for group in groups.values():
        objectives=np.array([[r['early_max_P_guess_upper'],-r['minimum_late_P_guess'],r['delta_transition'],
                              -r['delta_unlock'],np.log10(r['copies']),r['majoranas'],r['average_injected_energy']]
                             for r in group])
        for i,row in enumerate(group):
            point=objectives[i]
            row['pareto']=not bool(np.any(np.all(objectives<=point+1e-12,axis=1)&np.any(objectives<point-1e-12,axis=1)))
