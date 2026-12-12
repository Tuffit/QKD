"""Physical binary decoders and temporal-lock metrics on a sampled grid."""

from itertools import product

import numpy as np
from scipy.stats import beta, binom

from experiments.experiment_008_windows import amplification, fit_count_decision, independent_guess, intervals


COPIES=(1,10,100,1000,10000,100000)
EPSILONS=(.001,.01,.05)
DELTAS=(.01,.05,.10)
DURATIONS=(.1,.5,1.)
RELATIVE_DURATIONS=(0.,.05,.20)
TRAINING=(7,11,13,17,19,23,29,31)
HELD_OUT=(37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127)


def assert_seed_split(training,held_out):
    if len(set(training))!=len(training) or len(set(held_out))!=len(held_out) or set(training)&set(held_out):
        raise ValueError('Training and evaluation seeds must be unique and disjoint')


def conditionals(p,copies,decision):
    threshold,direction=decision
    if direction==0:
        return np.full_like(p,.5,dtype=float)
    p=np.clip(p,0.,1.)
    hi=binom.sf(threshold-1,copies,p)
    lo=binom.cdf(threshold-1,copies,p)
    return np.stack((hi[0],lo[1])) if direction==1 else np.stack((lo[0],hi[1]))


def time_calibrated_conditionals(p,copies):
    left,right=np.clip(p,0,1)
    low,high=np.minimum(left,right),np.maximum(left,right)
    with np.errstate(divide='ignore',invalid='ignore'):
        gain=np.log1p((high-low)/low)
        loss=np.log1p((high-low)/(1-high))
        cut=np.ceil(copies*loss/(gain+loss))
    cut=np.where(low==0.,1,np.where(high==1.,copies,cut))
    yes=binom.sf(cut-1,copies,left)
    no=binom.cdf(cut-1,copies,right)
    swapped=np.stack((binom.cdf(cut-1,copies,left),binom.sf(cut-1,copies,right)))
    result=np.where(left>=right,np.stack((yes,no)),swapped)
    return np.where(high-low<=1e-15,.5,result)


def lock_index(early,epsilon):
    outside=np.flatnonzero(early>.5+epsilon+1e-12)
    return int(outside[0])-1 if len(outside) else len(early)-1


def quality(times,early,late,epsilon,delta,duration,relative):
    """First contiguous window meeting both absolute and relative durations."""
    lock=lock_index(early,epsilon)
    runs=[]
    for left,right in intervals(late>=1-delta-1e-12):
        left=max(left,lock+1)
        if right>left:
            width=float(times[right]-times[left])
            if width+1e-12>=duration and width+1e-12>=relative*times[left]:
                runs.append((left,right,width))
    T=float(times[lock]) if lock>=0 else None
    row={'T_lock':T,'T_unlock':None,'T_end':None,'R_lock':None,'normalized_transition':None,
         'delta_transition':None,'delta_read':None,'relative_read':None,'early_max_advantage':None,
         'late_minimum':None,'peak_late':float(late.max()),'window_count':len(runs),
         'feasible':bool(lock>0 and runs)}
    if lock>=0:
        row['early_max_advantage']=float(early[:lock+1].max()-.5)
    if row['feasible']:
        first,last,width=runs[0]
        unlock,end=map(float,times[[first,last]])
        row.update(T_unlock=unlock,T_end=end,R_lock=T/unlock,delta_transition=unlock-T,
                   normalized_transition=1-T/unlock,delta_read=width,relative_read=width/unlock,
                   late_minimum=float(late[first:last+1].min()))
    return row


def metric_grid(descriptor,times,signal,expanded=True):
    rows=[]
    for copies in COPIES:
        amp=amplification(signal,copies)
        upper=amp['snapshot_P_guess_upper']
        late=amp['independent_P_guess']
        thresholds=product(EPSILONS,DELTAS,DURATIONS,RELATIVE_DURATIONS) if expanded else ((.01,.05,.5,0.),)
        for epsilon,delta,duration,relative in thresholds:
            row=quality(times,upper,late,epsilon,delta,duration,relative)
            rows.append({**descriptor,**row,'copies':copies,'epsilon':epsilon,'delta':delta,'minimum_duration':duration,
                         'minimum_relative_duration':relative,'decoder':'time_calibrated','hiding_model':'sampled passive upper bound',
                         'passive_optimal_P_upper_peak':float(upper.max())})
    return rows


def positive_effect(delta):
    eig,V=np.linalg.eigh(delta)
    vectors=V[:,eig>1e-13]
    return vectors@vectors.conj().T


def effect_probs(states,effects):
    return np.clip(np.stack([sum(np.einsum('tij,ji->t',rho,E).real for rho,E in zip(bit,effects)) for bit in states]),0,1)


def calibrated_effect(states,weights):
    return tuple(positive_effect(np.einsum('t,tij->ij',weights,x-y)) for x,y in zip(*states))


def time_slice(states,indices):
    return tuple(tuple(rho[indices] for rho in bit) for bit in states)


def choose_rule(p,copies):
    """Freeze the integer decision that maximizes worst equal-prior success on calibration samples."""
    candidates={fit_count_decision(a,b,copies) for a,b in zip(*p)}
    candidates.add(fit_count_decision(*p.mean(axis=1),copies))
    # Include the classifier for the most pessimistic high/low outcome rates.
    lo0,lo1=p.min(axis=1)
    hi0,hi1=p.max(axis=1)
    candidates.update((fit_count_decision(lo0,hi1,copies),fit_count_decision(hi0,lo1,copies)))
    def score(rule):
        c=conditionals(p,copies,rule)
        return float(c.mean(axis=0).min()),float(c.min()),-(rule[0] or 0),rule[1]
    rule=max(candidates,key=score)
    return rule,score(rule)[0]


def calibrate_decoders(states,copies,indices):
    """Compare a frozen onset effect and a finite minimax search over physical effects."""
    training=time_slice(states,indices)
    width=len(indices)
    anchors=np.unique(np.rint(np.linspace(0,width-1,min(width,9))).astype(int))
    weights=[np.eye(width)[i] for i in anchors]
    weights.extend((np.ones(width)/width,np.repeat(1/len(anchors),len(anchors))@np.eye(width)[anchors]))
    first=calibrated_effect(training,weights[0])
    q=effect_probs(training,first)
    first_rule=fit_count_decision(*q[:,0],copies)
    proposed=[]
    for w in weights:
        effect=calibrated_effect(training,w)
        p=effect_probs(training,effect)
        rule,score=choose_rule(p,copies)
        proposed.append((score,effect,rule,p))
    # Reweight the largest errors of the best fixed policy, then keep the better policy.
    best=max(proposed,key=lambda x:x[0])
    errors=1-conditionals(best[-1],copies,best[2]).mean(axis=0)
    worst=np.argsort(errors)[-max(1,width//4):]
    w=np.zeros(width);w[worst]=1/len(worst)
    candidate=calibrated_effect(training,.5*w+.5/width)
    p=effect_probs(training,candidate)
    rule,score=choose_rule(p,copies)
    if score>best[0]:
        best=score,candidate,rule,p
    return {'fixed_at_unlock':(first,first_rule),'fixed_interval':(best[1],best[2])}


def scheduled_scores(times,early,conditional,schedule):
    idx=(times>=schedule['T_unlock']-1e-12)&(times<=schedule['T_end']+1e-12)
    prefix=times<=schedule['T_lock']+1e-12
    e=float(early[prefix].max())
    late=float(conditional[:,idx].mean(axis=0).min())
    return {'early_guess_upper':e,'late_minimum':late,
            'late_worst_bit0':float(conditional[0,idx].min()),'late_worst_bit1':float(conditional[1,idx].min()),
            'hides':e<=.51+1e-12,'decodes':late>=.95-1e-12,'joint':e<=.51+1e-12 and late>=.95-1e-12}


def pareto(rows):
    groups={}
    for row in rows:
        row['pareto']=False
        if row['feasible']:
            key=row['epsilon'],row['delta'],row['minimum_duration'],row['minimum_relative_duration']
            groups.setdefault(key,[]).append(row)
    for group in groups.values():
        M=np.array([[-r['R_lock'],r['early_max_advantage'],-r['late_minimum'],-r['delta_read'],
                     np.log10(r['copies']),r['W_prepare'],r['majoranas']] for r in group])
        for i,row in enumerate(group):
            row['pareto']=not np.any(np.all(M<=M[i]+1e-12,axis=1)&np.any(M<M[i]-1e-12,axis=1))


def confidence(passed,total):
    return [float(beta.ppf(.025,passed,total-passed+1)) if passed else 0.,
            float(beta.ppf(.975,passed+1,total-passed)) if passed<total else 1.]


def aggregate(rows):
    group={}
    for row in rows:
        group.setdefault((row['candidate'],row['mode'],row['perturbation']),[]).append(row)
    result=[]
    for (name,mode,perturbation),values in group.items():
        n=len(values)
        ratios=[r['R_lock'] for r in values if r['R_lock'] is not None]
        hide=sum(r['hides'] for r in values)
        decode=sum(r['decodes'] for r in values)
        joint=sum(r['joint'] for r in values)
        result.append({'candidate':name,'mode':mode,'perturbation':perturbation,'n':n,
                       'hiding_fraction':hide/n,'hiding_95_CI':confidence(hide,n),
                       'decoding_fraction':decode/n,'decoding_95_CI':confidence(decode,n),'joint_fraction':joint/n,
                       'joint_95_CI':confidence(joint,n),'R_lock_median':float(np.median(ratios)) if ratios else None,
                       'R_lock_IQR':np.quantile(ratios,[.25,.75]).tolist() if ratios else None,
                       'R_lock_minimum':float(min(ratios)) if ratios else None,
                       'worst_late':float(min(r['late_minimum'] for r in values)),
                       'worst_early':float(max(r['early_guess_upper'] for r in values))})
    return result
