"""Timeline constraints and decision rules for the timing experiment."""

from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy.optimize import linprog
from scipy.stats import binom

from experiments.experiment_006_statistics import probabilities, tv


TOL = 1e-10
TARGETS = (.1, .05, .01, .001)
MODES = ('unrestricted', 'early_message', 'timed_instrument_free', 'timed_coherent_pulse', 'certified_private_basis')


@dataclass(frozen=True)
class Timeline:
    """All times and the one-way minimum signal latency are expressed in Jt."""
    t_prep: float
    t_commit: float
    t_A: float
    t_send: float | None
    t_receive: float | None
    t_commit_deadline: float
    t_open: float
    t_open_receive: float
    t_B: float
    t_verify: float
    t_deadline: float
    latency: float

    def causal(self):
        early = self.t_send is None and self.t_receive is None
        if self.t_send is not None and self.t_receive is not None:
            early = (self.t_commit <= self.t_send <= self.t_open and
                     self.t_send + self.latency <= self.t_receive + TOL and
                     self.t_receive <= self.t_commit_deadline + TOL and
                     self.t_receive <= self.t_open + TOL)
        return bool(early and self.latency >= 0 and
                    self.t_prep <= self.t_commit <= self.t_A <= self.t_open + TOL and
                    self.t_open + self.latency <= self.t_open_receive + TOL and
                    self.t_open_receive <= self.t_B + TOL and self.t_B <= self.t_verify + TOL and
                    self.t_verify <= self.t_deadline + TOL)


def timeline(t_B, slack, latency, variant, measurement=0., deadline_margin=0.):
    opening = max(0., t_B-slack)
    early = variant == 'early_message'
    return Timeline(-.01, 0., measurement, 0. if early else None, latency if early else None,
                    latency, opening, opening+latency, t_B, t_B, t_B+deadline_margin, latency)


def causal_graph(latency):
    """Abstract two-site graph. Positions are fractions of the physical separation L."""
    events = [
        ('shared_preparation', 'A1', 0, -2*latency), ('shared_preparation_remote', 'A2', 1, -2*latency),
        ('challenge_B1', 'B1', 0, 0.), ('challenge_B2', 'B2', 1, 0.),
        ('commit_response_A1', 'A1', 0, latency/3), ('commit_response_A2', 'A2', 1, latency/3),
        ('commit_receipt_B1', 'B1', 0, latency/2), ('commit_receipt_B2', 'B2', 1, latency/2),
        ('opening_A1', 'A1', 0, 2*latency), ('opening_A2', 'A2', 1, 2*latency),
        ('opening_receipt_B1', 'B1', 0, 2.1*latency), ('opening_receipt_B2', 'B2', 1, 2.1*latency),
        ('verify_B1', 'B1', 0, 3.2*latency), ('verify_B2', 'B2', 1, 3.2*latency),
    ]
    rows=[]
    for (source,a,x,t),(dest,b,y,u) in product(events,repeat=2):
        if source==dest or u < t or (u == t and x==y):
            continue
        minimum=abs(y-x)*latency
        rows.append({'source':source,'source_agent':a,'x_source_over_L':x,'Jt_source':t,
                     'destination':dest,'destination_agent':b,'x_destination_over_L':y,'Jt_destination':u,
                     'one_way_JL_over_hbar_c':latency,'minimum_signal_time_Jt':minimum,
                     'causally_allowed':bool(u-t+TOL>=minimum),
                     'embedding':'abstract signals, independent of the simulated interacting Hamiltonian'})
    return events,rows


def abort_tv(p,q):
    """Compare full distributions after adding an explicit ambient abort symbol."""
    return float(tv(np.r_[p,1.-p.sum()], np.r_[q,1.-q.sum()]))


def violation(success):
    if not success:
        raise ValueError('Expected at least one shared opening strategy')
    return max(0.,max(sum(pair) for pair in success.values())-1.)


def count_rule(p_h, n, alpha):
    """Randomized upper-tail threshold calibrated to honest acceptance 1-alpha."""
    k=int(binom.ppf(alpha,n,p_h))
    at=float(binom.pmf(k,n,p_h))
    mix=1. if at==0 else (1-alpha-float(binom.sf(k,n,p_h)))/at
    return k,float(np.clip(mix,0,1))


def evaluate_count(rule,n,success_mass,hot_mass):
    """IID copies, with an abort in any copy counted as failure."""
    if not -TOL<=hot_mass<=success_mass+TOL or not -TOL<=success_mass<=1+TOL:
        raise ValueError('Invalid subnormalized attack probabilities')
    if success_mass<=0:
        return 0.
    k,mix=rule
    h=float(np.clip(hot_mass/success_mass,0.,1.))
    # Roundoff in a normalized Born distribution must not act as an abort
    # probability when its mass is raised to a large number of copies.
    normalized=abs(success_mass-1.)<=32*np.finfo(float).eps
    mass=1. if normalized else min(success_mass,1.)**n
    return mass*float(binom.sf(k,n,h)+mix*binom.pmf(k,n,h))


def decoder_for(honest,crossed,n,alpha):
    h,c=probabilities(honest),probabilities(crossed)
    mask=h>c
    ph=float(np.clip(h[mask].sum(),0.,1.))
    return mask,count_rule(ph,n,alpha)


def count_budget(p_h,p_c,alpha,limit):
    """Minimum IID count for this coarse graining at fixed honest rejection."""
    if p_h <= p_c or evaluate_count(count_rule(p_h,limit,alpha),limit,1.,p_c)>alpha:
        return None
    # The randomized likelihood rule is optimal for each binomial experiment.
    # Its power can only improve with an extra copy, which it could ignore.
    lo,hi=0,limit
    while hi-lo>1:
        mid=(lo+hi)//2
        if evaluate_count(count_rule(p_h,mid,alpha),mid,1.,p_c)<=alpha:
            hi=mid
        else:
            lo=mid
    return hi


def acceptance(decoder,n,p):
    mask,rule=decoder
    return evaluate_count(rule,n,float(p.sum()),float(p[mask].sum()))


def minimax_one_copy(honest,strategies,alpha):
    """Exact LP over randomized one-copy classical acceptance rules for this family."""
    first,second=honest
    L,R=len(first),len(second)
    rows=[-np.r_[first,np.zeros(R+1)],-np.r_[np.zeros(L),second,0.]]
    rhs=[alpha-1,alpha-1]
    for pair in strategies.values():
        rows.append(np.r_[pair[0],pair[1],-1.]);rhs.append(0.)
    result=linprog(np.r_[np.zeros(L+R),1.],A_ub=np.asarray(rows),b_ub=rhs,
                   bounds=[(0.,1.)]*(L+R)+[(0.,2.)],method='highs')
    if not result.success:
        raise RuntimeError(result.message)
    return float(result.fun)


def fixed_transcript_bound(decoders,n):
    """Exact classical-effect/diagonal SDP bound when Bob uses only immutable m.

    The sender can choose a deterministic binary transcript. With count-based
    decoders the sum is piecewise constant apart from the two randomized ties.
    """
    candidates={0,n}
    for mask,(cut,_) in decoders:
        if mask.sum()==1:
            canonical=cut if mask[1] else n-cut
            candidates.update(k for k in (canonical-1,canonical,canonical+1) if 0<=k<=n)
    def openings(plus):
        values=[]
        for mask,(cut,mix) in decoders:
            hot=int(mask[0])*(n-plus)+int(mask[1])*plus
            values.append(1. if hot>cut else mix if hot==cut else 0.)
        return tuple(values)
    return max((openings(c) for c in candidates),key=sum)


def product_exact(first,second,copies,dimension_cap=128):
    dimension=first.shape[0]**copies
    if dimension>dimension_cap:
        return None
    tensor0,tensor1=first,second
    for _ in range(copies-1):
        tensor0=np.kron(tensor0,first)
        tensor1=np.kron(tensor1,second)
    return float(.5*np.abs(np.linalg.eigvalsh(tensor0-tensor1)).sum())
