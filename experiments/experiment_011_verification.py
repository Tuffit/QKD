"""Physical verification effects and the external commitment comparison."""

from hashlib import shake_256
from secrets import randbelow

import numpy as np
from scipy.optimize import linprog
from scipy.stats import binom

from experiments.experiment_003_fermionic_access import norm_distance
from experiments.experiment_007_protocol import count_rule, evaluate_count


ALPHA=.05
P=int(''.join("""FFFFFFFF FFFFFFFF C90FDAA2 2168C234 C4C6628B 80DC1CD1
29024E08 8A67CC74 020BBEA6 3B139B22 514A0879 8E3404DD
EF9519B3 CD3A431B 302B0A6D F25F1437 4FE1356D 6D51C245
E485B576 625E7EC6 F44C42E9 A637ED6B 0BFF5CB6 F406B7ED
EE386BFB 5A899FA5 AE9F2411 7C4B1FE6 49286651 ECE45B3D
C2007CB8 A163BF05 98DA4836 1C55D39A 69163FA8 FD24CF5F
83655D23 DCA3AD96 1C62F356 208552BB 9ED52907 7096966D
670C354E 4ABC9804 F1746C08 CA18217C 32905E46 2E36CE3B
E39E772C 180E8603 9B2783A2 EC07A28F B5C55DF0 6F4C52C9
DE2BCBF6 95581718 3995497C EA956AE5 15D22618 98FA0510
15728E5A 8AACAA68 FFFFFFFF FFFFFFFF""".split()),16)
Q=(P-1)//2
G=2
H=pow(int.from_bytes(shake_256(b'Tuffit/QKD/experiment-011/pedersen-h').digest(256),'big')%P,2,P)


def pedersen_commit(pad, randomness=None):
    if pad not in (0,1):
        raise ValueError('Pad must be a bit')
    u=randbelow(Q) if randomness is None else randomness
    if not 0<=u<Q:
        raise ValueError('Opening randomness is outside the scalar field')
    if H in (0,1) or pow(G,Q,P)!=1 or pow(H,Q,P)!=1:
        raise RuntimeError('Invalid subgroup generators')
    return pow(G,pad,P)*pow(H,u,P)%P,u


def pedersen_verify(commitment,pad,u):
    if not 1<=commitment<P or pad not in (0,1) or not 0<=u<Q:
        return False
    return pedersen_commit(pad,u)[0]==commitment


def probability(effects,blocks):
    return float(sum(np.trace(e@rho).real for e,rho in zip(effects,blocks)))


def quantum_np(honest,opposite,acceptance=1-ALPHA):
    """Quantum Neyman–Pearson SDP and a matching primal mixture."""
    def examine(lam):
        effects=[]
        objective=0.
        for a,b in zip(honest,opposite):
            w,V=np.linalg.eigh(lam*a-b)
            objective+=np.maximum(w,0.).sum()
            selected=V[:,w>max(1.,lam)*5e-14]
            effects.append(selected@selected.conj().T)
        return probability(effects,honest),effects,lam*acceptance-objective
    high=1.
    p,upper,dual=examine(high)
    while p<acceptance:
        high*=2
        p,upper,dual=examine(high)
        if high>1e10:
            raise RuntimeError('Quantum test did not bracket honest mass')
    lo=0.
    lower=[np.zeros_like(x) for x in honest]
    low_value=0.
    best_dual=dual
    for _ in range(53):
        mid=(lo+high)/2
        value,effects,bound=examine(mid)
        best_dual=max(best_dual,bound)
        if value>=acceptance:
            high,p,upper=mid,value,effects
        else:
            lo,low_value,lower=mid,value,effects
    fraction=(acceptance-low_value)/(p-low_value)
    test=tuple((1-fraction)*a+fraction*b for a,b in zip(lower,upper))
    return test,float(best_dual)


def classical_minimax(honest, alternatives):
    table=np.vstack(alternatives)
    constraints=np.r_[np.column_stack((table,-np.ones(len(table)))),np.r_[-honest,0.][None]]
    result=linprog(np.r_[np.zeros(len(honest)),1.],A_ub=constraints,
                   b_ub=np.r_[np.zeros(len(table)),-(1-ALPHA)],bounds=[(0,1)]*(len(honest)+1),method='highs')
    if not result.success:
        raise RuntimeError(result.message)
    return result.x[:-1],float(result.fun)


def cq_distance(honest,other):
    return float(sum(norm_distance(a-b) for a,b in zip(honest,other)))


def accepted_trial(honest,actual,mass,copies):
    return evaluate_count(count_rule(honest,copies,ALPHA),copies,mass,actual)


def majority(probability_zero,copies):
    """One fixed orientation, including a fair tie and no rejection."""
    p=np.clip(probability_zero,0.,1.)
    return binom.sf(copies//2,copies,p)+(0.5*binom.pmf(copies//2,copies,p) if copies%2==0 else 0.)


def consistency(accept,forced):
    p0,p1=accept
    q0,q1,qfail=forced
    return {'p0':p0,'p1':p1,'q0':q0,'q1':q1,'q_fail':qfail,
            'binding_violation':max(0.,p0+p1-1),
            'inconsistency_gap':max(0.,p0-q0,p1-q1),
            'forced_opposite_witness':max(0.,p0+q1-1,p1+q0-1),
            'random_challenge_score':.5*max(p0+q1+qfail,p1+q0+qfail)}
