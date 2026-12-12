"""Admission instruments and finite classical games for Experiment 014."""

from dataclasses import dataclass
from math import comb
from secrets import token_bytes

import numpy as np
from scipy.stats import binom

from experiments.experiment_007_protocol import count_rule
from experiments.experiment_012_operators import adjoint, hermitian, parity, trace
from experiments.experiment_013_keyed import ALPHA, commit, verify


def opening_context(session, role, index):
    if len(session)!=16 or role not in (0,1,2) or not 0<=index<65536:
        raise ValueError('Invalid admission commitment context')
    return [14,role,*session,*index.to_bytes(2,'big')]


@dataclass(frozen=True)
class Opening:
    bit: int
    digest: bytes
    salt: bytes


def make_opening(bit,session,role,index):
    digest,salt=commit(bit,opening_context(session,role,index))
    return Opening(bit,digest,salt)


def authentic(opening,session,role,index,bit=None):
    value=opening.bit if bit is None else bit
    return verify(opening.digest,value,opening_context(session,role,index),opening.salt)


def make_batch(bit,masks,opposite_labels=False):
    """Private openings for public digests. Roles bind global, share and mask."""
    session=token_bytes(16)
    global_bit=make_opening(bit,session,0,0)
    shares=tuple(make_opening(bit^mask^opposite_labels,session,1,i) for i,mask in enumerate(masks))
    hidden=tuple(make_opening(mask,session,2,i) for i,mask in enumerate(masks))
    return session,global_bit,shares,hidden


def classical_checks(batch,indices):
    session,bit,shares,masks=batch
    S=set(indices)
    if not S or len(S)>=len(shares) or not S<=set(range(len(shares))):
        raise ValueError('An audit must leave a nonempty retained set')
    opened_shares=all(authentic(shares[i],session,1,i) for i in S)
    retained=[i for i in range(len(shares)) if i not in S]
    kept_masks=all(authentic(masks[i],session,2,i) for i in retained)
    globals_ok=authentic(bit,session,0,0)
    later=all(authentic(shares[i],session,1,i) and shares[i].bit==bit.bit^masks[i].bit for i in retained)
    return {'audit_digests':opened_shares and kept_masks,
            'global_digest':globals_ok,'early_retained_relation':globals_ok and later}


def p_miss(K,d,a):
    if not (0<=d<=K and 0<=a<=K):
        raise ValueError('Invalid population')
    return comb(K-d,a)/comb(K,a) if a<=K-d else 0.


def audit_count(n,yes):
    """Randomized count on n independent yes/no measurement records."""
    if n==0:
        return 1.
    threshold,coin=count_rule(ALPHA,n,1.-ALPHA)
    return float(binom.sf(threshold,n,np.clip(yes,0.,1.))+coin*binom.pmf(threshold,n,np.clip(yes,0.,1.)))


def pass_map(rho,effect,sites,dimension,count):
    """Discard the measured sites after the Lüders pass branch.

    The same retained marginal results for any instrument on the discarded
    sites having this effect. Keep its success weight in the returned state.
    """
    sites=tuple(sites)
    rest=tuple(j for j in range(count) if j not in sites)
    axes=(*sites,*rest,*(j+count for j in sites),*(j+count for j in rest))
    ds=dimension**len(sites)
    dr=dimension**len(rest)
    state=rho.reshape((dimension,)*(2*count)).transpose(axes).reshape(ds,dr,ds,dr)
    return hermitian(np.einsum('ba,arbs->rs',effect,state,optimize=True))


def marginals(rho,accept,F0):
    """Joint-with-admission and conditional alternative-branch probabilities."""
    mass=float(np.trace(rho).real)
    p=trace(accept,rho)
    q0=trace(F0,rho)
    q1=mass-q0
    values={'admit':mass,'joint_voluntary':p,'joint_forced_claim':q0,'joint_forced_opposite':q1,
            'unconditional_gap':max(0.,p-q0)}
    conditional={'conditional_voluntary':p/mass,'conditional_forced_claim':q0/mass,
                 'conditional_gap':max(0.,(p-q0)/mass)} if mass>1e-14 else {
                     'conditional_voluntary':None,'conditional_forced_claim':None,'conditional_gap':None}
    return {**values,**conditional}


def intersection(E,F,atol=1e-9):
    """Two same-parity states in the simultaneous accept / wrong-release space."""
    Z=hermitian(np.eye(len(E))-E+F)
    sectors=parity(len(E))
    best=np.empty((len(E),0),complex)
    for sector in (0,1):
        idx=np.flatnonzero(sectors==sector)
        vals,V=np.linalg.eigh(Z[np.ix_(idx,idx)])
        selected=V[:,abs(vals)<=atol]
        if selected.shape[1]>best.shape[1]:
            best=np.zeros((len(E),selected.shape[1]),complex)
            best[idx]=selected
    return best


def certified_gate(record_matches,claimed_bit,private_bit,physical_state):
    """Ideal provenance gate. Only the certified source can set record_matches."""
    admit=bool(record_matches and claimed_bit==private_bit)
    return physical_state.copy() if admit else np.zeros_like(physical_state)


def compact_density(V,operator):
    return hermitian(adjoint(V)@operator@V)
