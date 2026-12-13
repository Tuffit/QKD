"""Physical chains, exact single-particle dynamics and decoding for Experiment 018."""

from dataclasses import replace
from math import lgamma, log

import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal

from experiments.experiment_017_locality_bound import delta
from experiments.experiment_017_models import embed, fermion_chain
from majorana_algebra import majorana_operators


LENGTHS = (2,3,4,6,8,12,16,24,32,48,64)
BUDGETS = (1,10,100,1000,100000)
HIDE = .51
RELEASE = .95


def engineered(length):
    j = np.arange(1,length)
    profile = np.sqrt(j*(length-j))
    omega = .5/profile.max()
    return omega,omega*profile


def safe_power(base, exponent):
    with np.errstate(divide='ignore'):
        return np.exp(exponent*np.log(np.clip(base,0.,1.)))


def transfer(t,omega,d):
    return safe_power(np.sin(omega*np.asarray(t))**2,d)


def threshold(q,copies):
    return -np.expm1(np.log(2*(1-q))/copies)


def crossing(q,copies,omega,d):
    return float(np.arcsin(np.exp(np.log(threshold(q,copies))/(2*d)))/omega)


def guessing(p,copies):
    with np.errstate(divide='ignore'):
        return .5-.5*np.expm1(copies*np.log1p(-np.clip(p,0.,1.)))


def endpoint(edges,copies,structure=False):
    d = len(edges)
    if not np.all(edges):
        return np.inf
    prefactor = 2 if structure else 2**d
    return float(np.exp((np.log(.02)-log(copies)-log(prefactor)+lgamma(d+1)
                        -np.log(edges).sum())/d))


def rail_bound(t,hoppings,copies=1):
    """Trace-distance bound for arbitrary even boundary strategies on a passive bulk."""
    return delta(t,np.asarray(hoppings)/2,2*copies)


class Path:
    """Hermitian one-particle path or a path with one declared shortcut."""

    def __init__(self,links,onsite=None,shortcut=0.):
        self.links = np.asarray(links,dtype=float)
        n = len(links)+1
        diagonal = np.zeros(n) if onsite is None else np.asarray(onsite)
        if shortcut:
            h = np.diag(diagonal)+np.diag(links,1)+np.diag(links,-1)
            h[0,-1] += shortcut
            h[-1,0] += shortcut
            self.E,self.Q = eigh(h)
        else:
            self.E,self.Q = eigh_tridiagonal(diagonal,self.links)

    def probability(self,t,site=-1):
        t = np.asarray(t)
        coeff = self.Q[site]*self.Q[0]
        shape = t.shape
        # Sum in the spectral basis. Repeated small matrix-vector products avoid BLAS launch overhead.
        amp = np.einsum('tq,q->t',np.exp(-1j*t.ravel()[:,None]*self.E),coeff)
        return np.clip(abs(amp.reshape(shape))**2,0.,1.)


def physical_chain(links,interacting=False):
    """Scale the verified CAR links from 017 and optionally add pair drives and U nn."""
    links = np.asarray(links)
    base = fermion_chain(len(links)+1)
    local = base.site_link
    onsite = base.onsite
    if interacting:
        h = np.diag([0.,.11,-.11,.86])
        h[0,3] = h[3,0] = .46
        h[1,2] = h[2,1] = .29
        onsite = tuple(embed(h,base.dims,(j,)) for j in range(base.length))
    return replace(base,name='interacting cells' if interacting else 'engineered PST',
                   links=tuple(2*j*V for j,V in zip(links,base.links)),onsite=onsite,site_link=local)


def occupation(rhos):
    """Born probabilities [logical zero, logical one, erasure]."""
    diags = np.maximum(np.diagonal(rhos,axis1=-2,axis2=-1).real,0.)
    return np.stack((diags[...,2],diags[...,1],diags[...,0]+diags[...,3]),axis=-1)


def honest_decoding(probabilities,copies):
    """First conclusive decision, with an unbiased guess if all readings erase."""
    p = np.asarray(probabilities)
    conclusive = np.clip(p[...,0]+p[...,1],0.,1.)
    with np.errstate(divide='ignore'):
        any_outcome = -np.expm1(copies*np.log1p(-conclusive))
    right = np.stack((p[...,0,0],p[...,1,1]),axis=-1)
    good = np.divide(right,conclusive,out=np.zeros_like(right),where=conclusive>0)*any_outcome
    joint_correct = good.mean(axis=-1)
    success = any_outcome.mean(axis=-1)
    return dict(guess=joint_correct+.5*(1-success),conclusive=success,
                unconditional_correct=joint_correct,
                conditional_correct=np.divide(joint_correct,success,out=np.full_like(success,np.nan),where=success>0))


def clean_channel(p0,p1):
    p0,p1 = np.broadcast_arrays(p0,p1)
    z = np.zeros_like(p0)
    return np.stack((np.stack((p0,z,1.-p0),axis=-1),np.stack((z,p1,1.-p1),axis=-1)),axis=-2)


def car_error(modes):
    chi = majorana_operators(modes)
    ident = np.eye(2**modes)
    return max(float(np.max(abs((a@b+b@a).toarray()-(ident if i==j else 0.))))
                   for i,a in enumerate(chi) for j,b in enumerate(chi))


def cut_transfer_area(links,t):
    """For diagnostics only: quadrature in the one-particle truncated path."""
    from scipy.integrate import quad

    if len(links)==1:
        return abs(links[0])*t
    p = Path(links[:-1])
    area,_ = quad(lambda s:np.sqrt(p.probability(s)),0.,t,epsabs=1e-12)
    return float(abs(links[-1])*area)
