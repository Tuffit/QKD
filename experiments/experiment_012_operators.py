"""Commitment-time effects and full-space spectral witnesses for timed escrow."""

from itertools import product

import numpy as np
from scipy.linalg import eigh, orth
from scipy.sparse.linalg import LinearOperator

from experiments.experiment_007_protocol import count_rule
from experiments.experiment_010_hybrid_escrow import likelihood_effect
from experiments.experiment_011_escrow_consistency import Meter
from experiments.experiment_011_verification import quantum_np


def adjoint(matrix):
    return matrix.conj().T


def hermitian(matrix):
    return (matrix+adjoint(matrix))/2


def trace(effect, state):
    return float(np.trace(effect@state).real)


def lift(algebra, effect):
    """Use the signed fermionic mode permutation for these whole-mode algebras."""
    if algebra.indices!=algebra.padded.majorana_indices:
        raise ValueError('This lift requires the entire even algebra on a set of modes')
    if np.max(abs(effect*~algebra.even_mask),initial=0)>1e-8:
        raise ValueError('An accessible effect must preserve parity')
    return algebra.padded.embed(effect*algebra.even_mask)


def propagator(model, t):
    return (model.vectors*np.exp(-1j*t*model.energies))@adjoint(model.vectors)


def pullback(algebra, U, effect):
    return hermitian(adjoint(U)@lift(algebra,effect)@U)


def extreme(matrix, parity=None):
    """Largest eigenpair, choosing a witness in a definite parity sector."""
    if parity is None:
        parity=np.zeros(len(matrix),dtype=int)
    answer=(-np.inf,None)
    for sector in np.unique(parity):
        indices=np.flatnonzero(parity==sector)
        index=len(indices)-1
        value,vector=eigh(matrix[np.ix_(indices,indices)],subset_by_index=(index,index),check_finite=False)
        if value[0]>answer[0]:
            ket=np.zeros(len(matrix),dtype=complex)
            ket[indices]=vector[:,0]
            answer=(float(value[0]),ket)
    return answer


def parity(size):
    return np.array([i.bit_count()%2 for i in range(size)])


def effect_error(E):
    eig=np.linalg.eigvalsh(hermitian(E))
    return max(float(np.max(abs(E-adjoint(E)))),float(-eig[0]),float(eig[-1]-1),0.)


class Deposited:
    """A single rail (A), or separate QET and release rails (D)."""

    def __init__(self, model, candidate):
        self.m=model
        self.candidate=candidate
        self.q=model.A if candidate=='A' else model.q
        self.Q=model.qalg
        self.P=None if candidate=='A' else model.palg
        (q_effect,p_effect),self.force_clock,self.anchor,self.window,*_=model.forced_decoder(candidate)
        self.qF=pullback(self.Q,propagator(self.q,self.force_clock),q_effect)
        self.pF=None if self.P is None else pullback(self.P,propagator(model.p,self.force_clock),p_effect)
        self.qI=np.eye(len(self.qF))
        self.pI=None if self.P is None else np.eye(len(self.pF))
        self.q_parity=parity(len(self.qF))
        self.p_parity=None if self.P is None else parity(len(self.pF))
        self.states=tuple(tuple(self.factors(b,m) for m in (0,1)) for b in (0,1))
        def ket(factors):
            return factors[0] if len(factors)==1 else np.kron(*factors)
        self.span=orth(np.column_stack([ket(x) for rows in self.states for x in rows]))
        self.pad_sectors={}
        if self.pF is not None:
            for sector in (0,1):
                value,ket=extreme(self.polar(self.pF,sector),self.p_parity)
                if value>.5:
                    self.pad_sectors[sector]=ket

    @staticmethod
    def polar(E,b):
        return E if b==0 else np.eye(len(E))-E

    def factors(self,b,m):
        if self.P is None:
            return (self.m.initial_a[b][:,m],)
        return self.m.q_factors(0)[m][:,0],self.m.pad_factor(b^m,0)[:,0]

    def forced(self,b):
        Q=self.polar(self.qF,b)
        if self.P is None:
            return ((Q,),)
        return (Q,self.pF),(self.qI-Q,self.pI-self.pF)

    def local_effects(self,t,b,method):
        h=self.m.honest(self.candidate,b,t)
        x=self.m.honest(self.candidate,b^1,t)
        meter=Meter(self.m,t,False,(h,x),b)
        if method=='povm':
            effects,_=quantum_np(meter.quantum(h),meter.quantum(x))
            return tuple(A*self.Q.even_mask for A in effects)
        if method=='messages':
            weights=likelihood_effect(meter.classical(h,method),meter.classical(x,method))
            return tuple(float(w)*np.eye(self.Q.dimension) for w in weights)
        probabilities=(meter.classical(h,method),meter.classical(x,method))
        weights=likelihood_effect(*probabilities).reshape(2,-1)
        projection=meter.covariance if method=='covariance' else meter.energy
        _,V,groups=projection
        theta={'energy':0.,'zero':0.,'qet':self.m.theta,'pulse':np.pi/8,'covariance':0.}[method]
        effects=[]
        for m in (0,1):
            rotation=np.cos(theta)*np.eye(self.Q.dimension)-1j*(-1)**m*np.sin(theta)*self.m.local_bob
            effect=(V*(groups@weights[m]))@adjoint(V)
            effects.append(hermitian(adjoint(rotation)@effect@rotation)*self.Q.even_mask)
        return tuple(effects)

    def pulled(self,t,effects):
        U=propagator(self.q,t)
        return tuple(pullback(self.Q,U,A) for A in effects)

    def honest_correct(self,b):
        return sum(expectation(self.forced(b),x) for x in self.states[b])

    def q_blocks(self,b):
        """Restrict to nonempty pad eigenspaces, including rank-zero controls."""
        Q=self.polar(self.qF,b)
        if self.P is None:
            return (Q,)
        return tuple((Q,self.qI-Q)[sector] for sector in self.pad_sectors)

    def spectral(self,b,E):
        """Exact spectrum maximum for A or for D's QET-only acceptance.

        On D the pad forced projector splits the full space into two reducing
        subspaces. The pad can occupy either eigenspace, so only 64 by 64
        matrices have to be diagonalized. Neither rail is confined to honest states.
        """
        values=[extreme(E-F,self.q_parity) for F in self.q_blocks(b)]
        if self.P is None:
            value,ket=values[0]
            return value,(ket,)
        branch=max(range(len(values)),key=lambda i:values[i][0])
        value,ket=values[branch]
        return value,(ket,tuple(self.pad_sectors.values())[branch])

    def projected_gap(self,b,E):
        a=((E,),) if self.P is None else ((E,self.pI),)
        V=self.span
        difference=apply_terms(a,V)-apply_terms(self.forced(b),V)
        return max(0.,extreme(hermitian(adjoint(V)@difference))[0])

    def accepted(self,b,effects):
        return sum(float(np.vdot(x[0],E@x[0]).real) for x,E in zip(self.states[b],effects))


def expectation(terms,factors):
    return float(sum(np.prod([np.vdot(v,E@v) for E,v in zip(term,factors)]) for term in terms).real)


def apply_terms(terms, vectors):
    out=np.zeros_like(vectors,dtype=complex)
    for term in terms:
        if len(term)==1:
            out+=term[0]@vectors
        else:
            a,b=term
            matrix=vectors.reshape(len(a),len(b),-1)
            changed=np.einsum('ij,jkr,lk->ilr',a,matrix,b,optimize=True)
            out+=changed.reshape(vectors.shape)
    return out


class CountOperator(LinearOperator):
    """Matrix-free effect for unequal local votes and a randomized count rule."""

    def __init__(self,effects,threshold,tie):
        self.effects=tuple(effects)
        self.dims=tuple(len(E) for E in effects)
        self.threshold=threshold
        self.tie=tie
        dimension=int(np.prod(self.dims,dtype=object))
        super().__init__(dtype=np.dtype(complex),shape=(dimension,dimension))

    def _matvec(self,ket):
        state=ket.reshape(self.dims)
        coefficients=[state]
        for i,E in enumerate(self.effects):
            new=[np.zeros_like(state,dtype=complex) for _ in range(len(coefficients)+1)]
            for j,v in enumerate(coefficients):
                hit=np.moveaxis(np.tensordot(E,v,axes=(1,i)),0,i)
                new[j]+=v-hit
                new[j+1]+=hit
            coefficients=new
        return (sum(coefficients[self.threshold+1:])+self.tie*coefficients[self.threshold]).reshape(-1)

    def _adjoint(self):
        return self


def two_copy_gap(first,second):
    """At 95% single-vote completeness the two-vote acceptance is affine."""
    k,tie=count_rule(.95,2,.05)
    if k!=1 or abs(tie-.5)>1e-12:
        raise RuntimeError('The exact two-instance reduction requires fair ties')
    return (first+second)/2


def all_labels(copies):
    return product((0,1),repeat=copies)
