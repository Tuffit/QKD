"""Boundary instruments, retained records and one-slot process optimization."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import eigh

from experiments.experiment_012_operators import adjoint, hermitian
from experiments.experiment_016_active import one_turn_process
from experiments.experiment_017_models import X, Z, distance, embed, reduce_ket


@dataclass(frozen=True)
class Evolution:
    energies: np.ndarray
    vectors: np.ndarray

    @classmethod
    def build(cls,H):
        return cls(*eigh(H,check_finite=False))

    def at(self,t):
        return (self.vectors*np.exp(-1j*t*self.energies))@adjoint(self.vectors)


def fixed_axes(dim):
    if dim==2:
        return Z,X
    z = np.kron(np.eye(2),Z)
    x = np.eye(4)
    x[np.ix_((1,2),(1,2))] = X
    return z,x


def project(wave,O):
    v = O@wave
    return ((wave+v)/2.,(wave-v)/2.)


def state_pair(wave,dims,sites):
    return tuple(reduce_ket(v,dims,sites) for v in wave.T)


def record_distance(branches,dims,sites):
    pairs = [state_pair(x,dims,sites) for x in branches]
    return sum(distance(r) for r in pairs), max(abs(sum(np.trace(r[b]).real for r in pairs)-1.) for b in (0,1))


def disturbance(reference,branches):
    return float(max(0.,1.-np.mean(np.sum([abs(np.sum(reference.conj()*x,axis=0))**2
                                           for x in branches],axis=0))))


def coherent_pair(branches,dims,sites):
    # Keep the neutral memory coherently. The flattened (device, memory)
    # ket stores each branch as the corresponding ancilla component.
    wave = np.stack(branches,axis=1).reshape(2*branches[0].shape[0],2)
    return state_pair(wave,(*dims,2),(*sites,len(dims)))


def finite_attacks(dims,initial,at,clock,sites=None):
    sites = (len(dims)-1,) if sites is None else sites
    r = sites[-1]
    z,x = (embed(op,dims,(r,)) for op in fixed_axes(dims[r]))
    if len(sites)==2:
        q = sites[0]
        z = embed(fixed_axes(dims[q])[0],dims,(q,))@z
    whole,half,third = (at(clock/k) for k in (1,2,3))
    passive = whole@initial
    mid = half@initial
    branches = tuple(half@v for v in project(mid,z))
    rows = []
    def add(name,states,memory=0,bits=0):
        D,normalization = record_distance(states,dims,sites)
        rows.append(dict(strategy=name,trace_distance=D,disturbance=disturbance(passive,states),
                         quantum_memory=memory,classical_bits=bits,record_norm_residual=normalization))
    add('passive',(passive,))
    add('single projective',branches,bits=1)
    add('single erased record',branches)
    # An erased record is a mixture on the output, rather than a direct sum.
    pairs = [state_pair(v,dims,sites) for v in branches]
    rows[-1]['trace_distance'] = distance(tuple(sum(pair[b] for pair in pairs) for b in (0,1)))
    for label,choices in (('two fixed interventions',(x,x)),('two adaptive interventions',(x,z))):
        states = tuple(third@y for q,O in zip(project(third@initial,z),choices)
                       for y in project(third@q,O))
        add(label,states,bits=2)
    pair = coherent_pair(branches,dims,sites)
    norm = max(abs(np.trace(a).real-1.) for a in pair)
    rows.append(dict(strategy='coherent parity probe',trace_distance=distance(pair),
        disturbance=disturbance(passive,branches),quantum_memory=1,classical_bits=0,record_norm_residual=norm))
    rotation = (np.cos(.71)*np.eye(len(x))-1j*np.sin(.71)*x)
    add('midpoint unitary',(half@rotation@mid,))
    return rows


def sqrt_psd(M,inverse=False):
    w,v = np.linalg.eigh(hermitian(M))
    w = np.maximum(w,1e-11) if inverse else np.maximum(w,0.)
    return (v*(1/np.sqrt(w) if inverse else np.sqrt(w)))@adjoint(v)


def minimum(M):
    return float(np.linalg.eigvalsh(hermitian(M))[0])


def trace_first(M):
    half = M.shape[0]//2
    return M[:half,:half]+M[half:,half:]


def one_slot(U,initial):
    """Parity-unrestricted memory tester for a two-level boundary.

    Its raw solver outputs are enclosed by explicit primal and dual repairs.
    Returned objectives use trace-distance units.
    """
    import cvxpy as cp

    a,b = [one_turn_process(U,v) for v in initial.T]
    delta = hermitian(a-b)
    decision = cp.Variable((8,8),hermitian=True)
    S = cp.Variable((4,4),hermitian=True)
    total = cp.kron(np.eye(2),S)
    primal = cp.Problem(cp.Maximize(cp.real(cp.trace(delta@decision))),
                        [decision >> 0,total-decision >> 0,trace_first(S)==np.eye(2)])
    Y = cp.Variable((2,2),hermitian=True)
    Z_ = cp.Variable((8,8),hermitian=True)
    dual = cp.Problem(cp.Minimize(cp.real(cp.trace(Y))),
                      [Z_ >> 0,Z_-delta >> 0,cp.kron(np.eye(2),Y)-trace_first(Z_) >> 0])
    primal.solve(solver='CLARABEL')
    dual.solve(solver='CLARABEL')
    if S.value is None or Y.value is None:
        raise RuntimeError(f'One-slot solver failed: {primal.status}, {dual.status}')
    S0 = hermitian(S.value)
    S0 += (max(0.,-minimum(S0))+1e-10)*np.eye(4)
    normalizer = np.kron(np.eye(2),sqrt_psd(trace_first(S0),inverse=True))
    S0 = normalizer@S0@normalizer
    T = np.kron(np.eye(2),S0)
    inv = sqrt_psd(T,inverse=True)
    d,v = np.linalg.eigh(hermitian(inv@decision.value@inv))
    root = sqrt_psd(T)
    Q0 = root@(v*np.clip(d,0.,1.))@adjoint(v)@root
    normalization = float(np.max(abs(trace_first(S0)-np.eye(2))))
    primal_slack = min(minimum(Q0),minimum(T-Q0))
    zz = hermitian(Z_.value)
    zz += (max(0.,-minimum(zz),-minimum(zz-delta))+1e-10)*np.eye(8)
    yy = hermitian(Y.value)
    yy += (max(0.,-minimum(np.kron(np.eye(2),yy)-trace_first(zz)))+1e-10)*np.eye(2)
    dual_slack = min(minimum(zz),minimum(zz-delta),minimum(np.kron(np.eye(2),yy)-trace_first(zz)))
    lo = float(np.trace(delta@Q0).real)
    hi = float(np.trace(yy).real)
    identity = np.eye(2).ravel()
    straight = np.kron(np.eye(2),np.outer(identity,identity))
    process_norm = max(abs(np.trace(straight@c).real-1.) for c in (a,b))
    return dict(primal_lower=max(0.,lo),dual_upper=min(1.,hi),raw_primal=float(primal.value),
        raw_dual=float(dual.value),duality_gap=hi-lo,primal_min_slack=primal_slack,dual_min_slack=dual_slack,
        primal_normalization=normalization,process_normalization=float(process_norm),
        primal_status=primal.status,dual_status=dual.status)


def permute_boundary_first(U,states,dims):
    order = (len(dims)-1,*range(len(dims)-1))
    perm = np.arange(len(U)).reshape(dims).transpose(order).ravel()
    return U[np.ix_(perm,perm)],states[perm]


def two_registers(chain,evolution,clock):
    dims = chain.dims*2
    initial = np.column_stack([np.kron(v,v) for v in chain.initial.T])
    sites = (chain.length-1,2*chain.length-1)
    at = lambda t: np.kron(evolution.at(t),evolution.at(t))
    return finite_attacks(dims,initial,at,clock,sites)
