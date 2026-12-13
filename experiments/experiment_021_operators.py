"""Commuting audit patterns and calibrated noisy quantum effects."""

from functools import lru_cache
from itertools import combinations, product
from math import comb

import numpy as np
from scipy.special import gammaln, logsumexp, xlogy

from experiments.experiment_017_models import embed
from experiments.experiment_017_strategies import Evolution
from experiments.experiment_018_physics import engineered, physical_chain


def log_choose(K,a):
    return gammaln(K+1)-gammaln(a+1)-gammaln(K-a+1)


def binomial_soundness(K,a):
    return float(np.exp(-log_choose(K,a)))


def conditional_bound(joint_upper,p_accept):
    return min(1.,joint_upper/p_accept) if p_accept>0 else None


@lru_cache(maxsize=None)
def pattern_counts(K,a):
    g = np.arange(K+1)[:,None]
    j = np.arange(a+1)[None,:]
    valid = (j<=g)&(a-j<=K-g)
    log = np.full(valid.shape,-np.inf)
    all_log = log_choose(g,j)+log_choose(K-g,a-j)-log_choose(K,a)
    log[valid] = all_log[valid]
    return log,np.stack(np.broadcast_arrays(j,a-j,g-j,K-g-a+j),axis=-1).clip(min=0)


def diagonal_envelope(K,a,good_a,bad_a,good_f,bad_f):
    w,counts = pattern_counts(K,a)
    parameters = np.stack(np.broadcast_arrays(good_a,bad_a,good_f,bad_f),axis=-1)
    log = w + xlogy(counts,parameters[...,None,None,:]).sum(axis=-1)
    return np.exp(np.max(logsumexp(log,axis=-1),axis=-1))


def noisy_bounds(K,a,alpha,eta):
    """Independent local audit/release effects, arbitrary quantum input state."""
    base = binomial_soundness(K,a)
    root = np.sqrt(eta)
    additive = min(1.,base+a*alpha+(K-a)*root)
    if eta==0.:
        tilted = diagonal_envelope(K,a,1+alpha,alpha,0.,1.)
    else:
        v = np.geomspace(1e-8,5.,81)
        tilted = diagonal_envelope(K,a,1+alpha,alpha,eta*(1+1/v),1+v).min()
    symmetric = diagonal_envelope(K,a,1+alpha,alpha,root,1+root)
    return dict(ideal=base,additive=additive,tilted=min(1.,float(tilted)),
        symmetric=min(1.,float(symmetric)),proven=min(1.,additive,float(tilted),float(symmetric)))


def averaged(K,a,E,F):
    """Explicit operator for small systems only."""
    result = np.zeros((E.shape[0]**K,)*2,complex)
    for S in combinations(range(K),a):
        effect = np.ones((1,1),complex)
        for j in range(K):
            effect = np.kron(effect,E if j in S else F)
        result += effect
    return result/comb(K,a)


def projector(v):
    return np.outer(v,v.conj())


def ket(pattern):
    n = int(''.join(map(str,pattern)),2)
    return np.eye(1<<len(pattern),dtype=complex)[:,n]


def small_attacks(out,spectra,record,checks):
    P = np.diag([1.,0.])
    Q = np.eye(2)-P
    for K in (2,3,4,5,6):
        for a in range(1,K):
            A = averaged(K,a,P,Q)
            checks['hermitian_A'] = max(checks.get('hermitian_A',0.),np.max(abs(A-A.conj().T)))
            largest = np.linalg.eigvalsh(A)[-1]
            target = binomial_soundness(K,a)
            record(checks,'binomial_spectrum',abs(largest-target))
            record(checks,'orthogonal_patterns',np.max(abs(A@A-target*A)))
            spectra.append(dict(kind='ideal pattern',K=K,a=a,alpha=0.,eta=0.,spectral=largest,proven=target))
            if K not in (2,4,6) or a!=K//2:
                continue
            I = np.eye(2)
            audit = averaged(K,a,P,I)
            failed = ket((0,)*a+(1,)*(K-a))
            alternate = ket((1,)*a+(0,)*(K-a))
            zero,one = ket((0,)*K),ket((1,)*K)
            ghz = (zero+one)/np.sqrt(2)
            sat = (failed+1j*alternate)/np.sqrt(2)
            mixture = (projector(zero)+projector(failed))/2
            for name,rho in (
                ('all correct',projector(zero)),('global inversion',projector(one)),
                ('one bad',projector(ket((0,)*(K-1)+(1,)))),
                ('one good',projector(ket((1,)*(K-1)+(0,)))),
                ('classical mixture',mixture),('GHZ good–bad',projector(ghz)),
                ('entangled saturator',projector(sat)),('product saturator',projector(failed)),
            ):
                p = float(np.trace(rho@audit).real)
                q = float(np.trace(rho@A).real)
                if 'saturator' in name:
                    record(checks,'saturator',abs(q-target))
                record(checks,'witness_respects_bound',q-target)
                out.append(dict(strategy=name,K=K,a=a,accept=p,accept_and_fail=q,
                    fail_given_accept=q/p if p>1e-14 else None,rigorous_upper=target))
    for K in (2,4,6):
        a = K//2
        for eta,alpha in product((0.,1e-6,1e-4,.01,.1), (0.,1e-4,.01)):
            F = projector(np.array([np.sqrt(eta),np.sqrt(1-eta)]))
            E = np.diag([1-alpha,alpha])
            upper = noisy_bounds(K,a,alpha,eta)['proven']
            lam = np.linalg.eigvalsh(averaged(K,a,E,F))[-1]
            record(checks,'noisy_bound',lam-upper)
            record(checks,'coherent_delta',np.linalg.eigvalsh(F-Q)[-1]-np.sqrt(eta))
            spectra.append(dict(kind='coherent release',K=K,a=a,alpha=alpha,eta=eta,spectral=lam,proven=upper))


def fock_study(out,spectra,record,checks):
    """Exact local admission and release effects on the full two-cell Fock space."""
    _,J = engineered(2)
    c = physical_chain(J)
    I = np.eye(16)
    H = c.H
    G,B = c.initial.T
    P,Q = projector(G),I-projector(G)
    E = embed(np.diag([0.,0.,1.,0.]),(4,4),(0,))
    R = embed(np.diag([0.,0.,1.,0.]),(4,4),(1,))
    record(checks,'source_matches_vacuum_sector',np.max(abs(E@embed(np.diag([1.,0.,0.,0.]),(4,4),(1,))-P)))
    record(checks,'rank_one_projector',max(np.max(abs(P@P-P)),abs(np.trace(P)-1)))
    evolution = Evolution.build(H)
    U = evolution.at(np.pi)
    F = I-U.conj().T@R@U
    record(checks,'Fock_release_F_P',np.max(abs(F@P)))
    record(checks,'source_mirror_observables',np.max(abs(U.conj().T@R@U-E)))
    record(checks,'Fock_F_below_Q',np.linalg.eigvalsh(F-Q)[-1])
    # A full Fock two-register audit. Odd source excitations are allowed to
    # occupy all other cells when comparing P with the weaker E.
    N = np.linalg.eigvalsh(averaged(2,1,P,F))[-1]
    record(checks,'Fock_averaged_operator',abs(N-.5))
    eig,V = np.linalg.eigh(H)
    _,groups = np.unique(np.round(eig,12),return_inverse=True)
    energy = [np.bincount(groups,weights=abs(V.conj().T@x)**2) for x in (G,B)]
    record(checks,'energy_inversion_blind',np.max(abs(energy[0]-energy[1])))
    parity = np.diag([i.bit_count()%2 for i in range(16)])
    contamination = [G,B,np.eye(16)[:,11],np.eye(16)[:,14],np.eye(16)[:,4]]
    labels = ('honest','inverted','extra background two excitations','extra source excitation plus background','wrong codeword symbol')
    for name,v in zip(labels,contamination):
        measure = lambda M:float(np.vdot(v,M@v).real)
        out.append(dict(test=name,source_only=measure(E),full_projector=measure(P),parity_only=measure(parity),
            exact_release=1.-measure(F),full_state_dimension=16))
    for fraction in (0.,.001,.01,.05,.15):
        U = evolution.at(np.pi*(1-fraction))
        fail = I-U.conj().T@R@U
        eta = max(0.,float(np.vdot(G,fail@G).real))
        upper = noisy_bounds(2,1,0.,eta)['proven']
        lam = np.linalg.eigvalsh(averaged(2,1,P,fail))[-1]
        record(checks,'Fock_noisy_envelope',lam-upper)
        spectra.append(dict(kind='physical PST timing',K=2,a=1,alpha=0.,eta=eta,spectral=lam,proven=upper,
                            clock_fraction=1-fraction))
