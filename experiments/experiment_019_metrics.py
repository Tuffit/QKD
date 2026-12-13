"""Boundary decoding, active strategies and mechanistic diagnostics."""

from math import factorial

import numpy as np
from scipy.special import xlogy
from scipy.sparse.linalg import expm_multiply

from experiments.experiment_003_fermionic_access import Access
from experiments.experiment_004_access import ensemble_distance
from experiments.experiment_008_windows import intervals
from experiments.experiment_009_inference import positive_effect
from experiments.experiment_015_operator_growth import CliffordBasis, mask
from experiments.experiment_017_strategies import Evolution
from experiments.experiment_018_physics import honest_decoding
from experiments.experiment_019_cells import (
    cell_ops, embedded, even_word, factors, independent_marginal, reduced_distance, regions,
)
from majorana_algebra import majorana_operators


def likelihood(p,copies):
    """Exact Bayes decoding on the trinomial occupation counts, including wrong outcomes."""
    c = np.asarray([(a,b,copies-a-b) for a in range(copies+1) for b in range(copies-a+1)])
    w = np.array([factorial(copies)/np.prod([factorial(int(x)) for x in row]) for row in c])
    probs = np.exp(xlogy(c,p[...,None,:]).sum(axis=-1))*w
    return np.clip(.5+.25*np.sum(abs(probs[...,0,:]-probs[...,1,:]),axis=-1),.5,1.)


def score(E,rho):
    return .5+.5*np.einsum('ij,...ji->...',E,rho[...,0,:,:]-rho[...,1,:,:]).real


def oriented(E,rho):
    return (E,1) if score(E,rho)>=.5 else (np.eye(len(E))-E,-1)


def calibrated(rho,p):
    d = rho.shape[-1]
    operators = cell_ops(p)
    effects = {'frozen even observable':positive_effect(rho[0]-rho[1])}
    parity = np.diag([(-1)**i.bit_count() for i in range(d)])
    effects['cell parity'] = oriented((np.eye(d)+parity)/2,rho)[0]
    for name,words in zip(('quadratic word','quartic word'),operators[1:]):
        options = [oriented((np.eye(d)+A.toarray())/2,rho)[0] for A in words]
        effects[name] = max(options,key=lambda E:score(E,rho))
    return effects


def local_readout(device,rho,record,checks):
    """An exploratory Bob-only instrument with no incoming Alice message."""
    p = device.spec.modes
    Id = np.eye(device.d)
    chi = cell_ops(p)[0]
    A,B,C = (even_word(chi,w).toarray() for w in ((0,1),(1,2),(0,2)))
    projectors = ((Id+A)/2,(Id-A)/2)
    final = (Id+C)/2
    candidates = []
    for angle in np.linspace(0.,np.pi/2,17):
        us = tuple(np.cos(angle)*Id-1j*s*np.sin(angle)*B for s in (1,-1))
        E = sum(P@U.conj().T@final@U@P for P,U in zip(projectors,us))
        candidates.append((score(oriented(E,rho)[0],rho),angle,us))
    feedback,angle,us = max(candidates,key=lambda x:x[0])
    zero = sum(P@final@P for P in projectors)
    no_feedback = sum(P@us[0].conj().T@final@us[0]@P for P in projectors)
    local = device.onsite[-1].toarray()
    E,V = np.linalg.eigh(local)
    rho_basis = np.einsum('ji,bjk,ki->bi',V.conj(),rho,V).real
    # Group degeneracies so an energy readout alone cannot use eigenvector labels.
    _,idx = np.unique(np.round(E,10),return_inverse=True)
    probs = [np.bincount(idx,weights=r) for r in rho_basis]
    energy = .5+.25*float(abs(probs[0]-probs[1]).sum())
    best = .5+.5*float(reduced_distance(rho))
    result = dict(helstrom=best,feedback=float(feedback),zero_rotation=float(score(oriented(zero,rho)[0],rho)),
                  no_feedback=float(score(oriented(no_feedback,rho)[0],rho)),energy=energy,angle=float(angle),
                  energy_distinct=int(len(set(idx))))
    record(checks,'qet_local_helstrom',max(result[k]-best for k in ('feedback','zero_rotation','no_feedback','energy')))
    return result


def sampled_metrics(times,passive,frozen):
    crossed = np.flatnonzero(passive>.51+1e-11)
    a = int(crossed[0]) if len(crossed) else None
    windows = intervals(frozen>=.95-1e-11)
    i,j = windows[0] if windows else (None,None)
    return dict(passive_lower=float(times[a-1]) if a and a>0 else None,
        passive_upper=float(times[a]) if a is not None else None,peak_frozen=float(max(frozen)),
        peak_helstrom=float(max(passive)),first_95=float(times[i]) if i is not None else None,
        window_95=float(times[j]-times[i]) if i is not None else None,
        window_end=float(times[j]) if j is not None else None)


def holevo_parts(waves,device,cells,signed=False):
    p = device.spec.modes
    if signed:
        A = Access.build('joint fermionic region',tuple(p*j+k for j in cells for k in range(p)),device.L*p)
        ket = waves[:,A.indices,:]*A.signs[None,:,None]
        f = np.moveaxis(ket,-1,1).reshape(len(waves),2,A.dimension,A.environment)
    else:
        f = factors(waves,device.d,device.L,cells)
    D = ensemble_distance(f[:,0],f[:,1])
    list_s = np.linalg.svd(f,compute_uv=False)**2
    S = -np.sum(xlogy(list_s,list_s),axis=-1)/np.log(2.)
    return D,S.mean(axis=1)


def spatial(device,wave,times,target,common,out,record,checks):
    L = device.L
    slim = np.unique(np.r_[np.arange(0,len(times),4),len(times)-1])
    v = wave[slim]
    local_S = []
    for j in range(L):
        D,S = holevo_parts(v,device,(j,))
        local_S.append(S)
        for ti,d,s in zip(times[slim],D,S):
            out['spatial'].append(dict(common,clock=ti,region=str(j+1),trace_distance=d,entropy=s))
    for j in range(L-1):
        D,S = holevo_parts(v,device,(j,j+1))
        for ti,d,s in zip(times[slim],D,S):
            out['spatial'].append(dict(common,clock=ti,region=f'{j+1},{j+2}',trace_distance=d,entropy=s))
    _,pair = holevo_parts(v,device,(0,L-1),signed=True)
    B = regions(v,device,(L-1,))
    diff = B[:,0]-B[:,1]
    w = np.sum(abs(diff)**2,axis=(1,2))/(2*device.d**(L-1))
    refocus = np.mean(abs(np.einsum('di,tdi->ti',target.conj(),v))**2,axis=1)
    for t,weight,ref,mi,d in zip(times[slim],w,refocus,local_S[0]+local_S[-1]-pair,reduced_distance(B)):
        out['mechanism'].append(dict(common,clock=t,accessible_state_hs_weight=weight,ideal_global_refocus=ref,
                                     input_output_mutual_information_bits=mi,output_distance=d))
    truth = independent_marginal(v[:3],device.spec.modes,L,(L-1,))
    record(checks,'independent_fermionic_reduction',np.max(abs(truth-B[:3])))


def growth(device,wave,times,common,out,record,checks):
    """The full Clifford basis is only constructed on two 8-Majorana cells."""
    p = device.spec.modes
    basis = CliffordBasis(tuple(majorana_operators(p*device.L)))
    A = basis.word((0,1))-basis.word((2,3))
    A /= np.sqrt(2)
    side = mask(range(2*p,4*p))
    touch = (basis.words&side)!=0
    inside = touch&((basis.words&side)==basis.words)
    engine = Evolution.build(device.H.toarray())
    for i in np.unique(np.linspace(0,len(times)-1,25).astype(int)):
        U = engine.at(times[i])
        coeff = basis.coefficients(U.conj().T@A@U)
        w = abs(coeff)**2
        degree = np.bincount(basis.degree,weights=w,minlength=basis.n+1)
        record(checks,'clifford_parseval',abs(float(w.sum())-1.))
        record(checks,'clifford_even',degree[1::2].sum())
        d = float(reduced_distance(regions(wave[i:i+1],device,(device.L-1,)))[0])
        out.append(dict(common,clock=times[i],mean_degree=float(np.sum(basis.degree*w)),outside_degree_2=1-degree[2],
            touches_B=float(w[touch].sum()),inside_B=float(w[inside].sum()),output_distance=d,
            **{f'weight_degree_{k}':degree[k] for k in range(0,basis.n+1,2)}))


def compress_branch(wave,device):
    return regions(wave[None],device,(device.L-1,))[0]


def active(device,initial,times,preparation,common,out,record,checks):
    p = device.spec.modes
    L,d = device.L,device.d
    I = np.eye(d)
    chi = cell_ops(p)[0]
    A = even_word(chi,(0,1)).toarray()
    B = even_word(chi,(1,2)).toarray()
    C = np.diag([(-1)**i.bit_count() for i in range(d)])
    pulse = embedded(np.cos(.61)*I-1j*np.sin(.61)*B,L-1,L,d)
    projectors = [tuple(embedded((I+s*Q)/2,L-1,L,d) for s in (1,-1)) for Q in (A,B,C)]
    earliest = None
    for t in times:
        H = -1j*device.H
        propagate = lambda x,h:expm_multiply(h*H,x,traceA=0.) if h else x
        half = propagate(initial,t/2)
        split = tuple(propagate(P@half,t/2) for P in projectors[0])
        first = tuple(propagate(P@initial,t/3) for P in projectors[0])
        after = tuple(propagate(v,t/3) for v in first)
        fixed = tuple(propagate(P@x,t/3) for x in after for P in projectors[1])
        adaptive = tuple(propagate(P@x,t/3) for x,ps in zip(after,projectors[1:]) for P in ps)
        ancilla = np.stack(split,axis=1).transpose(2,0,1).reshape(2,d**(L-1),2*d)
        ancilla = ancilla.transpose(0,2,1)
        coherent = ancilla@ancilla.conj().swapaxes(-1,-2)
        scores = [(name,[compress_branch(x,device) for x in values]) for name,values in
                  (('single occupation',split),('repeated projective',fixed),('adaptive occupation and parity',adaptive),
                   ('boundary pulse',(propagate(pulse@half,t/2),)))]
        scores.append(('coherent memory',[coherent]))
        gen,quad = device.certificate(t,preparation)
        safe = min(gen,quad) if quad is not None else gen
        for name,blocks in scores:
            D = sum(float(reduced_distance(z)) for z in blocks)
            norm = sum(np.trace(z,axis1=-1,axis2=-2).real for z in blocks)
            record(checks,'active_normalization',np.max(abs(norm-1.)))
            record(checks,'active_certificate',D-safe)
            if D>.02+1e-10 and earliest is None:
                earliest = (t,name)
            out.append(dict(common,clock=t,strategy=name,guess=.5+.5*D,rigorous_upper=.5+.5*safe,
                retained_record_bits=2 if 'adaptive' in name or 'repeated' in name else 1 if 'single' in name else 0,
                retained_qubits=1 if 'coherent' in name else 0))
    return earliest


def sector_structure(H,majoranas):
    p = majoranas//2
    d = 1<<p
    parity = np.array([i.bit_count()%2 for i in range(d)])
    bases = [np.eye(d),*[A.toarray() for A in cell_ops(p)[1]]]
    answer = []
    for s in (0,1):
        indices = np.flatnonzero(parity==s)
        block = H.toarray()[np.ix_(indices,indices)]
        A = np.column_stack([b[np.ix_(indices,indices)].ravel() for b in bases])
        w = np.linalg.lstsq(A,block.ravel(),rcond=1e-11)[0]
        E = np.linalg.eigvalsh(block)
        answer.append((s,np.linalg.norm(A@w-block.ravel())/np.linalg.norm(block),np.ptp(E)))
    return answer
