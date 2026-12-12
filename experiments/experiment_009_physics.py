"""Encodings, nested commutators, and spectral analysis for Experiment 009."""

from copy import copy
from dataclasses import dataclass, replace
from math import factorial, pi

import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import expm_multiply

from experiments.experiment_003_fermionic_access import even_monomial, norm_distance
from experiments.experiment_004_access import Algebra, ensemble_distance
from experiments.experiment_004_dynamics import merge
from experiments.experiment_008_states import (
    act, coefficients, compact_word, cq_observation, local_effect, reduce, restrict_cross,
)
from symmetry import _sparse_max_abs, theta_conjugate_operator


@dataclass(frozen=True)
class Recipe:
    name: str
    words: tuple = ()
    weights: tuple = ()
    phi: float = pi/4
    archive: str = ''


@dataclass(frozen=True)
class PackedEncoding:
    name: str
    slices: tuple

    def states(self, wave):
        return tuple(tuple(wave[..., section] for section in bit) for bit in self.slices)


def pack(model, name, initial):
    """Retain the Experiment 008 propagation and instrument interface."""
    active=copy(model)
    slices=[]
    offset=0
    for bit in initial:
        groups=[]
        for factor in bit:
            groups.append(slice(offset,offset+factor.shape[1]))
            offset+=factor.shape[1]
        slices.append(tuple(groups))
    active.basis=np.column_stack([factor for bit in initial for factor in bit])
    active.coefficients=active.vectors.conj().T@active.basis
    return active,PackedEncoding(name,tuple(slices))


def prepare(model, recipe, checks):
    cfg=model.config
    g=cfg.ground
    if recipe.archive:
        encoded=next(e for e in model.encodings() if e.name==recipe.archive)
        initial=encoded.states(model.basis)
        source_words=encoded.words
        phi=encoded.angle
        theta=[cfg.parts.operators[w].theta for w in source_words]
        norm=1.
        involution=True
    else:
        source_words=recipe.words
        phi=recipe.phi
        unnormalized=sum(w*cfg.parts.operators[name].matrix for name,w in zip(recipe.words,recipe.weights))
        if not hasattr(model,'alice_algebra'):
            model.alice_algebra=Algebra.build('Alice',tuple(range(cfg.parts.a)),cfg.parts.n)
        compact=sum(w*compact_word(model.alice_algebra,cfg.parts.operators[name].indices)
                    for name,w in zip(recipe.words,recipe.weights))
        norm=float(max(abs(np.linalg.eigvalsh(compact))))
        if norm<1e-12:
            raise ValueError('The encoding generator vanishes')
        G=unnormalized/norm
        involution=_sparse_max_abs(G@G-cfg.parts.unit)<1e-12
        initial=tuple((expm_multiply(sign*1j*phi*G,g[:,None]),) for sign in (1,-1))
        parity=cfg.parts.parity
        merge(checks,generator_parity=_sparse_max_abs(parity@G-G@parity),
              generator_hermiticity=_sparse_max_abs(G-G.getH()))
        inverted=theta_conjugate_operator(cfg.parts.theta,G)
        theta=[sign for sign in (1,-1) if _sparse_max_abs(inverted-sign*G)<1e-10]
    physical=[np.column_stack(bit) for bit in initial]
    energies=[float(np.vdot(ket,cfg.H@ket).real-cfg.spectrum['eigenvalues'][0]) for ket in physical]
    locality=all(max(cfg.parts.operators[w].indices)<cfg.parts.a for w in source_words)
    if not locality:
        raise ValueError('An encoding generator acts on Bob support')
    for k in physical:
        merge(checks,prepared_state_normalization=abs(np.vdot(k,k).real-1.))
    return (*pack(model,recipe.name,initial),
            {'recipe':recipe.name,'archive_encoding':recipe.archive,'words':source_words,'weights':recipe.weights,
             'phi':phi,'even_alice_local':locality,'theta_signs':theta,'generator_input_norm':norm,'operator_norm':1.,
             'generator_involution':involution,'public_labels':len(initial[0]),
             'D_global_quantum':float(ensemble_distance(*physical)),
             'D_global':float(sum(ensemble_distance(x,y) for x,y in zip(*initial))),
             'W_prepare':float(np.mean(energies)),'W_prepare_0':energies[0],'W_prepare_1':energies[1]})


def cancellation_recipe(model, access, degree):
    """Design a small-angle cancellation on seed 7 using a real response SVD."""
    cfg=model.config
    algebra=model.regions[access]
    words=tuple(name for name,op in cfg.parts.operators.items() if len(op.indices)==degree and max(op.indices)<cfg.parts.a)
    if len(words)<2:
        return None
    k=2 if access=='I' else 1
    columns=[]
    g=cfg.ground[:,None]
    for word in words:
        tangent=1j*(cfg.parts.operators[word].matrix@g)
        initial=tuple(((g+sign*tangent)/np.sqrt(2.),) for sign in (1,-1))
        response=coefficients(algebra,initial,cfg.H,order=k)[0,k].ravel()
        columns.append(np.r_[response.real,response.imag])
    _,singular,V=np.linalg.svd(np.column_stack(columns),full_matrices=False)
    weights=V[-1]
    i=int(np.argmax(abs(weights)))
    weights=weights*np.sign(weights[i])
    return Recipe(f'tangent_min_{access}_{degree}',words,tuple(float(x) for x in weights),pi/8),{
        'target_order':k,'small_angle_singular_values':singular.tolist(),
        'small_angle_residual':float(singular[-1]),'design_seed':int(cfg.parts.seed)}


def trajectory(model, encoding, access, times, checks):
    algebra=model.regions[access]
    wave=model.evolve(np.asarray(times))
    states=reduce(algebra,encoding.states(wave))
    signal=cq_observation(algebra,states,checks)
    return states,signal


def short_time(model, encoding, access, descriptor, checks):
    algebra=model.regions[access]
    H=model.config.H
    initial=encoding.states(model.basis)
    taylor=coefficients(algebra,initial,H,order=4)
    norm=norm_distance(taylor).sum(axis=0)
    first=next((i for i,x in enumerate(norm) if x>1e-10),None)
    predicted=[]
    for dt in (1e-4,1e-3,0.003):
        actual=tuple(tuple(expm_multiply(-1j*dt*H, f) for f in bit) for bit in initial)
        true=np.stack([restrict_cross(algebra,x,x)-restrict_cross(algebra,y,y) for x,y in zip(*actual)])
        estimate=np.sum(taylor*dt**np.arange(5)[None,:,None,None],axis=1)
        numerical=np.max(abs(true-estimate))
        if dt<=.001:
            merge(checks,nested_commutator_vs_independent_exponential=numerical)
        predicted.append({'Jt':dt,'observed_D':float(norm_distance(true).sum()),
                          'Taylor_D':float(norm_distance(estimate).sum()),'matrix_residual':float(numerical)})
    return {**descriptor,'access':access,'initial_D':float(norm[0]),'first_resolved_order':first,
            'leading_Taylor_D':float(norm[first]) if first is not None else None,
            'Taylor_D_0_to_4':norm.tolist(),
            'nested_D_0_to_4':[float(norm[k]*factorial(k)) for k in range(5)],
            'structure_protected_order':(2 if access=='I' else 1) if descriptor['public_labels']==1 else 0,
            'convergence':predicted}


def global_derivative_norm(model, encoding, order):
    """Half the trace norm of ad_H^order on the full prepared state difference."""
    center=(model.energies[0]+model.energies[-1])/2
    H=model.config.H-center*model.config.parts.unit
    first,second=encoding.states(model.basis)
    total=0.
    for pair in zip(first,second):
        vectors=[]
        blocks=[]
        for sign,f in zip((1.,-1.),pair):
            chain=[f]
            for k in range(1,order+1):
                chain.append((-1j/k)*(H@chain[-1]))
            m=f.shape[1]
            vectors.extend(chain)
            blocks.append(sign*np.kron(np.fliplr(np.eye(order+1)),np.eye(m)))
        from scipy.linalg import block_diag
        _,R=np.linalg.qr(np.column_stack(vectors),mode='reduced')
        total+=float(norm_distance(R@block_diag(*blocks)@R.conj().T))
    return total*factorial(order)


def interval_upper(left, right, radius, derivative, remainder):
    """Bound a half-interval from its nearest endpoint."""
    powers=radius**np.arange(len(left))
    taylor=max(float(left@powers),float(right@powers))+remainder*radius**len(left)/factorial(len(left))
    lipschitz=max(left[0],right[0])+derivative*radius
    return min(1.,taylor,lipschitz)


def fidelity_interval_upper(frobenius,minimum_eigenvalues,copies):
    """Product bound from a lower eigenvalue floor and the square-root Sylvester identity."""
    denominator=float(np.sum(np.sqrt(np.maximum(minimum_eigenvalues,0.))))
    if denominator<=0.:
        return 1.
    gap=min(1.,.5*(frobenius/denominator)**2)
    with np.errstate(divide='ignore'):
        return float(.5+.5*np.sqrt(-np.expm1(2*copies*np.log1p(-gap))))


def certified_prefix(model, encoding, access, knots, copies, epsilon, checks):
    algebra=model.regions[access]
    factors=encoding.states(model.evolve(knots))
    H=model.config.H-((model.energies[0]+model.energies[-1])/2)*model.config.parts.unit
    derivative=global_derivative_norm(model,encoding,1)
    remainder=global_derivative_norm(model,encoding,5)
    speeds=[]
    for bit in encoding.states(model.basis):
        speed=0.
        for group in bit:
            for ket in group.T:
                norm=np.vdot(ket,ket).real
                if norm:
                    x=H@ket
                    residual=x-(np.vdot(ket,x)/norm)*ket
                    speed+=np.sqrt(norm)*np.linalg.norm(residual)
        speeds.append(speed)
    moments=[]; frobenius=[]; eigenvalue_floors=[]
    for i in range(len(knots)):
        local=tuple(tuple(x[i] for x in bit) for bit in factors)
        series=coefficients(algebra,local,H,order=4)
        moments.append(norm_distance(series).sum(axis=0)+1e-12)
        frobenius.append(np.sqrt(np.sum(abs(series)**2,axis=(0,2,3)))+1e-12)
        eigenvalue_floors.append([min(np.linalg.eigvalsh(restrict_cross(algebra,x,x))[0] for x in bit)-1e-12
                                 for bit in local])
    rows=[]
    certified=0.
    intact=True
    for i,(a,b) in enumerate(zip(knots[:-1],knots[1:])):
        radius=(b-a)/2
        d=interval_upper(moments[i],moments[i+1],radius,derivative,remainder)
        middle=model.evolve((a+b)/2)[0] if (i in (0,len(knots)//2,len(knots)-2)) else None
        if middle is not None:
            arrays=encoding.states(middle[None])
            local=reduce(algebra,arrays)
            measured=sum(float(norm_distance(x-y)[0]) for x,y in zip(*local))
            merge(checks,between_sample_bound=max(0.,measured-d))
        additive=.5+.5*min(1.,copies*d)
        low=np.minimum(eigenvalue_floors[i],eigenvalue_floors[i+1])-radius*np.asarray(speeds)
        f=max(frobenius[i]@(radius**np.arange(5)),frobenius[i+1]@(radius**np.arange(5)))
        f+=np.sqrt(2)*remainder*radius**5/factorial(5)
        via_fidelity=fidelity_interval_upper(f,low,copies)
        guessing=min(additive,via_fidelity)
        intact &= guessing<=.5+epsilon
        if intact:
            certified=float(b)
        rows.append({'start':float(a),'end':float(b),'upper_D':float(d),'sample_end_D':float(moments[i+1][0]),
                     'P_guess_upper':float(guessing),'P_guess_upper_additive':float(additive),
                     'P_guess_upper_spectral_floor_fidelity':via_fidelity,'min_eigenvalue_floor':low.tolist(),
                     'certified_prefix':bool(intact),
                     'global_first_derivative_D':derivative,'global_fifth_derivative_D':remainder,'copies':copies})
    return certified,rows


def spectral(model, encoding, access, observable, times, checks):
    """Reconstruct one accessible observable from exact transition amplitudes."""
    algebra=model.regions[access]
    V=model.vectors
    first,second=encoding.states(model.coefficients)
    amplitudes=sum(x@x.conj().T-y@y.conj().T for x,y in zip(first,second))
    compact=local_effect(algebra,observable)
    Oe=V.conj().T@act(algebra,compact,V)
    amplitudes=amplitudes*Oe.T
    omega=model.energies[:,None]-model.energies
    phase=np.exp(-1j*model.energies[:,None]*times)
    reconstructed=np.sum((amplitudes@phase.conj())*phase,axis=0)
    states=reduce(algebra,encoding.states(model.evolve(times)))
    actual=sum(np.einsum('tij,ji->t',x-y,observable) for x,y in zip(*states))
    merge(checks,spectral_reconstruction=np.max(abs(actual-reconstructed)))
    # Coalesce numerical splittings of degenerate frequencies before ranking.
    keys,ids=np.unique(np.round(omega.ravel(),10),return_inverse=True)
    values=np.bincount(ids,weights=amplitudes.real.ravel())+1j*np.bincount(ids,weights=amplitudes.imag.ravel())
    positive=np.flatnonzero(keys>0.)
    ranked=positive[np.argsort(abs(values[positive]))[::-1]]
    used=ranked[:12]
    dc=np.sum(values[keys==0]).real
    truncated=dc+2*(values[used]@np.exp(-1j*np.outer(keys[used],times))).real
    total=float(np.sum(abs(values[positive])**2))
    frequencies=[{'omega':float(keys[i]),'real':float(values[i].real),'imag':float(values[i].imag),
                  'power_fraction':float(abs(values[i])**2/total) if total else 0.} for i in ranked[:32]]
    widths=np.linspace(0,float(np.max(omega)),41)
    hist,_=np.histogram(keys[positive],bins=widths,weights=abs(values[positive])**2)
    weights=np.stack([sum(np.sum(abs(x)**2,axis=1) for x in bit) for bit in (first,second)])
    transitions=[{'bin_lo':float(a),'bin_hi':float(b),'spectral_power':float(p)} for a,b,p in zip(widths[:-1],widths[1:],hist)]
    weight_rows=[{'energy_above_ground':float(model.energies[i]-model.energies[0]),'weight0':float(weights[0,i]),
                  'weight1':float(weights[1,i])} for i in np.argsort(weights.sum(axis=0))[::-1][:32]]
    return {'gap':float(model.energies[1]-model.energies[0]),'frequency_count_above_1e_8':int(np.sum(abs(values[positive])>1e-8)),
            'top12_power_fraction':float(np.sum(abs(values[used])**2)/total) if total else 0.,
            'coefficients':frequencies,'histogram':transitions,'encoded_energy_weights':weight_rows,
            'curve':[{'Jt':float(t),'direct':float(a.real),'reconstructed':float(b.real),'top12':float(c)}
                     for t,a,b,c in zip(times,actual,reconstructed,truncated)]}


def controlled_model(model, H):
    active=copy(model)
    # The input is already prepared. Controls may deliberately have degenerate ground spaces.
    values,vectors=eigh(H.toarray(),check_finite=False,driver='evd')
    spectrum={'eigenvalues':values,'eigenvectors':vectors,'ground_state':vectors[:,0]}
    active.config=replace(model.config,H=H,spectrum=spectrum)
    active.vectors=spectrum['eigenvectors']
    active.energies=spectrum['eigenvalues']
    active.coefficients=active.vectors.conj().T@active.basis
    return active


def matched_hamiltonians(model,access):
    cfg=model.config
    n,a=cfg.parts.n,cfg.parts.a
    base=cfg.mu*cfg.parts.interaction
    word=lambda i,j: even_monomial(model.majoranas,tuple(sorted((i,j))))
    adjacency=[(i,i+1) for side in (0,n) for i in range(side,side+n-1)]
    hopping=cfg.mu/2*sum(word(i,j) for i,j in adjacency)
    source=range(min(a,n-a))
    receive=tuple(i for i in model.regions[access].indices if i>=n+a)
    cross=tuple(zip(source,receive))
    minimal=cfg.mu/2*sum(word(i,j) for i,j in cross[:2])
    single=cfg.mu/2*sum(word(i,j) for i,j in cross)
    return [('interacting_SYK',cfg.H,tuple((i,n+i) for i in range(n))),
            ('decoupled_SYK',(1+cfg.eta)*cfg.parts.left+(1-cfg.eta)*cfg.parts.right,()),
            ('quadratic_Majorana',base+hopping,tuple((i,n+i) for i in range(n))),
            ('coupled_fermion_links',single,cross),
            ('two_link_exchange',minimal,cross[:2])]
