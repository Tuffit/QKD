"""Publicly calibrated encodings and their accessible fermionic states."""

from dataclasses import dataclass
from math import pi

import numpy as np
from scipy.linalg import block_diag
from scipy.sparse.linalg import expm_multiply

from experiment_001 import check_residuals
from experiments.experiment_003_fermionic_access import even_monomial, norm_distance, optimal_measurement
from experiments.experiment_004_access import Algebra, ensemble_distance, region_indices, validate_expectations
from experiments.experiment_004_dynamics import merge
from experiments.experiment_007_protocol import TOL


PRIMARY = ('I_nonselective', 'II_unitary', 'III_opposite_A0', 'IV_public_outcome')
PHIS = (pi/16, pi/8, pi/4, 3*pi/8, pi/2)


@dataclass(frozen=True)
class Encoding:
    name: str
    family: str
    words: tuple
    angle: float | None
    public: tuple
    coefficients: tuple
    preparation: str

    def states(self, wave):
        return tuple(tuple(wave @ matrix for matrix in bit) for bit in self.coefficients)


class ReleaseModel:
    def __init__(self, config, names):
        self.config = config
        self.names = names
        self.majoranas = (*config.parts.joint['L'], *config.parts.joint['R'])
        self.regions = {label: Algebra.build(label, word, config.parts.n)
                        for label, word in region_indices(config.parts.n, config.parts.a).items()}
        pool = config.parts.operators
        rng = np.random.default_rng(8027 + config.parts.n)
        candidates = [[name for name, op in pool.items() if op.indices[-1] < config.parts.a and
                       len(op.indices) == len(pool[a].indices) and name != a] for a in names[:2]]
        # The four-site Alice region has exactly one quartic word.
        self.controls = tuple(str(rng.choice(words)) if words else a for a,words in zip(names[:2],candidates))
        self.keys = tuple(dict.fromkeys((*names[:2], *self.controls)))
        self.basis = np.column_stack([config.ground, *(pool[name].matrix @ config.ground for name in self.keys)])
        self.vectors = config.spectrum['eigenvectors']
        self.energies = config.spectrum['eigenvalues']
        self.coefficients = self.vectors.conj().T @ self.basis
        self.checks = dict(config.checks)
        merge(self.checks, eigenbasis_unitarity=np.max(abs(self.vectors.conj().T @ self.vectors - np.eye(len(config.ground)))))

    def evolve(self, times, packed=None, scale=1.):
        coefficients = self.coefficients if packed is None else self.vectors.conj().T @ packed
        times = np.atleast_1d(times)
        weighted = np.exp(-1j*scale*times[:, None]*self.energies[None, :])[:, :, None] * coefficients
        return (self.vectors @ weighted.transpose(1, 0, 2).reshape(len(self.vectors), -1)).reshape(
            len(self.vectors), len(times), -1).transpose(1, 0, 2)

    def encodings(self, angle_scan=True):
        a0,a1 = self.names[:2]
        identity = np.eye(self.basis.shape[-1], dtype=complex)
        g = identity[:, 0]
        def ket(name):
            return identity[:, 1+self.keys.index(name)]
        def make(name, family, words, angle, public, coefficient, prep):
            return Encoding(name, family, words, angle, public, coefficient, prep)
        def ordinary(name, words):
            return make(name, 'II', words, None, ('none',), tuple((ket(w)[:, None],) for w in words),
                        'deterministic parity-even local unitary')
        yield make(PRIMARY[0], 'I', (a0,a1), None, ('none',),
                   tuple((np.column_stack((g,ket(w)))/np.sqrt(2),) for w in (a0,a1)),
                   'nonselective local projective measurement with private outcome discarded')
        yield ordinary(PRIMARY[1], (a0,a1))
        for index, word in enumerate((a0,a1)):
            angles = PHIS if angle_scan else (pi/4,)
            for phi in angles:
                base = f'III_opposite_A{index}'
                name = base if phi == pi/4 else f'{base}_phi_{phi/pi:.4f}pi'
                coef = tuple(((np.cos(phi)*g+sign*1j*np.sin(phi)*ket(word))[:, None],) for sign in (1,-1))
                yield make(name,'III',(word,word),phi,('none',),coef,'deterministic opposite local rotations')
        yield make(PRIMARY[3], 'IV', (a0,a1), None, ('minus','plus'),
                   tuple(tuple(((g+sign*ket(w))/2)[:, None] for sign in (-1,1)) for w in (a0,a1)),
                   'local projective instrument with public outcome at preparation')
        yield ordinary('matched_support_unitary', self.controls)

    def describe(self, encoding):
        factors = encoding.states(self.basis)
        global_D = float(sum(ensemble_distance(a,b) for a,b in zip(*factors)))
        raw = [np.concatenate(x, axis=-1) for x in factors]
        physical_D = float(ensemble_distance(*raw))
        prep = [float(np.sum(x.conj()*(self.config.H@x)).real-self.energies[0]) for x in raw]
        angles = encoding.angle
        overlap = analytical = None
        compatible = True
        supports=[]
        for word in encoding.words:
            op = self.config.parts.operators[word]
            supports.append(list(op.indices))
            compatible &= len(op.indices)%2==0 and op.indices[-1]<self.config.parts.a
        if not compatible:
            raise RuntimeError('Encoding must be an even operation in the inaccessible Alice region')
        if angles is not None:
            A = self.config.parts.operators[encoding.words[0]].matrix
            g = self.config.ground
            overlap = float(abs(np.vdot(raw[0],raw[1]))**2)
            analytical = float(np.cos(2*angles)**2 + abs(np.vdot(g,A@g))**2*np.sin(2*angles)**2)
            merge(self.checks, opposite_rotation_overlap=abs(overlap-analytical),
                  pure_trace_distance_squared=abs(physical_D**2-(1-overlap)))
        return {'encoding':encoding.name, 'family':encoding.family, 'operators':encoding.words, 'phi':angles, 'public_at_preparation':encoding.public,
                'post_preparation_messages':0, 'support_L':supports, 'even_local':compatible, 'preparation':encoding.preparation,
                'global_physical_D':physical_D, 'global_with_public_D':global_D, 'global_overlap_squared':overlap,
                'analytical_overlap_squared':analytical,'injected_energy_0':prep[0],'injected_energy_1':prep[1],
                'average_injected_energy':float(np.mean(prep))}


def reduce(algebra, factors):
    return tuple(tuple(algebra.ensemble(x) for x in branch) for branch in factors)


def bures_contribution(first,second,checks):
    """Half the squared Procrustes residual, stable when fidelity is near one."""
    factors=[]
    for rho in (first,second):
        values,vectors=np.linalg.eigh(rho)
        merge(checks,density_psd=max(0.,float(-values.min())),
              density_hermiticity=np.max(abs(rho-rho.conj().swapaxes(-2,-1))))
        factors.append(vectors*np.sqrt(np.maximum(0.,values))[:,None,:])
    A,B=factors
    left,s,right=np.linalg.svd(A.conj().swapaxes(-2,-1)@B)
    aligned=B@right.conj().swapaxes(-2,-1)@left.conj().swapaxes(-2,-1)
    residual=.5*np.sum(abs(A-aligned)**2,axis=(-1,-2))
    direct=.5*np.trace(first+second,axis1=-1,axis2=-2).real-s.sum(axis=-1)
    merge(checks,fidelity_procrustes=np.max(abs(residual-direct)))
    return residual


def cq_observation(algebra, states, checks):
    """Return D, F squared and the probabilities of one common positive Helstrom effect."""
    ds, ps, gaps = [], [], []
    for first,second in zip(*states):
        d,p,_ = optimal_measurement(first,second,algebra)
        ds.append(d);ps.append(p);gaps.append(bures_contribution(first,second,checks))
    for bit in states:
        merge(checks, cq_normalization=np.max(abs(sum(np.trace(x,axis1=-1,axis2=-2) for x in bit)-1)))
    d=np.clip(np.sum(ds,axis=0),0,1)
    gap=np.clip(np.sum(gaps,axis=0),0,1)
    f=(1-gap)**2
    p=np.sum(ps,axis=0)[:,0,:].T
    merge(checks, helstrom_rule=np.max(abs((p[:,0]-p[:,1])-d)))
    public_p=np.asarray([[np.trace(x,axis1=-1,axis2=-2).real for x in bit] for bit in states])
    public_D=.5*abs(public_p[0]-public_p[1]).sum(axis=0)
    merge(checks, transcript_contractivity=max(0.,float(np.max(public_D-d))))
    return {'D':d,'F':f,'fidelity_root_gap':gap,'p0':np.clip(p[:,0],0,1),'p1':np.clip(p[:,1],0,1),'public_D':public_D}


def block_matrix(bit, i):
    return block_diag(*(rho[i] for rho in bit))


def check_evolution(model, encoding, wave, times, properties, checks):
    refs = np.unique([0, len(times)//3, len(times)-1])
    g=model.config.ground
    stationary=model.coefficients[:,0]
    merge(checks, ground_stationarity=np.linalg.norm(model.energies*stationary-model.energies[0]*stationary),
          initial_spectral_state=np.max(abs(wave[0]-model.basis)))
    factors=encoding.states(wave[refs]); initial=encoding.states(model.basis)
    errors=[np.max(abs(ensemble_distance(x,y)-ensemble_distance(s,t)))
            for x,y,s,t in zip(factors[0],factors[1],initial[0],initial[1])]
    merge(checks, global_distance_invariance=max(errors))
    for k,value in enumerate(factors):
        physical=np.concatenate(value,axis=-1)
        H=model.config.H
        applied=(H @ physical.transpose(1,0,2).reshape(len(g),-1)).reshape(len(g),len(refs),-1).transpose(1,0,2)
        energy=np.sum(physical.conj()*applied,axis=(1,2)).real-model.energies[0]
        merge(checks, conserved_energy=np.max(abs(energy-properties[f'injected_energy_{k}'])))
    if encoding.name in PRIMARY:
        for algebra in model.regions.values():
            merged=np.concatenate(factors[0],axis=-1)
            merge(checks, fermionic_reduction=validate_expectations(algebra,model.majoranas,merged,algebra.ensemble(merged)))


def restrict_cross(algebra, first, second):
    """Restriction of |first><second| summed over common ensemble branches."""
    pad=algebra.padded
    a,b=[(x[pad.indices]*pad.signs[:,None]).reshape(pad.dimension,-1) for x in (first,second)]
    return algebra.reconstruct(a @ b.conj().T)


def coefficients(algebra, initial, H, order=4):
    """Taylor coefficients of the accessible difference, using ket Krylov products."""
    series=[]
    for bit in initial:
        groups=[]
        for factor in bit:
            chain=[factor]
            for k in range(1,order+1):
                chain.append((-1j/k)*(H @ chain[-1]))
            groups.append([sum(restrict_cross(algebra,chain[j],chain[k-j]) for j in range(k+1)) for k in range(order+1)])
        series.append(np.asarray(groups))
    return series[0]-series[1]


def scaling(model, encoding, config_tag, checks):
    cfg=model.config
    initial=encoding.states(model.basis)
    terms={'left_SYK':(1+cfg.eta)*cfg.parts.left,'right_SYK':(1-cfg.eta)*cfg.parts.right,
           'interaction':cfg.mu*cfg.parts.interaction}
    dt=.001
    independent=tuple(tuple(expm_multiply(-1j*dt*cfg.H,x) for x in bit) for bit in initial)
    results=[]
    for region,algebra in model.regions.items():
        calc=coefficients(algebra,initial,cfg.H)
        contributions={name:coefficients(algebra,initial,H)-calc[:, :1]*np.r_[1,0,0,0,0][None,:,None,None]
                       for name,H in terms.items()}
        magnitudes=norm_distance(calc).sum(axis=0)
        prediction=np.sum(calc*(dt**np.arange(5))[None,:,None,None],axis=1)
        measured=[restrict_cross(algebra,x,x)-restrict_cross(algebra,y,y) for x,y in zip(*independent)]
        merge(checks, taylor_vs_expm=np.max(abs(prediction-measured)),
              taylor_hermiticity=np.max(abs(calc-calc.conj().swapaxes(-2,-1))))
        first=next((k for k,x in enumerate(magnitudes) if x>1e-10),None)
        mixed=calc-sum(contributions.values())
        results.append({'config':config_tag,'encoding':encoding.name,'access':region,'leading_order':first,
                        'coeff_D_0_to_4':magnitudes.tolist(),
                        **{name:norm_distance(value).sum(axis=0).tolist() for name,value in contributions.items()},
                        'mixed_commutators':np.r_[0.,norm_distance(mixed).sum(axis=0)[1:]].tolist()})
    return results


def local_effect(algebra, operator):
    """Lift a compact even effect to the padded fermionic representation."""
    return (algebra.moments.T @ (algebra.reconstruction.T @ operator.T.ravel())).reshape(
        algebra.padded.dimension,algebra.padded.dimension).T


def act(algebra, padded_operator, factor):
    pad=algebra.padded
    permuted=(factor[pad.indices]*pad.signs[:,None]).reshape(pad.dimension,-1)
    out=np.empty_like(factor)
    out[pad.indices]=(padded_operator @ permuted).reshape(factor.shape)*pad.signs[:,None]
    return out


def compact_word(algebra, indices):
    indices=tuple(sorted(indices))
    for word,representative in algebra.basis:
        if word==indices:
            return representative.toarray()
    raise ValueError(f'Even word {indices} is unavailable to {algebra.label}')


def observable_projection(observable):
    levels, vectors=np.linalg.eigh(observable)
    bins=np.cumsum(np.r_[False,np.diff(levels)>1e-10])
    return levels[np.r_[True,np.diff(levels)>1e-10]],vectors,np.eye(bins[-1]+1)[bins]


def measured(states, readout):
    levels,V,bins=readout
    probs=np.stack([np.concatenate([(np.einsum('ij,tij->tj',V.conj(),rho@V).real @ bins) for rho in bit],axis=1)
                    for bit in states])
    return levels,probs,np.clip(.5*abs(probs[0]-probs[1]).sum(axis=-1),0,1)


def energy_readout(model, algebra):
    cfg=model.config
    n,a=cfg.parts.n,cfg.parts.a
    available=set(algebra.indices)
    pairs=[compact_word(algebra,(i,n+i)) for i in range(a,n) if {i,n+i}<=available]
    H=(cfg.mu/2)*sum(pairs,start=np.zeros((algebra.dimension,algebra.dimension),complex))
    for word in cfg.parts.couplings:
        support=tuple(n+i for i in word)
        if set(support)<=available and cfg.eta!=1.:
            op=even_monomial(model.majoranas,support)
            projection=(op.conj().multiply(cfg.parts.right).sum()/len(cfg.ground)).real
            H+=(1-cfg.eta)*projection*compact_word(algebra,support)
    return H,pairs


def validated(checks):
    check_residuals(checks,TOL)
