"""Sparse fermionic cells and physically normalized chains for Experiment 019."""

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.sparse import csr_matrix, eye, kron
from scipy.sparse.linalg import expm_multiply

from experiments.experiment_003_fermionic_access import Access, norm_distance
from experiments.experiment_017_locality_bound import delta
from experiments.experiment_018_physics import engineered, endpoint, rail_bound
from majorana_algebra import majorana_operators
from syk_hamiltonian import generate_couplings, syk_hamiltonian


def size(A):
    return float(np.max(abs(A.data),initial=0.))


def rms(A):
    return float(np.linalg.norm(A.data)/np.sqrt(A.shape[0]))


def even_word(chi,indices):
    M = chi[indices[0]]
    for i in indices[1:]:
        M = M@chi[i]
    k = len(indices)
    return (2**(k//2)*1j**(k*(k-1)//2))*M


def fermion(chi,j):
    return (chi[2*j]+1j*chi[2*j+1])/np.sqrt(2)


@lru_cache(maxsize=None)
def cell_ops(p):
    chi = tuple(majorana_operators(p))
    bilinear = tuple(even_word(chi,w) for w in combinations(range(2*p),2))
    quartic = tuple(even_word(chi,w) for w in combinations(range(2*p),4))
    return chi,bilinear,quartic


def hopping(chi,p,i,j):
    result = csr_matrix(chi[0].shape,dtype=complex)
    for rail in (0,1):
        a,b = (fermion(chi,p*k+rail) for k in (i,j))
        result += a.getH()@b+b.getH()@a
    return result


@lru_cache(maxsize=None)
def bond(p):
    return hopping(tuple(majorana_operators(2*p)),p,0,1)


def embedded(A,cell,count,dim,span=1):
    return kron(kron(eye(dim**cell,format='csr'),A,format='csr'),
                eye(dim**(count-cell-span),format='csr'),format='csr')


@lru_cache(maxsize=192)
def local_disorder(p,seed,ell):
    seed_ = int(np.random.SeedSequence([seed,ell,19019]).generate_state(1)[0])
    chi,bilinear,_ = cell_ops(p)
    raw = syk_hamiltonian(chi,generate_couplings(2*p,J=1.,seed=seed_))
    generator = np.random.default_rng(np.random.SeedSequence([seed,ell,19020]))
    Q = sum(c*M for c,M in zip(generator.normal(size=len(bilinear)),bilinear))
    H4 = raw/rms(raw)
    H2 = Q/rms(Q)
    spectrum4 = np.linalg.eigvalsh(H4.toarray())
    spectrum2 = np.linalg.eigvalsh(H2.toarray())
    n4,n2 = max(abs(spectrum4)),max(abs(spectrum2))
    return H4,H2,(n4/n2)*H2,rms(raw),seed_


def occupied_inputs(cells,p,preparation):
    dim = 1 << p
    rail = 1 << (p-1)
    local = [0]*cells
    if preparation=='filled':
        if p>2:
            local = [1 << (p-3)]*cells
        else:
            local[1:] = [rail]*(cells-1)
    base = sum(q*dim**(cells-i-1) for i,q in enumerate(local))
    pos = np.array([base+(rail>>j)*dim**(cells-1) for j in (0,1)])
    a = np.zeros((dim**cells,2),complex)
    a[pos,np.arange(2)] = 1.
    return a,pos


@dataclass(frozen=True)
class Spec:
    name: str
    length: int
    majoranas: int
    family: str
    geometry: str
    strength: float
    placement: str = 'all'

    @property
    def modes(self):
        return self.majoranas//2

    def selected(self):
        if self.placement=='all':
            return tuple(range(self.length))
        if self.placement=='interior':
            return tuple(range(1,self.length-1))
        if self.placement=='selected':
            return (1,) if self.length>2 else ()
        raise ValueError(self.placement)


@dataclass
class Device:
    spec: Spec
    H: csr_matrix
    transport: csr_matrix
    onsite: tuple
    edges: np.ndarray
    caps: np.ndarray
    clock: float
    onsite_radius: float
    shortcut_cap: float
    local_rows: list

    @property
    def d(self):
        return 1 << self.spec.modes

    @property
    def L(self):
        return self.spec.length

    def initial(self,preparation):
        return occupied_inputs(self.L,self.spec.modes,preparation)[0]

    def certificate(self,t,preparation,copies=1,worst=False):
        edge = self.caps if worst else self.edges
        generic = delta(t,edge,copies)
        correction = 2*np.asarray(t)*self.shortcut_cap*copies
        generic = np.minimum(1.,generic+correction)
        creator = None
        if preparation=='vacuum':
            creator = np.minimum(1.,rail_bound(t,edge/2,copies)+2*np.asarray(t)*copies*self.onsite_radius+correction)
        return generic,creator

    def security_clock(self,preparation,copies=1,worst=False):
        from scipy.optimize import brentq

        edge = self.caps if worst else self.edges
        generic = endpoint(edge,copies)
        actual = self.shortcut_cap or (preparation=='vacuum' and self.onsite_radius!=0.)
        if not actual:
            creator = endpoint(edge/2,copies,True) if preparation=='vacuum' else None
            return generic,creator,max(generic,creator or 0.)
        def cross(which,limit):
            return brentq(lambda t:float(self.certificate(t,preparation,copies,worst)[which])-.02,
                          0.,limit,xtol=1e-13) if np.isfinite(limit) else np.inf
        if self.shortcut_cap:
            generic = cross(0,generic)
        creator = None if preparation!='vacuum' else cross(1,endpoint(edge/2,copies,True))
        return generic,creator,max(generic,creator or 0.)


def make_device(spec,seed=7,perturb='none',level=0.):
    p,L = spec.modes,spec.length
    dim = 1 << p
    w,J = engineered(L)
    if spec.geometry=='uniform':
        J = np.full(L-1,.5)
    elif spec.geometry=='cut':
        J[L//2-1] = 0.
    elif spec.geometry=='off':
        J[:] = 0.
    baseline = J.copy()
    rng = np.random.default_rng(np.random.SeedSequence([seed,19021]))
    link_caps = 2*J
    if perturb=='link':
        J *= 1+level*rng.uniform(-1.,1.,L-1)
        J /= max(1.,2*J.max())
        link_caps = np.minimum(1.,2*baseline*(1+level))
    if perturb=='stronger link':
        J[-1] *= 3.
    z = csr_matrix((dim,dim),dtype=complex)
    number = (fermion(cell_ops(p)[0],0).getH()@fermion(cell_ops(p)[0],0))-.5*eye(dim,format='csr')
    onsite = []
    stats = []
    radius = 0.
    for ell in range(L):
        h = z
        raw = None
        local_seed = None
        if spec.family!='none' and ell in spec.selected() and spec.strength:
            H4,H2,Hnorm,raw,local_seed = local_disorder(p,seed,ell)
            h = spec.strength*{'SYK':H4,'quadratic RMS':H2,'quadratic norm':Hnorm}[spec.family]
        if perturb=='onsite':
            h = h+2*level*rng.uniform(-1.,1.)*number
        specvals = np.linalg.eigvalsh(h.toarray())
        radius += (specvals[-1]-specvals[0])/2
        onsite.append(h)
        stats.append(dict(cell=ell+1,local_seed=local_seed,raw_syk_rms=raw,local_rms=rms(h),
                          local_norm=float(max(abs(specvals))),local_half_width=float((specvals[-1]-specvals[0])/2)))
    transport = sum(embedded(j*bond(p),ell,L,dim,2) for ell,j in enumerate(J))
    extra = 0.
    if perturb=='shortcut':
        extra = level
        transport += (level/2)*hopping(tuple(majorana_operators(p*L)),p,0,L-1)
    H = transport+sum(embedded(A,i,L,dim) for i,A in enumerate(onsite))
    # For worst-case onsite perturbations use the unperturbed radii plus the envelope.
    if perturb=='onsite':
        radius = sum(spec.strength*(np.ptp(np.linalg.eigvalsh(
            local_disorder(p,seed,ell)[{'SYK':0,'quadratic RMS':1,'quadratic norm':2}[spec.family]].toarray()))/2)
            for ell in spec.selected() if spec.family!='none' and spec.strength)
        radius += L*level
    return Device(spec,H,transport,tuple(onsite),2*J,link_caps,np.pi/(2*w),float(radius),
                  extra,stats)


def evolve(H,initial,clocks):
    """Uniform grids use sparse expm action; the matrix stays on the full Fock space."""
    t = np.asarray(clocks)
    if not len(t):
        return np.empty((0,*initial.shape),complex)
    A = -1j*H
    trace = A.diagonal().sum()
    if len(t)>1 and np.allclose(np.diff(t),t[1]-t[0],rtol=1e-10,atol=1e-13):
        return expm_multiply(A,initial,start=t[0],stop=t[-1],num=len(t),traceA=trace)
    return np.stack([expm_multiply(s*A,initial,traceA=s*trace) if s else initial for s in t])


def factors(wave,d,L,cells):
    env = tuple(i for i in range(L) if i not in cells)
    array = np.moveaxis(wave,-1,1).reshape(len(wave),2,*((d,)*L))
    ordered = array.transpose((0,1,*[2+i for i in (*cells,*env)]))
    return ordered.reshape(len(wave),2,d**len(cells),-1)


def regions(wave,device,cells):
    a = factors(wave,device.d,device.L,cells)
    return a@a.conj().swapaxes(-1,-2)


def reduced_distance(rhos):
    return norm_distance(rhos[...,0,:,:]-rhos[...,1,:,:])


def independent_marginal(wave,p,L,cells):
    a = Access.build('whole fermionic cells',tuple(p*j+k for j in cells for k in range(p)),p*L)
    return np.stack([a.ensemble(wave[:,:,j:j+1])[0] for j in (0,1)],axis=1)


def occupations(rhos,p):
    diagonals = np.maximum(np.diagonal(rhos,axis1=-2,axis2=-1).real,0.)
    bins = diagonals.reshape(*diagonals.shape[:-1],4,-1).sum(axis=-1)
    return np.stack((bins[...,2],bins[...,1],bins[...,0]+bins[...,3]),axis=-1)
