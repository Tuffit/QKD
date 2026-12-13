"""Small local chains with independently checkable physical subsystems."""

from dataclasses import dataclass
from math import prod

import numpy as np
from scipy.sparse import eye, kron as sparse_kron

from experiments.experiment_003_fermionic_access import Access, norm_distance
from majorana_algebra import majorana_operators


Z = np.diag([1.,-1.])
X = np.array([[0.,1.],[1.,0.]])
LOWER = np.array([[0.,1.],[0.,0.]])


def embed(site_operator, dims, sites):
    """Place a local tensor operator on any ordered set of subsystems."""
    rest = tuple(i for i in range(len(dims)) if i not in sites)
    order = (*sites,*rest)
    indices = np.arange(prod(dims)).reshape(dims).transpose(order).ravel()
    M = np.zeros((len(indices),len(indices)),complex)
    M[np.ix_(indices,indices)] = np.kron(site_operator,np.eye(prod(dims[i] for i in rest)))
    return M


def reduce_ket(ket, dims, sites):
    rest = tuple(i for i in range(len(dims)) if i not in sites)
    psi = ket.reshape(dims).transpose((*sites,*rest)).reshape(prod(dims[i] for i in sites),-1)
    return psi@psi.conj().T


def distance(rhos):
    return float(norm_distance(rhos[0]-rhos[1]))


def spectral_norm(H):
    return float(np.max(abs(np.linalg.eigvalsh(H))))


@dataclass(frozen=True)
class Chain:
    name: str
    dims: tuple
    initial: np.ndarray
    links: tuple
    onsite: tuple
    site_link: np.ndarray
    majoranas: tuple = ()

    @property
    def length(self):
        return len(self.dims)

    @property
    def H(self):
        return sum(self.links)+sum(self.onsite)

    @property
    def boundary(self):
        return (self.length-1,)

    def marginals(self, pair, sites=None):
        if sites is None:
            sites = self.boundary
        return tuple(reduce_ket(ket,self.dims,sites) for ket in pair.T)


def vacuum_excitation(length, width, mode):
    dims = (2**width,)*length
    wire = np.zeros(dims,complex)
    wire[(1 << (width-1-mode),)+(0,)*(length-1)] = 1.
    return wire.ravel()


def hopping(site, other, dims, width):
    a = embed(LOWER,(2,)*(len(dims)*width),(site,))
    b = embed(LOWER,(2,)*(len(dims)*width),(other,))
    return a.conj().T@b+b.conj().T@a


def spin_chain(length,g=1.,internal=False):
    width = 2 if internal else 1
    dims = (2**width,)*length
    link = (g/width)*sum(hopping(k,width+k,dims[:2],width) for k in range(width))
    links = tuple(embed(link,dims,(j,j+1)) for j in range(length-1))
    if internal:
        # Fixed local exchange and staggered detuning, identical under both bits.
        exchange = hopping(0,1,(4,),2)
        detune = np.kron(Z,np.eye(2))-np.kron(np.eye(2),Z)
        onsite = tuple(embed(.71*exchange+(-1)**j*.31*detune,dims,(j,)) for j in range(length))
        initial = np.column_stack([vacuum_excitation(length,2,m) for m in (0,1)])
    else:
        onsite = tuple(np.zeros_like(links[0]) for _ in dims)
        initial = np.zeros((prod(dims),2),complex)
        initial[0,0] = initial[prod(dims)//2,1] = 1.
    return Chain('internal block' if internal else 'spin',dims,initial,links,onsite,link)


def fermion_chain(length,g=1.):
    dims = (4,)*length
    local = majorana_operators(4)
    majoranas = tuple(majorana_operators(2*length))

    def rail_link(operators,left,right):
        ca = (operators[2*left]+1j*operators[2*left+1])/np.sqrt(2)
        cb = (operators[2*right]+1j*operators[2*right+1])/np.sqrt(2)
        return ca.getH()@cb+cb.getH()@ca

    link = ((g/2)*sum(rail_link(local,k,k+2) for k in (0,1))).toarray()
    links = tuple(((g/2)*sum(rail_link(majoranas,2*j+k,2*j+k+2) for k in (0,1))).toarray()
                  for j in range(length-1))
    onsite = tuple(np.zeros_like(links[0]) for _ in dims)
    initial = np.column_stack([vacuum_excitation(length,2,m) for m in (0,1)])
    return Chain('fermion dual rail',dims,initial,links,onsite,link,majoranas)


def path_transfer(length,t,rate):
    """Single-excitation transfer probability for a uniform open path."""
    k = np.pi*np.arange(1,length+1)/(length+1)
    a = (2/(length+1))*np.sum(np.sin(k)*np.sin(length*k)*np.exp(-2j*rate*t*np.cos(k)))
    return float(abs(a)**2)


def parity_diagonal(d):
    return np.array([(-1.)**i.bit_count() for i in range(d)])


def validate_chain(chain,g,tol):
    H,initial = chain.H,chain.initial
    input_complement = distance(chain.marginals(initial,tuple(range(1,chain.length))))
    assert input_complement<=tol
    errors = dict(initial_outside_A=input_complement,max_link_excess=0.,link_support=0.,
                  hermiticity=0.,onsite_support=0.,global_parity=0.,initial_sector=0.)
    for j,V in enumerate(chain.links):
        errors['max_link_excess'] = max(errors['max_link_excess'],spectral_norm(V)-g)
        errors['link_support'] = max(errors['link_support'],
            float(np.max(abs(V-embed(chain.site_link,chain.dims,(j,j+1))))))
    for j,h in enumerate(chain.onsite):
        dim = chain.dims[j]
        others = prod(chain.dims)//dim
        order = (j,*[i for i in range(chain.length) if i!=j])
        idx = np.arange(len(H)).reshape(chain.dims).transpose(order).ravel()
        local = np.trace(h[np.ix_(idx,idx)].reshape(dim,others,dim,others),axis1=1,axis2=3)/others
        errors['onsite_support'] = max(errors['onsite_support'],float(np.max(abs(h-embed(local,chain.dims,(j,))))))
    terms = (*chain.onsite,*chain.links,H)
    errors['hermiticity'] = max(float(np.max(abs(v-v.conj().T))) for v in terms)
    if chain.majoranas:
        p = parity_diagonal(len(H))
        errors['global_parity'] = max(float(np.max(abs(v*(p[:,None]-p)))) for v in terms)
        errors['initial_sector'] = float(np.max(abs(initial*(p[:,None]+1.))))
    return errors


def validate_fermion_marginal(chain,wave,sites):
    modes = tuple(m for s in sites for m in (2*s,2*s+1))
    access = Access.build('physical modes',modes,len(chain.dims)*2)
    signed = tuple(access.ensemble(ket[None,:,None])[0][0] for ket in wave.T)
    dense = chain.marginals(wave,sites)
    return max(float(np.max(abs(a-b))) for a,b in zip(signed,dense))


def direct_shortcut(chain,strength):
    return embed(chain.site_link*strength,chain.dims,(0,chain.length-1))
