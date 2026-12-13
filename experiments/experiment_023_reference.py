"""Independent finite Fock, parity-check code and probability calculations.

No experimental modules are imported here. All times use hbar = max bond norm = 1.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, fsum, pi, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import brentq


def profile(length):
    raw = [sqrt(j*(length-j)) for j in range(1,length)]
    return 1/(2*max(raw)), np.asarray(raw)/(2*max(raw))


def path_probability(links,time,bridge=0.,potential=None):
    matrix = np.diag(links,1)+np.diag(links,-1)
    if potential is not None:
        matrix += np.diag(potential)
    matrix[0,-1] += bridge
    matrix[-1,0] += bridge
    return float(abs(expm(-1j*time*matrix)[-1,0])**2)


def dephasing_grid(strength):
    """Independent 8-site density propagator, full exponential at each absolute time."""
    omega,edges = profile(8)
    H = np.diag(edges,1)+np.diag(edges,-1)
    # Column stacking, with a projector onto diagonal matrix entries.
    pop = np.diag(np.eye(8).ravel())
    G = 1j*(np.kron(H.T,np.eye(8))-np.kron(np.eye(8),H))+strength*(pop-np.eye(64))
    times = np.linspace(.85,1.15,61)*pi/(2*omega)
    dense = np.array([expm(t*G)[-1,0].real for t in times])
    # Starting the sparse grid at zero with the same 0.005 mirror step
    # controls for using a short propagation interval far from time zero.
    y = np.eye(64)[0]
    series = expm_multiply(csr_matrix(G),y,start=0.,stop=times[-1],num=231)
    return times,dense,series[170:,-1].real


def archive_draws(scenario,level,length=64):
    """Recreate prescribed disorder inputs, using a dense matrix exponential."""
    omega,edges = profile(length)
    T = pi/(2*omega)
    if scenario.startswith('shared '):
        return [(1-level,(1.,0.,0.)),(level,(0.,1.,0.))]
    if scenario in ('detector','preparation'):
        return [(1.,(1-level,level,0.))]
    if scenario=='particle loss':
        p = np.exp(-level*T)
        return [(1.,(p,0.,1-p))]
    if scenario=='dephasing':
        H = np.diag(edges,1)+np.diag(edges,-1)
        def derivative(t,y):
            rho = y.reshape(H.shape)
            off_diagonal = rho-np.diag(rho.diagonal())
            return (-1j*(H@rho-rho@H)-level*off_diagonal).ravel()
        initial = np.zeros(H.size,complex)
        initial[0] = 1.
        sol = solve_ivp(derivative,(0,T),initial,method='DOP853',rtol=2e-13,atol=1e-15)
        final = sol.y[:,-1].reshape(H.shape)
        if not sol.success or abs(np.trace(final)-1)>1e-12:
            raise ArithmeticError('Density integration failed')
        p = final[-1,-1].real
        return [(1.,(p,0.,1-p))]
    draws = []
    for seed in range(2001,2025):
        # Only these archived comparisons reuse the original random inputs.
        rng = np.random.default_rng([seed,20020])
        links = edges.copy()
        t = T
        bridge = 0.
        potential = None
        if scenario=='links':
            links *= 1+level*rng.uniform(-1.,1.,length-1)
            links /= max(1.,2*max(links))
        elif scenario=='clock':
            t *= 1+level*rng.uniform(-1.,1.)
        elif scenario=='calibration':
            links *= 1-level*rng.random()
        elif scenario=='parasitic':
            bridge = level*rng.uniform(-1.,1.)/2
        elif scenario=='onsite':
            potential = level*rng.uniform(-1.,1.,length)
        else:
            raise ValueError(scenario)
        p = min(1.,path_probability(links,t,bridge,potential))
        draws.append((1/24,(p,0.,1-p)))
    return draws


def hamming_word(bits):
    # Four parity equations of the extended code, shortening data positions
    # to the right by fixing them to zero before deleting them.
    a,b,c,d = (*bits,*([0]*(4-len(bits))))
    return (*bits,a^b^c,a^b^d,a^c^d,b^c^d)


@lru_cache(None)
def block_reference(width):
    words = [hamming_word(bits) for bits in product((0,1),repeat=width)]
    n = len(words[0])
    decoded = {}
    rank_good = 0
    rank_missed = 0
    for erased in product((False,True),repeat=n):
        surviving = [i for i,e in enumerate(erased) if not e]
        # Cardinality of the projected linear code is 2^rank.
        images = {tuple(word[i] for i in surviving) for word in words}
        if len(images)==len(words):
            rank_good += 1
            if sum(erased)>=4:
                rank_missed += 1
        elif sum(erased)<4:
            raise AssertionError('Unexpected erasure ambiguity')
        for errors in range((3-sum(erased))//2+1):
            for flipped in combinations(surviving,errors):
                for index,word in enumerate(words):
                    obs = tuple(-1 if erased[i] else (x^int(i in flipped)) for i,x in enumerate(word))
                    if obs in decoded:
                        raise AssertionError('Overlapping bounded-distance decoding balls')
                    decoded[obs] = index
    counts = Counter()
    for obs in product((0,1,-1),repeat=n):
        index = decoded.get(obs,-1)
        classification = 2 if index<0 else int(index!=0)
        counts[(classification,obs.count(0),obs.count(1),obs.count(-1))] += 1
    distances = [sum(x!=y for x,y in zip(a,b)) for a,b in combinations(words,2)]
    stats = dict(width=width,n=n,minimum=min(distances),diameter=max(distances),
                 full_rank_masks=rank_good,full_rank_outside_radius=rank_missed,
                 ternary_patterns=3**n,accepted_patterns=len(decoded),
                 all_inverted_index=decoded.get((1,)*n,-1))
    return words,decoded,counts,stats


def sizes(code,k=257):
    if code=='uncoded':
        return k,k
    if code.startswith('repeat'):
        n = k*int(code[-1])
        return n,n
    if code=='parity8':
        q,r = divmod(k,8)
        return k+q+int(r>0),k+(r%2)
    if code!='hamming4':
        raise ValueError(code)
    blocks,last = divmod(k,4)
    if not last:
        return blocks*8,blocks*8
    stats = block_reference(last)[3]
    return blocks*8+stats['n'],blocks*8+stats['diameter']


@lru_cache(None)
def block_law(width,channel):
    # Counts give the wrong and rejected masses directly, including small tails.
    terms = [[],[],[]]
    p,q,r = channel
    for (outcome,x,y,z),count in block_reference(width)[2].items():
        terms[outcome].append(count*p**x*q**y*r**z)
    return tuple(fsum(t) for t in terms)


@lru_cache(None)
def vote_or_parity(code,width,channel):
    p,q,r = channel
    n = width+1 if code=='parity8' else int(code[-1])
    mass = [0.,0.,0.]
    for e in range(n+1):
        for f in range(n-e+1):
            c = n-e-f
            if code=='parity8':
                # Fill one erased position by its parity. With no erasures
                # the received word must already have even weight.
                rejected = e>1 or (e==0 and f%2==1)
                outcome = 2 if rejected else int(f>0)
            else:
                outcome = 2 if c==f else int(f>c)
            mass[outcome] += comb(n,e)*comb(n-e,f)*p**c*q**f*r**e
    return tuple(mass)


def payload(code,channel,k=257):
    """Accumulate correct, wrong and declared failure as disjoint events."""
    if code=='uncoded':
        blocks = [(channel,k)]
    elif code=='hamming4':
        blocks = [(block_law(4,channel),k//4)]
        if k%4:
            blocks.append((block_law(k%4,channel),1))
    elif code=='parity8':
        blocks = [(vote_or_parity(code,8,channel),k//8)]
        if k%8:
            blocks.append((vote_or_parity(code,k%8,channel),1))
    else:
        blocks = [(vote_or_parity(code,1,channel),k)]
    exact,wrong,failure = 1.,0.,0.
    for (good,bad,erased),count in blocks:
        for _ in range(count):
            failure += (exact+wrong)*erased
            wrong = wrong*(good+bad)+exact*bad
            exact *= good
    return exact,wrong,failure


def ideal_success(code,p,k=257):
    if code=='uncoded':
        return p**k
    if code.startswith('repeat'):
        return (1-(1-p)**int(code[-1]))**k
    if code=='parity8':
        return np.prod([(p**n+n*(1-p)*p**(n-1))**count
                        for n,count in ((9,k//8),(k%8+1,int(bool(k%8))))])
    answer = 1.
    for n,count in ((8,k//4),(4+k%4,int(bool(k%4)))):
        answer *= fsum(comb(n,j)*p**(n-j)*(1-p)**j for j in range(4))**count
    return answer


def times(length,code,r=1,k=257,eps=.02):
    omega,edges = profile(length)
    d = length-1
    h = r*sizes(code,k)[1]
    release = pi/(2*omega)
    # Direct product of physical hoppings rather than logarithmic endpoints.
    scale = 2*h*float(np.prod(edges))/factorial(d)
    hide = (eps/scale)**(1/d)
    def success(t):
        p = np.sin(omega*t)**(2*d)
        return 1-(1-ideal_success(code,p,k))**r
    first = brentq(lambda t:success(t)-.95,0,release,xtol=2e-13)
    return dict(T_hide=hide,T_release=release,T_complete95=first,nominal_ratio=hide/release,
                ratio95=hide/first,uncertified_interval=release-hide,erasure_clock_tolerance_for_95=release-first)


def corrected_time(length,h,delta,eps=.02):
    omega,_ = profile(length)
    start = 0.
    end = pi/(2*omega)
    for _ in range(90):
        # Invert a monotone upper envelope with a bracket.
        mid = (end+start)/2
        if 2*h*(omega*mid)**(length-1)+2*mid*delta>eps:
            end = mid
        else:
            start = mid
    return start


def parity_masks(width):
    return np.array([i.bit_count()&1 for i in range(1<<width)])


def creator(modes,mode):
    """Occupation-basis exterior multiplication with the sign from earlier modes."""
    mat = np.zeros((1<<modes,)*2)
    bit = 1<<(modes-1-mode)
    for mask in range(1<<modes):
        if mask&bit==0:
            mat[mask|bit,mask] = (-1)**((mask//(2*bit)).bit_count())
    return mat


def fock(length,copies=1,reference=0):
    # All boundary modes are consecutive at the end of the CAR ordering.
    modes = 2*copies*length+reference
    protected = 2*copies*(length-1)
    create = [creator(modes,j) for j in range(modes)]
    omega,edges = profile(length)
    parts = []
    states = np.eye(1<<modes,dtype=complex)[:,[0,0]]
    for j in range(copies):
        start = 2*j*(length-1)
        for bit in (0,1):
            states[:,bit] = create[start+bit]@states[:,bit]
        for pos,hop in enumerate(edges):
            left = start+2*pos
            right = left+2 if pos<length-2 else protected+2*j
            forward = sum(create[right+i]@create[left+i].T for i in (0,1))
            parts.append(hop*(forward+forward.T))
    return parts,states,create,omega


def reduce_output(psi,boundary_dim):
    amplitude = psi.reshape(-1,boundary_dim)
    return amplitude.T@amplitude.conj()


def distance(pair):
    return float(np.abs(np.linalg.eigvalsh(pair[0]-pair[1])).sum()/2)


def tensor(factors):
    result = np.ones((1,1))
    for factor in factors:
        result = np.kron(result,factor)
    return result


def joint_effect(K,a,audit,fail):
    result = np.zeros((len(fail)**K,)*2,complex)
    for selected in combinations(range(K),a):
        result += tensor([audit if j in selected else fail for j in range(K)])
    return result/comb(K,a)


@lru_cache(None)
def counts_by_good(K,a):
    # Coefficient expansion of (f_g+e_g x)^g (f_b+e_b x)^(K-g),
    # normalized by the number of challenge subsets.
    return [(g,j,comb(g,j)*comb(K-g,a-j)/comb(K,a))
            for g in range(K+1) for j in range(max(0,a+g-K),min(a,g)+1)]


def audit_bounds(K,a,alpha,eta):
    root = sqrt(eta)
    base = 1/comb(K,a)
    additive = min(1.,base+a*alpha+(K-a)*root)
    v = np.exp(np.linspace(np.log(1e-8),np.log(5.),81))
    # First column tests the symmetric comparison. All other columns
    # evaluate separately valid Young inequalities, including at eta zero.
    good = np.r_[root,eta*(1+1/v)]
    bad = np.r_[1+root,1+v]
    if eta==0.:
        bad[:] = 1.
    rows = np.zeros((K+1,len(good)))
    for g,j,weight in counts_by_good(K,a):
        rows[g] += weight*(1+alpha)**j*alpha**(a-j)*good**(g-j)*bad**(K-a-g+j)
    best = np.minimum(1.,np.max(rows,axis=0))
    return dict(ideal=base,additive=additive,symmetric=best[0],tilted=min(best[1:]),
                proven=min(additive,min(best)))
