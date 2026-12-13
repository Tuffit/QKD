"""Held-out disorder, noisy readout and capture for the engineered chain."""

from itertools import product

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import roots_hermitenorm

from experiments.experiment_003_fermionic_access import Access, norm_distance
from experiments.experiment_017_locality_bound import delta, perturbation_bound
from experiments.experiment_017_models import distance, reduce_ket
from experiments.experiment_018_physics import (
    HIDE, RELEASE, Path, clean_channel, engineered, endpoint, guessing, honest_decoding,
    occupation, physical_chain, rail_bound, transfer,
)


SEEDS = tuple(range(1801,1821))
ROBUST_LENGTHS = (8,24)
LINK_LEVELS = (.001,.005,.01,.02,.05,.1)
ONSITE_LEVELS = (.01,.05,.1)
PARASITIC_LEVELS = (.001,.005,.01,.025)
WINDOW = (.75,1.25)


def accessible(particle):
    """Boundary state from the two rail amplitudes for each input."""
    x = np.asarray(particle)
    r = np.zeros((*x.shape[:-2],2,4,4),complex)
    # Occupation basis indices 2 and 1 label rail 0 and rail 1.
    r[...,1:3,1:3] = np.einsum('...bi,...bj->...bij',x[...,::-1],x[...,::-1].conj())
    r[...,0,0] = np.clip(1.-np.sum(abs(x)**2,axis=-1),0.,1.)
    return r


def onsite_states(links,perturbations,times):
    n = len(links)+1
    path = np.diag(links,1)+np.diag(links,-1)
    H = np.kron(path,np.eye(2)).astype(float)
    for j,A in enumerate(perturbations):
        H[2*j:2*j+2,2*j:2*j+2] += A
    E,Q = eigh(H)
    t = np.atleast_1d(times)
    x = np.einsum('te,ie,je->tji',np.exp(-1j*t[:,None]*E),Q[-2:],Q[:2])
    return accessible(x)


def first_crossing(times,values,q,evaluate):
    ix = np.flatnonzero(values>=q-1e-12)
    if not len(ix):
        return None,None
    a = int(ix[0])
    b = a
    while b+1<len(values) and values[b+1]>=q-1e-12:
        b += 1
    def root(i,j):
        fa,fb = evaluate(times[i])-q,evaluate(times[j])-q
        return float(brentq(lambda t:evaluate(t)-q,times[i],times[j])) if fa*fb<0 else float(times[j])
    start = root(a-1,a) if a else float(times[0])
    end = root(b,b+1) if b+1<len(times) else None
    return start, end-start if end is not None else None


def _read_curves(rhos):
    frozen = honest_decoding(occupation(rhos),1)
    optimal = .5+.5*norm_distance(rhos[:,0]-rhos[:,1])
    return frozen,optimal


def disorder(out,checks,record):
    for length in ROBUST_LENGTHS:
        omega,links = engineered(length)
        d = length-1
        T = np.pi/(2*omega)
        times = np.unique(np.r_[np.linspace(0.,WINDOW[1]*T,501),T])
        target = int(np.searchsorted(times,T))
        for family,levels in (('link',LINK_LEVELS),('onsite',ONSITE_LEVELS),('parasitic',PARASITIC_LEVELS)):
            for severity,seed in product(levels,SEEDS):
                rng = np.random.default_rng(seed)
                J = links.copy()
                perturbation = 0.
                worst = 2*J
                if family=='onsite':
                    draws = rng.uniform(-1.,1.,size=(length,3))
                    A = np.array([np.array([[a+z,x],[x,a-z]]) /
                                  max(1.,abs(a)+np.hypot(x,z),2*abs(a)) for a,z,x in draws])
                    A *= severity
                    physical_max = max(np.max(abs(np.linalg.eigvalsh(A))),
                                       np.max(abs(np.trace(A,axis1=-2,axis2=-1))))
                    record(checks,'onsite_envelope',physical_max-severity)
                    get = lambda t:onsite_states(J,A,t)
                else:
                    if family=='link':
                        changed = J*(1+severity*rng.uniform(-1.,1.,d))
                        J = changed/max(1.,2*changed.max())
                        worst = np.minimum(1.,2*links*(1+severity))
                        record(checks,'link_envelope',max(0.,float(np.max(2*abs(J)-worst))))
                    if family=='parasitic':
                        perturbation = severity*float(rng.uniform(-1.,1.))
                    path = Path(J,shortcut=perturbation/2)
                    def get(t):
                        p = path.probability(np.atleast_1d(t))
                        r = np.zeros((len(p),2,2),complex)
                        r[:,0,0] = r[:,1,1] = np.sqrt(p)
                        return accessible(r)
                rhos = get(times)
                f,opt = _read_curves(rhos)
                evaluate = lambda t:float(_read_curves(get([t]))[0]['guess'][0])
                t95,dwell = first_crossing(times,f['guess'],RELEASE,evaluate)
                hidden,_ = first_crossing(times,opt,HIDE,lambda t:float(_read_curves(get([t]))[1][0]))
                peak_indices = np.flatnonzero(times>=T*WINDOW[0])
                peak = peak_indices[np.argmax(f['guess'][peak_indices])]
                # Worst-case envelope is independent of the particular random draw.
                base = rail_bound(times,worst/2)
                actual = rail_bound(times,J)
                if family=='parasitic':
                    base = perturbation_bound(times,base,severity)
                    actual = perturbation_bound(times,actual,abs(perturbation))
                    root = brentq(lambda t:float(rail_bound(t,worst/2))+2*t*severity-.02,0.,endpoint(worst/2,1,True))
                    generic = brentq(lambda t:float(delta(t,worst))+2*t*severity-.02,0.,endpoint(worst,1))
                else:
                    root = endpoint(worst/2,1,True)
                    generic = endpoint(worst,1)
                record(checks,'robust_actual_certificate',np.max(2*opt-1-actual))
                record(checks,'robust_worst_certificate',np.max(2*opt-1-base))
                out.append(dict(length=length,seed=seed,kind=family,level=severity,copies=1,nominal=T,
                    perturbation_full_norm=abs(perturbation),max_actual_link=float(2*J.max()),
                    frozen_guess=float(f['guess'][target]),frozen_conclusive=float(f['conclusive'][target]),
                    frozen_unconditional_correct=float(f['unconditional_correct'][target]),
                    frozen_conditional_correct=float(f['conditional_correct'][target]),
                    recalibrated_at_nominal=float(opt[target]),rescheduled_guess=float(f['guess'][peak]),
                    rescheduled_time=float(times[peak]),reschedule_lower=WINDOW[0]*T,reschedule_upper=WINDOW[1]*T,
                    first_95=t95,dwell_95=dwell,passive_crossing=hidden,perfect_time=None,
                    continuous_active_endpoint=root,product_edge_endpoint=generic,
                    demonstrated_active_over_51=None,active_evidence='analytic envelope, interventions not simulated'))


def noise_and_clock(out,clock_rows):
    for length in ROBUST_LENGTHS:
        omega,links = engineered(length)
        T = np.pi/(2*omega)
        t = np.linspace(0.,1.5*T,301)
        peak = 200
        nominal = transfer(t,omega,length-1)
        for name in ('particle loss','preparation bit flip','detector rail flip','dephasing'):
            if name=='dephasing' and length!=ROBUST_LENGTHS[0]:
                continue
            for level in (.001,.005,.01,.025,.05):
                if name=='particle loss':
                    p = np.exp(-level*t)*nominal
                elif name=='dephasing':
                    H = np.diag(links,1)+np.diag(links,-1)
                    rho = np.zeros((length,length),complex)
                    rho[0,0] = 1.
                    def rhs(_,x):
                        A = x.reshape(length,length)
                        return (-1j*(H@A-A@H)-level*(A-np.diag(np.diag(A)))).ravel()
                    ans = solve_ivp(rhs,(0.,t[-1]),rho.ravel(),t_eval=t,rtol=1e-10,atol=1e-12)
                    if not ans.success:
                        raise RuntimeError(ans.message)
                    p = np.clip(ans.y[-1].real,0.,1.)
                else:
                    p = nominal
                probs = clean_channel(p,p)
                if name.endswith('flip'):
                    probs[...,:2] = (1-level)*probs[...,:2]+level*probs[...,:2][...,::-1]
                q = honest_decoding(probs,1)
                opt = (.5+.25*np.sum(abs(probs[:,0]-probs[:,1]),axis=-1) if name!='detector rail flip'
                       else guessing(p,1))
                phase = int(np.argmax(q['guess']))
                t95,dwell = first_crossing(t,q['guess'],RELEASE,lambda x:float(np.interp(x,t,q['guess'])))
                out.append(dict(length=length,noise=name,level=level,copies=1,nominal=T,
                    frozen_guess=float(q['guess'][peak]),frozen_conclusive=float(q['conclusive'][peak]),
                    frozen_unconditional_correct=float(q['unconditional_correct'][peak]),
                    frozen_conditional_correct=float(q['conditional_correct'][peak]),perfect=None,
                    optimal_at_nominal=float(opt[peak]),rescheduled_time=float(t[phase]),
                    rescheduled_guess=float(q['guess'][phase]),first_95=t95,dwell_95=dwell,
                    security_scope=('ideal closed device, detector perturbation only' if name=='detector rail flip'
                                    else 'local input mixture' if name=='preparation bit flip' else 'honest noise only')))
        roots,weights = roots_hermitenorm(48)
        weights /= np.sqrt(2*np.pi)
        for fraction in np.linspace(0.,.2,41):
            width = T*fraction
            g = guessing(transfer(T+width*roots,omega,length-1),1)
            clock_rows.append(dict(kind='jitter',length=length,clock=T,offset_fraction=fraction,
                worst_bounded=float(guessing(transfer(T-width,omega,length-1),1)),
                gaussian_mean=float(g@weights),fixed_capture=None,evolving=None))


def capture(length,clock_rows,checks,record):
    omega,links = engineered(length)
    T = np.pi/(2*omega)
    h = np.diag(links,1)+np.diag(links,-1)
    E,Q = eigh(h)
    def evolve(t,v):
        return Q@(np.exp(-1j*t*E)*(Q.T@v))
    width = np.sqrt(length)*.035
    for offset in (0.,width):
        t0 = T+offset
        state = evolve(t0,np.eye(length)[:,0])
        # Swap occupied boundary mode and private vacuum. An even FSWAP
        # leaves zero occupation at the device output and stores its amplitude.
        memory = state[-1]
        before = abs(memory)**2
        state[-1] = 0.
        for t in np.linspace(t0,3*T,181):
            post = evolve(t-t0,state)
            norm = abs(memory)**2+np.vdot(post,post).real
            record(checks,'capture_norm',abs(norm-1.))
            clock_rows.append(dict(kind='capture',length=length,clock=t,offset_fraction=offset/T,
                worst_bounded=None,gaussian_mean=None,fixed_capture=float(guessing(before,1)),
                evolving=float(guessing(transfer(t,omega,length-1),1)),capture_clock=t0,
                output_after_capture=float(guessing(abs(post[-1])**2,1))))
    verify_fock_capture(checks,record)


def verify_fock_capture(checks,record):
    """Check the signed two-mode swap on a small independent Fock space."""
    _,J = engineered(2)
    chain = physical_chain(J)
    E,V = eigh(chain.H)
    U = (V*np.exp(-1.31j*E))@V.conj().T
    wave = U@chain.initial
    prepend = np.kron(wave,np.eye(4)[:,0,None])
    swap = Access.build('signed boundary-memory swap',(0,1,4,5,2,3),6)
    captured = prepend[swap.indices]*swap.signs[:,None]
    memory = tuple(reduce_ket(ket,(4,4,4),(2,)) for ket in captured.T)
    expected = chain.marginals(wave)
    record(checks,'capture_mem_density',max(np.max(abs(x-y)) for x,y in zip(memory,expected)))
    later = np.kron(U,np.eye(4))@captured
    recovered = tuple(reduce_ket(ket,(4,4,4),(2,)) for ket in later.T)
    record(checks,'capture_mem_stability',abs(distance(memory)-distance(recovered)))
