"""Preparations, fixed readouts and accessible effects for keyed escrow."""

import hashlib
import hmac
import secrets

import numpy as np

from experiments.experiment_003_fermionic_access import even_monomial, norm_distance
from experiments.experiment_008_states import bures_contribution, ensemble_distance, observable_projection
from experiments.experiment_010_hybrid_escrow import DEMO, likelihood_effect, outcome_effect, pad_model, qet_model
from experiments.experiment_011_physics import ENERGY, change_hamiltonian
from experiments.experiment_011_verification import majority, quantum_np
from experiments.experiment_012_operators import adjoint, extreme, hermitian, parity, pullback, trace


ALPHA=.95
N=1000
SUITES=('reference','local_keys','masked_keys')
PREFIX=b'Tuffit/QKD\x00Experiment-013\x00commit-v1\x00'


def encode_opening(bit,keys,salt):
    if bit not in (0,1) or not 1<=len(keys)<=65535 or any(not isinstance(k,int) or not 0<=k<256 for k in keys):
        raise ValueError('Invalid secret or key bytes')
    if not isinstance(salt,bytes) or len(salt)!=32:
        raise ValueError('A 32-byte salt is required')
    return PREFIX+bytes([bit])+len(keys).to_bytes(2,'big')+bytes(keys)+salt


def commit(bit,keys,salt=None):
    salt=secrets.token_bytes(32) if salt is None else salt
    return hashlib.sha3_256(encode_opening(bit,keys,salt)).digest(),salt


def verify(digest,bit,keys,salt):
    try:
        expected=commit(bit,keys,salt)[0]
    except (TypeError,ValueError):
        return False
    return isinstance(digest,bytes) and hmac.compare_digest(expected,digest)


def rotate(op,theta,state):
    return np.cos(theta)*state-1j*np.sin(theta)*(op@state)


def prepared(bank,suite):
    """No tuning on the held-out disorders or the forced score."""
    p=bank.p
    base=tuple(row[0][:,0] for row in bank.encoding.states(p.basis))
    b12=even_monomial(p.majoranas,(1,2))
    b02=even_monomial(p.majoranas,(0,2))
    quartic=even_monomial(p.majoranas,(0,1,2,3))
    bob=bank.pad_probe
    a=np.pi/64
    if suite=='reference':
        return np.column_stack(base)
    if suite=='local_keys':
        keys=lambda x:(x,rotate(b12,a,x),rotate(quartic,a,x),
                       rotate(b02,-a,rotate(b12,a,x)))
        return np.column_stack([v for x in base for v in keys(x)])
    if suite=='masked_keys':
        return np.column_stack([rotate(bob,(-1)**(b^j)*np.pi/4,x)
                                for b,x in enumerate(base) for j in (0,1)])
    raise ValueError(suite)


def roots(model,t):
    return (model.vectors*np.exp(-1j*t*model.energies))@adjoint(model.vectors)


def reduction(algebra,wave):
    return algebra.ensemble(wave.transpose(1,0)[:,:,None])


def check_density(states,weights):
    return max(float(np.max(abs(states-states.conj().swapaxes(-2,-1)))),
               float(np.max(abs(np.trace(states,axis1=-2,axis2=-1).real-weights))),
               max(0.,float(-np.linalg.eigvalsh(states).min())))


def distance(x,y,checks):
    D=float(np.clip(norm_distance(x-y),0.,1.))
    if D<1e-13:
        return D,0.
    gap=float(np.clip(bures_contribution(x[None],y[None],checks)[0],0.,1.))
    return D,gap


def product_distance(D,gap,n):
    if n==1:
        return float(D)
    if gap>=1.:
        return 1.
    return float(min(1.,n*D,np.sqrt(-np.expm1(2*n*np.log1p(-gap)))))


def normalize(matrix):
    return matrix/np.trace(matrix).real


def minimax_effect(scores,mask):
    """Maximize the lowest of a small set of affine readout scores."""
    import cvxpy as cp
    d=len(mask)
    E=cp.Variable((d,d),hermitian=True)
    strength=cp.Variable()
    constraints=[E >> 0,np.eye(d)-E >> 0,cp.multiply(~mask,E)==0]
    rows=[cp.real(cp.trace(E@delta))+offset>=strength for delta,offset in scores]
    problem=cp.Problem(cp.Maximize(strength),[*constraints,*rows])
    problem.solve(solver='SCS',eps=2e-8,max_iters=2000)
    if E.value is None:
        raise RuntimeError(f'Key-blind readout fit failed: {problem.status}')
    eig,V=np.linalg.eigh(hermitian(E.value)*mask)
    effect=((V*np.clip(eig,0.,1.))@adjoint(V))*mask
    lower=min(trace(effect,delta)+offset for delta,offset in scores)
    weights=np.maximum(0.,[row.dual_value for row in rows])
    weights=weights/weights.sum()
    delta=sum(w*d for w,(d,_) in zip(weights,scores))
    upper=np.maximum(np.linalg.eigvalsh(delta),0.).sum()+sum(w*c for w,(_,c) in zip(weights,scores))
    return effect,float(max(0.,upper-lower))


def vote_table(rule,p):
    from experiments.experiment_007_protocol import evaluate_count
    return evaluate_count(rule,N,1.,float(np.clip(p,0.,1.)))


class Bank:
    """Two deposited rails with the same access algebra as the reference."""

    def __init__(self,kind,seed=7,physical=None):
        self.kind=kind
        self.seed=seed
        self.checks={}
        if physical is None:
            q,_,_,_,self.theta,desc=qet_model(DEMO,seed=seed)
            (pad,self.encoding,_),_=pad_model(seed)
            self.q=change_hamiltonian(q,kind)
            self.p=change_hamiltonian(pad,kind)
            from experiments.experiment_008_states import compact_word, energy_readout
            self.qalg=self.q.regions[ENERGY]
            self.qmeter=energy_readout(q,self.qalg)[0]
            word=tuple(desc['N_side']+i for i in (4,5))
            self.B=compact_word(self.qalg,word)
        else:
            self.q,self.p,self.encoding=physical.q,physical.p,physical.penc
            self.qalg,self.qmeter,self.B=physical.qalg,physical.hb,physical.local_bob
            self.theta=physical.theta
        self.pad_probe=even_monomial(self.p.majoranas,(12,14))
        self.q_initial=self.q.evolve(0.)[0]
        self.release=(14.25,14.75) if kind=='quadratic' else (4.475,5.575)
        self._prepared={suite:prepared(self,suite) for suite in SUITES}
        self._q_cache={}
        self._pad_cache={}
        self._wave_cache={}
        q_waves=self.q_initial
        p_parity=parity(len(self.p.basis))
        q_parity=parity(len(q_waves))
        self.checks['prepared_norm']=max(float(np.max(abs(np.linalg.norm(w,axis=0)-1))) for w in self._prepared.values())
        self.checks['prepared_parity']=max(float(np.max(np.minimum(np.sum(abs(w[p_parity==0])**2,axis=0),
                                                                  np.sum(abs(w[p_parity==1])**2,axis=0))))
                                           for w in (*self._prepared.values(),))
        self.checks['q_prepared_parity']=float(np.max(np.minimum(np.sum(abs(q_waves[q_parity==0])**2,axis=0),
                                                                 np.sum(abs(q_waves[q_parity==1])**2,axis=0))))

    def pad_wave(self,suite,t):
        k=suite,t
        if k not in self._wave_cache:
            self._wave_cache[k]=self.p.evolve(t,self._prepared[suite])[0]
        return self._wave_cache[k]

    def pad(self,suite,t,region='I'):
        k=suite,t,region
        if k not in self._pad_cache:
            alg=self.p.regions[region]
            a=reduction(alg,self.pad_wave(suite,t)).reshape(2,-1,alg.dimension,alg.dimension)
            self.checks['pad_density']=max(check_density(a,1.),self.checks.get('pad_density',0.))
            self._pad_cache[k]=a
        return self._pad_cache[k]

    def q_parts(self,t):
        if t not in self._q_cache:
            self._q_cache[t]=reduction(self.qalg,self.q.evolve(t)[0])
            weights=np.sum(abs(self.q_initial)**2,axis=0)
            value=check_density(self._q_cache[t],weights)
            self.checks['qet_density']=max(value,self.checks.get('qet_density',0.))
        return self._q_cache[t]

    def hidden(self,suite,t,region='I',pad=None):
        key=self.pad(suite,t,region) if pad is None else pad
        rho=key.mean(axis=1)
        q=self.q_parts(t)
        return tuple(sum(np.kron(q[m],rho[b^m]) for m in (0,1)) for b in (0,1))

    def global_guess(self,suite,t):
        q=self.q.evolve(t)[0]
        p=self.pad_wave(suite,t).reshape(len(self.p.basis),2,-1)
        K=p.shape[-1]
        factors=tuple(np.column_stack([np.kron(q[:,m],p[:,b^m,j])/np.sqrt(K)
                                       for m in (0,1) for j in range(K)]) for b in (0,1))
        return .5+.5*float(ensemble_distance(*factors))

    def force(self,suite,region='I'):
        t=self.release[0]
        q=self.q_parts(t)
        all_p=self.pad(suite,t,region)
        alg=self.p.regions[region]
        if suite=='reference':
            Q=outcome_effect(*q)*self.qalg.even_mask
            P=outcome_effect(*all_p.mean(axis=1))*alg.even_mask
        else:
            # Neither submeasurement receives the key or the claimed bit.
            Q,q_gap=minimax_effect([(normalize(q[0]),0.),(-normalize(q[1]),1.)],self.qalg.even_mask)
            P,p_gap=minimax_effect([(x-y,0.) for x,y in zip(*all_p)],alg.even_mask)
            self.checks['key_blind_decoder_SDP_gap']=max(q_gap,p_gap,self.checks.get('key_blind_decoder_SDP_gap',0.))
        return Q,P

    def force_prob(self,suite,t,effects,region='I'):
        """Correctness per secret, QET outcome and independent preparation key.

        The public swap is averaged independently for each fixed key.
        """
        Q,P=effects
        q=self.q_parts(t)
        p=self.pad(suite,t,region)
        v=np.array([trace(Q,normalize(x)) for x in q])
        w=np.array([[trace(P,x) for x in y] for y in p])
        value=np.empty((2,2,p.shape[1]))
        for b in (0,1):
            for m in (0,1):
                score=[]
                for d in (0,1):
                    u=w[b^d^m]
                    z=v[m]*u+(1.-v[m])*(1.-u)
                    score.append(z if b^d==0 else 1.-z)
                value[b,m]=(score[0]+score[1])/2
        return np.clip(value,0.,1.)

    def active_pulse(self,suite,t,region='I'):
        wave=rotate(self.pad_probe,np.pi/8,self.pad_wave(suite,t/2))
        alg=self.p.regions[region]
        pad=reduction(alg,self.p.evolve(t/2,wave)[0]).reshape(2,-1,alg.dimension,alg.dimension)
        return self.hidden(suite,t,region,pad)

    def pull_force(self,effects):
        Q,P=effects
        t=self.release[0]
        return pullback(self.qalg,roots(self.q,t),Q),pullback(self.p.regions['I'],roots(self.p,t),P)


def np_effect(honest,other,target=ALPHA,mask=None):
    effects,dual=quantum_np((honest,),(other,),target)
    E=effects[0] if mask is None else effects[0]*mask
    if trace(E,other)-dual<=8e-8:
        return E,float(dual)
    # Degenerate generalized likelihood thresholds can leave an avoidable
    # primal-dual gap in the spectral interpolation. Reconstruct a feasible
    # small-algebra SDP and evaluate its scalar dual independently.
    import cvxpy as cp
    d=len(E)
    effect=cp.Variable((d,d),hermitian=True)
    completeness=cp.real(cp.trace(effect@honest))>=target
    constraints=[effect >> 0,np.eye(d)-effect >> 0,completeness]
    if mask is not None:
        constraints.append(cp.multiply(~mask,effect)==0)
    problem=cp.Problem(cp.Minimize(cp.real(cp.trace(effect@other))),constraints)
    problem.solve(solver='SCS',eps=1e-9,max_iters=3000)
    if effect.value is None:
        raise RuntimeError(f'Pairwise fit failed: {problem.status}')
    A=hermitian(effect.value)
    if mask is not None:
        A=A*mask
    eig,V=np.linalg.eigh(A)
    A=(V*np.clip(eig,0.,1.))@adjoint(V)
    if mask is not None:
        A=A*mask
    actual=trace(A,honest)
    mix=max(0.,(target-actual)/(1.-actual)) if actual<target else 0.
    A=(1.-mix)*A+mix*np.eye(d)
    y=max(0.,float(completeness.dual_value))
    value=y*target-np.maximum(np.linalg.eigvalsh(y*honest-other),0.).sum()
    dual=max(dual,value)
    return (A if trace(A,other)<trace(E,other) else E),float(dual)


def spectral_test(honest,other,V,groups,target):
    probability=lambda rho: np.maximum(0.,np.diag(adjoint(V)@rho@V).real@groups)
    weights=likelihood_effect(probability(honest),probability(other),target)
    return hermitian((V*(groups@weights))@adjoint(V))


def pad_effects(h,x,algebra,target=ALPHA):
    E,dual=np_effect(h,x,target,algebra.even_mask)
    _,V,G=observable_projection(h)
    predicted=spectral_test(h,np.eye(len(h))/len(h),V,G,target)
    V=np.eye(len(h))
    p=np.array([(i>>(len(h).bit_length()-2))&1 for i in range(len(h))])
    occupation=spectral_test(h,x,V,np.column_stack((1-p,p)),target)
    return {'direct':E,'expected':predicted*algebra.even_mask,'occupation':occupation},dual


def qet_gate(bank,t,m,theta,target):
    parts=[normalize(x) for x in bank.q_parts(t)]
    V=np.cos(theta)*np.eye(bank.qalg.dimension)-1j*(-1)**m*np.sin(theta)*bank.B
    h,x=(V@parts[a]@adjoint(V) for a in (m,m^1))
    _,basis,groups=observable_projection(bank.qmeter)
    A=spectral_test(h,x,basis,groups,target)
    return hermitian(adjoint(V)@A@V)*bank.qalg.even_mask


def spectral_pad(P,Q,E,b):
    """Exact full 16,384-dimensional maximum for a pad-only verifier."""
    PB=P if b==0 else np.eye(len(P))-P
    candidates=[]
    for outcome,R in enumerate((Q,np.eye(len(Q))-Q)):
        val,wq=extreme(R,parity(len(Q)))
        weight=val if outcome==0 else 1.-val
        F=weight*PB+(1.-weight)*(np.eye(len(P))-PB)
        lam,wp=extreme(E-F,parity(len(P)))
        p=float(np.vdot(wp,E@wp).real)
        q=float(np.vdot(wp,F@wp).real)
        candidates.append((lam,p,q,wq,wp))
    return max(candidates,key=lambda item:item[0])
