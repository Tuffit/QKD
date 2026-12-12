"""Finite early interventions, controlled evolution, and fixed energy readouts."""

from itertools import product

import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from scipy.sparse.linalg import expm_multiply

from experiments.experiment_003_fermionic_access import norm_distance
from experiments.experiment_004_dynamics import merge
from experiments.experiment_006_statistics import covariance_solution
from experiments.experiment_008_decoders import attack_probabilities, effect_probabilities
from experiments.experiment_008_states import (
    act, compact_word, energy_readout, local_effect, measured, observable_projection, reduce,
)
from experiments.experiment_008_windows import independent_guess
from experiments.experiment_009_inference import choose_rule, conditionals
from experiments.experiment_009_physics import global_derivative_norm, trajectory


POLICIES=('passive','two_projective','two_weak','three_adaptive_projective','three_adaptive_weak',
          'coherent_memory','record_only','early_fixed_local_pulse')


def guessing_for_factors(algebra,factors,copies):
    states=reduce(algebra,tuple(tuple(x[None] for x in group) for group in factors))
    probs=sum(effect_probabilities(x[0],y[0]) for x,y in zip(*states))
    return float(independent_guess(*np.clip(probs,0,1),copies))


def finite_attacks(model,encoding,access,schedule,checks):
    cfg=model.config
    algebra=model.regions[access]
    copies=schedule['copies']
    T=schedule['T_lock']
    design={'candidate':schedule['candidate'],'copies':copies,'access':access}
    rows=[]
    operation=cfg.parts.operators[model.names[2]].matrix
    strength=cfg.mu/2
    groups=encoding.states(model.basis)
    certified=schedule.get('T_lock_certified',0.)
    cutoffs=[T/4,T/2,T]
    if certified>0.:
        cutoffs.extend((certified/2,certified))
    for cutoff in np.unique(cutoffs):
        time_fields={'T':float(cutoff),'inside_certified_prefix':bool(cutoff<=certified)}
        for name in POLICIES:
            p=attack_probabilities(model,algebra,encoding,cutoff,name,checks)
            rows.append({**design,**time_fields,'policy':name,
                         'P_guess':float(independent_guess(*p,copies)),
                         'resource':'one probe flag qubit' if name=='coherent_memory' else 'classical histories or a fixed pulse',
                         'claim':'achievable lower bound on early success'})
        for first,last in ((1,1),(-1,-1),(1,-1),(-1,1)):
            factors=tuple(tuple(expm_multiply(-1j*cutoff/2*(cfg.H+last*strength*operation),
                                             expm_multiply(-1j*cutoff/2*(cfg.H+first*strength*operation),x))
                                for x in bit) for bit in groups)
            rows.append({**design,**time_fields,'policy':f'bounded_local_H_{first}_{last}',
                         'P_guess':guessing_for_factors(algebra,factors,copies),'K_norm_bound':float(strength),
                         'resource':'accessible even Hamiltonian, one preprogrammed switch',
                         'claim':'achievable lower bound on early success'})
    return rows


def acceleration(model,encoding,access,schedule,descriptor,checks):
    cfg=model.config
    width=float(model.energies[-1]-model.energies[0])
    derivative=global_derivative_norm(model,encoding,1)
    norm=cfg.mu/2
    t=schedule['T_unlock']
    original=encoding.states(model.evolve(t)[0])
    copies=schedule['copies']
    algebra=model.regions[access]
    minimum_D=.9/copies
    rows=[]
    for factor in (1.,2.,10.):
        scaled=tuple(tuple(expm_multiply(-1j*(t/factor)*(factor*cfg.H),x) for x in bit)
                     for bit in encoding.states(model.basis))
        merge(checks, global_clock_rescaling=max(np.linalg.norm(x-y) for p,q in zip(original,scaled) for x,y in zip(p,q)))
        rows.append({'candidate':schedule['candidate'],'model':'uniform_H_rescaling','scale':factor,'laboratory_Jt':t/factor,
                     'effective_Jt':t,'P_guess':guessing_for_factors(algebra,scaled,copies),'H_bandwidth':width*factor,
                     'copies':copies,'passive_speed_limit_Jt':minimum_D/(derivative*factor) if derivative else None,
                     'bounded_active_speed_limit_Jt':minimum_D/(descriptor['D_global']*(width+2*norm)) if descriptor['D_global'] else None,
                     'K_norm_max':float(norm),'resource':'uniform control of the actual encoded Hamiltonian'})
    rows.append({'candidate':schedule['candidate'],'model':'classical_H_only','copies':copies,'P_guess':.5,
                 'resource':'public Hamiltonian, also both hypotheses, no encoded input'})
    rows.append({'candidate':schedule['candidate'],'model':'global_encoded_state','copies':copies,'laboratory_Jt':0.,
                 'P_guess':.5+.5*descriptor['D_global'],'budget_interpretation':'single-copy lower bound at requested budget',
                 'resource':'joint access to the actual encoded state'})
    return rows


def exchange_process(t):
    """Two-step single-particle exchange comb with a qubit intervention slot.

    Message order is final B output, B-prime input, first B output.
    This reduced comparison gives Bob arbitrary qubit operations and arbitrary
    retained memory between those two slots.
    """
    exchange=np.array([[0,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,0]],dtype=complex)
    U=expm(-1j*t/2*exchange)
    bell=np.eye(2)
    W=[]
    for secret in (0,1):
        first=U[:,2*secret].reshape(2,2)
        # A, B-prime physical input, B-prime reference, earlier B output
        tagged=np.einsum('ab,cr->acrb',first,bell)
        later=(U@tagged.reshape(4,4)).reshape(2,8)
        W.append(later.T@later.conj())
    return W,U


def comb_bounds(t,checks):
    """Feasible primal policies and an explicit positive semidefinite dual bound."""
    (W0,W1),U=exchange_process(t)
    delta=W0-W1
    eigen,V=np.linalg.eigh(delta)
    absolute=(V*abs(eigen))@V.conj().T
    # For any tester normalization Xi with Tr_{B'} Xi = I, Z=|delta|
    # is a sufficient envelope if I_{B'} ⊗ D dominates Tr_final Z.
    reduction=np.trace(absolute.reshape(2,4,2,4),axis1=0,axis2=2)
    Pauli=np.asarray([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
    def slack(x):
        D0=np.einsum('k,kij->ij',x,Pauli)
        return float(np.linalg.eigvalsh(reduction-np.kron(np.eye(2),D0))[-1])
    result=minimize(slack,np.zeros(3),method='Powell',options={'maxiter':80,'xtol':1e-9,'ftol':1e-9})
    shift=slack(result.x)
    D=np.einsum('k,kij->ij',result.x,Pauli)+(shift+1e-12)*np.eye(2)
    merge(checks,comb_dual_feasible=max(0.,float(-np.linalg.eigvalsh(np.kron(np.eye(2),D)-reduction)[0])),
          comb_dual_signs=max(0.,float(-np.linalg.eigvalsh(absolute+delta)[0]),float(-np.linalg.eigvalsh(absolute-delta)[0])))
    phi=np.eye(2).ravel()
    link=np.kron(np.eye(2),phi[:,None])
    identity=.5+.5*float(norm_distance(link.conj().T@delta@link))
    direct=.5+.5*abs((U@U)[1,2])**2
    merge(checks,comb_identity_wiring=abs(identity-direct),comb_trace=max(abs(np.trace(W0)-2),abs(np.trace(W1)-2)))
    memory=.5+.25*float(norm_distance(delta))
    upper=min(1.,.5+.25*float(np.trace(D).real))
    lower=max(identity,memory)
    merge(checks,comb_bound_order=max(0.,lower-upper))
    return {'candidate':'reduced_two_slot_exchange','model':'comb_dual_and_explicit_testers','laboratory_Jt':t,
            'identity_tester_P':identity,'Bell_memory_tester_P':memory,'achievable_P_lower':lower,'strategy_P_upper':upper,
            'duplicates':1,'slot_times':[t/2,t],'memory':'arbitrary in the dual, one qubit flag plus retained Bob input in the Bell tester',
            'resource':'dimension-two messages B-out, B-in and final B, unrestricted local operations in this reduced toy'}


def readout_comparison(model, encoding, access, schedule, times, fixed_cond, checks):
    cfg=model.config
    algebra=model.regions[access]
    copies=schedule['copies']
    states,signal=trajectory(model,encoding,access,times,checks)
    factors=encoding.states(model.evolve(times))
    H,pairs=energy_readout(model,algebra)
    generator=compact_word(algebra,tuple(cfg.parts.n+i for i in cfg.parts.operators[model.names[2]].indices))
    theta=np.pi/8.
    V=np.cos(theta)*np.eye(algebra.dimension)-1j*np.sin(theta)*generator
    rotated=tuple(tuple(V@x@V.conj().T for x in bit) for bit in states)
    after=sum(norm_distance(x-y) for x,y in zip(*rotated))
    merge(checks,accessible_unitary_preserves_D=np.max(abs(after-signal['D'])))
    midpoint=len(times)//2
    observables={'energy_zero_rotation':(H,states,0.,None),'energy_fixed_rotation':(H,rotated,theta,None)}
    if pairs:
        mid=[sum(x[midpoint] for x in bit) for bit in states]
        means=np.asarray([[np.trace(x@p).real for p in pairs] for x in mid])
        mean_state=sum(mid)/2
        covariance=np.asarray([[np.trace(mean_state@p@q).real for p in pairs] for q in pairs])
        covariance-=(np.outer(means[0],means[0])+np.outer(means[1],means[1]))/2
        weights,_,_=covariance_solution(means[0]-means[1],covariance)
        observables['covariance_energy']=(sum(w*p for w,p in zip(weights,pairs)),states,0.,weights.tolist())
    work=[]
    for bit in factors:
        W=np.zeros(len(times))
        for block in bit:
            flat=block.transpose(1,0,2).reshape(block.shape[1],-1)
            next_ket=act(algebra,local_effect(algebra,V),flat)
            W+=(np.sum((flat.conj()*(cfg.H@flat)-next_ket.conj()*(cfg.H@next_ket)).real,axis=0)
                .reshape(len(times),-1).sum(axis=1))
        work.append(W)
    policies={}
    for name,(operator,preparation,angle,weights) in observables.items():
        levels,conditional_symbol,_=measured(preparation,observable_projection(operator))
        mean=conditional_symbol.mean(axis=1)
        subset=mean[0]>mean[1]+1e-14
        p=conditional_symbol[:,:,subset].sum(axis=2)
        rule,_=choose_rule(p,copies)
        thresholds=[]
        for budget in (1,10,100,1000,10000,100000):
            rule_here,_=choose_rule(p,budget)
            if conditionals(p,budget,rule_here).mean(axis=0).min()>=.95-1e-12:
                thresholds.append(budget)
        policies[name]=(conditionals(p,copies,rule),angle,len(levels),min(thresholds,default=None),weights,
                        np.flatnonzero(subset).tolist(),rule)
    policies['passive_fixed_effect']=(fixed_cond,0.,2,copies if fixed_cond.mean(axis=0).min()>=.95 else None,None,None,None)
    policies['passive_time_calibrated']=(None,0.,2,None,None,None,None)
    rows=[]
    for name,(success,angle,bins,minimum,weights,event,rule) in policies.items():
        for idx,t in enumerate(times):
            rows.append({'candidate':schedule['candidate'],'access':access,'method':name,'Jt':float(t),'copies':copies,
                         'P_guess':float(success[:,idx].mean()) if success is not None else
                                    float(independent_guess(signal['p0'][idx],signal['p1'][idx],copies)),
                         'bit0_success':float(success[0,idx]) if success is not None else None,
                         'bit1_success':float(success[1,idx]) if success is not None else None,
                         'angle':float(angle),'spectral_bins':bins,'first_tested_budget_95':minimum,
                         'covariance_weights':weights,'energy_event_bins':event,'energy_count_rule':rule,
                         'local_power_control':bool(angle),'W0':float(work[0][idx]) if angle else 0.,
                         'W1':float(work[1][idx]) if angle else 0.,
                         'post_preparation_Alice_messages':0})
    return rows
