"""Autonomous measurements and explicit early-access instrument families."""

from itertools import product

import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply

from experiments.experiment_003_fermionic_access import norm_distance
from experiments.experiment_004_dynamics import merge
from experiments.experiment_006_statistics import covariance_solution
from experiments.experiment_008_states import (
    act, compact_word, cq_observation, energy_readout, local_effect, measured, observable_projection, reduce, restrict_cross,
)
from experiments.experiment_008_windows import COPIES, independent_guess


def rotated(states,V):
    return tuple(tuple(V @ rho @ V.conj().T for rho in bit) for bit in states)


def decoder_columns(model, algebra, states, factors, signal, time_index, checks):
    """Every decoder is specified by the two public calibration hypotheses."""
    H,pairs=energy_readout(model,algebra)
    n=model.config.parts.n
    generator=compact_word(algebra,tuple(n+i for i in model.config.parts.operators[model.names[2]].indices))
    angle=np.pi/8
    V=np.cos(angle)*np.eye(algebra.dimension)-1j*np.sin(angle)*generator
    kicked=rotated(states,V)
    d_after=sum(norm_distance(a-b) for a,b in zip(*kicked))
    merge(checks, fixed_rotation_invariance=np.max(abs(d_after-signal['D'])),
          fixed_rotation_unitary=np.max(abs(V.conj().T@V-np.eye(algebra.dimension))))
    delta=sum(a[time_index]-b[time_index] for a,b in zip(*states))
    best_word,best_op=max(algebra.basis,key=lambda word:abs(np.trace(delta@word[1].toarray())))
    rd=observable_projection(H)
    operators={'energy':(rd,states),'energy_fixed_rotation':(rd,kicked),
               'fixed_even_word':(observable_projection(best_op.toarray()),states)}
    if pairs:
        calibration=[sum(state[time_index] for state in bit) for bit in states]
        mean=np.array([[np.trace(rho@p).real for p in pairs] for rho in calibration])
        second=np.array([[np.trace(sum(calibration)/2@p@q).real for p in pairs] for q in pairs])
        cov=second-(np.outer(mean[0],mean[0])+np.outer(mean[1],mean[1]))/2
        weights,_,_=covariance_solution(mean[0]-mean[1],cov)
        if np.max(abs(weights))<1e-14:
            weights=np.ones(len(pairs))
        operators['covariance_energy']=(observable_projection(sum(w*p for w,p in zip(weights,pairs))),states)
        # A public integer-weighted spectrum resolves the complete joint pair record.
        operators['joint_pair_signs']=(observable_projection(sum(2**i*p for i,p in enumerate(pairs))),states)
    energies,comparison,learned={},{},{}
    for name,(readout,source) in operators.items():
        levels,probabilities,d=measured(source,readout)
        merge(checks, measured_probability=np.max(abs(probabilities.sum(axis=-1)-1)),
              measured_distance_contractivity=max(0.,float(np.max(d-signal['D']))))
        if name.startswith('energy'):
            energies[name]=probabilities @ np.tile(levels,len(states[0]))
        comparison[name]=.5+.5*d
        # The classifier assigned to outcomes at the calibration time remains frozen.
        accepted=probabilities[0,time_index]>=probabilities[1,time_index]
        learned[name]=np.asarray(probabilities[0][:,accepted].sum(axis=1)-probabilities[1][:,accepted].sum(axis=1))*.5+.5
    pad_V=local_effect(algebra,V)
    W=[]
    for bit in factors:
        joined=np.concatenate(bit,axis=-1)
        columns=joined.transpose(1,0,2).reshape(joined.shape[1],-1)
        out=act(algebra,pad_V,columns)
        Hfull=model.config.H
        difference=np.sum((columns.conj()*(Hfull@columns)-out.conj()*(Hfull@out)).real,axis=0)
        W.append(difference.reshape(len(joined),-1).sum(axis=1))
    return comparison,learned,energies,np.asarray(W),best_word


def common_projector(algebra, first, second):
    diff=algebra.ensemble(first[None])[0]-algebra.ensemble(second[None])[0]
    e,V=np.linalg.eigh(diff)
    # Identical states have no preferred direction. Ignore eigensolver roundoff.
    pos=V[:,e>1e-13]
    return pos@pos.conj().T


def instrument(algebra,P,strength):
    I=np.eye(algebra.dimension)
    hi,lo=np.sqrt((1+strength)/2),np.sqrt((1-strength)/2)
    return [local_effect(algebra,hi*P+lo*(I-P)),local_effect(algebra,lo*P+hi*(I-P))]


def step(model,pair,time):
    sizes=[x.shape[1] for x in pair]
    return tuple(np.split(model.evolve(time,np.column_stack(pair))[0],[sizes[0]],axis=1))


def trace_of(factor):
    return float(np.vdot(factor,factor).real)


def branch_guess(algebra,pair):
    diff=algebra.ensemble(pair[0][None])[0]-algebra.ensemble(pair[1][None])[0]
    return float(norm_distance(diff))


def effect_probabilities(first,second):
    e,V=np.linalg.eigh(first-second)
    positive=V[:,e>1e-14]
    return np.asarray([np.trace(positive.conj().T @ rho @ positive).real for rho in (first,second)])


def probabilities(algebra,pair):
    return effect_probabilities(*(algebra.ensemble(x[None])[0] for x in pair))


def ancilla_probabilities(algebra,paths):
    matrices=[np.block([[restrict_cross(algebra,first[b],second[b]) for second in paths] for first in paths]) for b in (0,1)]
    return effect_probabilities(*matrices)


def attack_probabilities(model,algebra,encoding,t,method,checks):
    # For an announced preparation label each probe can depend on that public label.
    initial=encoding.states(model.basis)
    p=np.zeros(2)
    for group in zip(*initial):
        if method=='passive':
            p+=probabilities(algebra,step(model,group,t))
            continue
        if method=='early_fixed_local_pulse':
            early=step(model,group,t/2)
            n=model.config.parts.n
            op=compact_word(algebra,tuple(n+i for i in model.config.parts.operators[model.names[2]].indices))
            V=local_effect(algebra,expm(-1j*np.pi/4*op))
            p+=probabilities(algebra,step(model,tuple(act(algebra,V,x) for x in early),t/2))
            continue
        nprobes=2 if method in ('three_adaptive_projective','three_adaptive_weak') else 1
        strength=.25 if method in ('two_weak','three_adaptive_weak','coherent_memory') else 1.
        interval=t/(nprobes+1)
        paths=[group]
        for j in range(nprobes):
            children=[]
            for pair in paths:
                before=step(model,pair,interval)
                P=common_projector(algebra,*before)
                ops=instrument(algebra,P,strength)
                new=[tuple(act(algebra,K,x) for x in before) for K in ops]
                merge(checks, instrument_branch_probability=max(abs(sum(trace_of(child[b]) for child in new)-trace_of(before[b]))
                                                                 for b in (0,1)))
                children.extend(new)
            paths=children
        final=[step(model,pair,interval) for pair in paths]
        if method=='coherent_memory':
            memory=ancilla_probabilities(algebra,final)
            dephased=sum(probabilities(algebra,pair) for pair in final)
            # A public label can have different mass under the two hypotheses.
            # Compare positive-effect contributions within that label on both sides.
            merge(checks, memory_data_processing=max(0.,(dephased[0]-dephased[1])-(memory[0]-memory[1])))
            p+=memory
        elif method=='record_only':
            record=np.asarray([[trace_of(x) for x in pair] for pair in final])
            p+=record[record[:,0]>record[:,1]].sum(axis=0)
        else:
            p+=sum(probabilities(algebra,pair) for pair in final)
    merge(checks, attack_probability_range=max(0.,p.max()-1.,-p.min()))
    return np.clip(p,0,1)


def evaluate_attack(model,algebra,encoding,t,method,checks):
    return float(independent_guess(*attack_probabilities(model,algebra,encoding,t,method,checks),1))


def attack_table(tag,model,encodings,cases,checks):
    rows=[]
    methods=('passive','two_projective','two_weak','three_adaptive_projective','three_adaptive_weak',
             'coherent_memory','record_only','early_fixed_local_pulse')
    for name,access,cutoff in cases:
        encoding=encodings[name];algebra=model.regions[access]
        for method in methods:
            p=attack_probabilities(model,algebra,encoding,cutoff,method,checks)
            for copies in COPIES:
                rows.append({'config':tag,'encoding':name,'access':access,'early_cutoff_Jt':cutoff,'attack':method,
                             'P_guess':float(independent_guess(*p,copies)),'copies':copies,
                             'interpretation':'achievable across IID preparations for the specified local operations'})
    return rows


def controls(tag,model,encoding,checks):
    cfg=model.config
    initial=encoding.states(model.basis)
    no_int=(1+cfg.eta)*cfg.parts.left+(1-cfg.eta)*cfg.parts.right
    table=[]
    lengths=(0.,.01,.1,1.,10.,30.,100.)
    def advanced(H,t):
        return tuple(tuple(expm_multiply(-1j*t*H,x) for x in bit) for bit in initial)
    for t in lengths:
        dec=advanced(no_int,t)
        for name,algebra in model.regions.items():
            dec_D=sum(branch_guess(algebra,pair) for pair in zip(*dec))
            initial_D=sum(branch_guess(algebra,pair) for pair in zip(*initial))
            if name in ('I','II'):
                merge(checks, decoupled_right_invariance=abs(initial_D-dec_D))
            table.append({'config':tag,'encoding':encoding.name,'access':name,'model':'decoupled_after_preparation','scale':1.,
                          'laboratory_Jt':t,'effective_Jt':t,'P_guess':.5+.5*dec_D,
                          'assumption':'Only the post-preparation interaction is removed'})
    for t,scale in product((.01,.1,1.,3.),(1.,2.,10.)):
        fast=advanced(cfg.H*scale,t/scale)
        nominal=encoding.states(model.evolve(t)[0])
        merge(checks, accelerated_state_identity=max(float(np.linalg.norm(x-y)) for row1,row2 in zip(fast,nominal) for x,y in zip(row1,row2)))
        for name,algebra in model.regions.items():
            table.append({'config':tag,'encoding':encoding.name,'access':name,'model':'A_trusted' if scale==1 else 'C_full_H_control',
                          'scale':scale,'laboratory_Jt':t/scale,'effective_Jt':t,
                          'P_guess':.5+.5*sum(branch_guess(algebra,pair) for pair in zip(*fast)),
                          'assumption':'Physical encoded system available for uniform H rescaling' if scale!=1 else
                          'Prepared system evolves with the published fixed Hamiltonian'})
    return table
