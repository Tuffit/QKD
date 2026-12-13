"""Finite parity-preserving interventions and causal process bounds."""

from itertools import combinations

import numpy as np
from scipy.linalg import expm

from experiments.experiment_003_fermionic_access import norm_distance, repeated_guessing
from experiments.experiment_008_windows import independent_guess
from experiments.experiment_009_inference import positive_effect
from experiments.experiment_012_operators import adjoint
from experiments.experiment_015_operator_growth import mask
from experiments.experiment_016_circuits import word_action


def evolve(model, wave, time):
    V = model.vectors
    return V@(np.exp(-1j*time*model.energies)[:,None]*(adjoint(V)@wave))


def split(basis, word, wave):
    transformed = word_action(basis,word,wave)
    return tuple((wave+s*transformed)/2 for s in (1,-1))


def binary_summary(probabilities, copies):
    partitions = np.array([probabilities[:,(0,*choice)].sum(axis=1)
                           for k in range(probabilities.shape[1])
                           for choice in combinations(range(1,probabilities.shape[1]),k)])
    a,b = np.clip(partitions,0.,1.).T
    return (.5+.25*float(np.abs(probabilities[0]-probabilities[1]).sum()),
            float(np.max(independent_guess(a,b,copies))))


def branch_disturbance(reference, branches):
    return float(max(0.,1.-np.sum(abs(adjoint(reference)@branches)**2)/reference.shape[1]))


def readout(algebra, branches, copies):
    """Distinguish the classical history and final quantum snapshot together."""
    pairs = [[algebra.ensemble(ket[None])[0] for ket in bit] for bit in branches]
    probabilities = np.empty((2,2*len(pairs[0])))
    for i,(a,b) in enumerate(zip(*pairs)):
        E = positive_effect(a-b)
        for h,rho in enumerate((a,b)):
            p = np.trace(E@rho).real
            probabilities[h,2*i:2*i+2] = (p,np.trace(rho).real-p)
    return binary_summary(np.clip(probabilities,0.,1.),copies)


def coherent_reduction(algebra, wave):
    a = algebra.padded
    ket = (wave[a.indices]*a.signs[:,None]).reshape(a.dimension,a.environment,2)
    ket = ket.transpose(0,2,1).reshape(2*a.dimension,a.environment)
    density = ket@adjoint(ket)
    return density*np.repeat(np.repeat(a.even_mask,2,axis=0),2,axis=1)


def active_families(model, basis, initial, time, copies):
    alg = model.regions['I']
    i,j,k,l = alg.indices
    a,b,c = (mask(pair) for pair in ((i,j),(j,k),(k,l)))
    passive = evolve(model,initial,time)
    half = evolve(model,initial,time/2)
    single = [evolve(model,x,time/2) for x in split(basis,a,half)]
    first = split(basis,a,evolve(model,initial,time/3))
    multiple = [evolve(model,y,time/3) for x,w in zip(first,(b,c))
                for y in split(basis,w,evolve(model,x,time/3))]
    rows = []
    def add(name, branches, interventions, memory, physical, bound_strength):
        by_bit = [tuple(x[:,h:h+1] for x in branches) for h in (0,1)]
        one,budget = readout(alg,by_bit,copies)
        disturbance = np.mean([branch_disturbance(passive[:,h:h+1],np.column_stack(by_bit[h]))
                               for h in (0,1)])
        rows.append(dict(strategy=name,one_copy=one,budget_success=budget,disturbance=disturbance,
                         interventions=interventions,coherent_memory_qubits=memory,
                         ideal_snapshot_clock=time,elapsed_with_hardware=physical,
                         assumed_control_strength=bound_strength))
    add('passive', [passive],0,0,time,0.)
    add('single projective', single,1,0,time+.02,None)
    add('adaptive projective', multiple,2,0,time+.04,None)
    joint = [np.column_stack([x[:,h] for x in single]) for h in (0,1)]
    rho = [coherent_reduction(alg,x) for x in joint]
    E = positive_effect(rho[0]-rho[1])
    probs = [np.trace(E@x).real for x in rho]
    rows.append(dict(strategy='coherent parity probe',one_copy=.5+.5*float(norm_distance(rho[0]-rho[1])),
                     budget_success=repeated_guessing(*probs,copies),
                     disturbance=float(np.mean([branch_disturbance(passive[:,h:h+1],x)
                                       for h,x in enumerate(joint)])),interventions=1,
                     coherent_memory_qubits=1,ideal_snapshot_clock=time,
                     elapsed_with_hardware=time+.02+np.pi/20,assumed_control_strength=10.))
    for strength in (.1,1.):
        control = basis.word((j,k))
        U = expm(-1j*time*(model.config.H.toarray()+strength*control))
        add(f'bounded local {strength:g} J',[U@initial],1,0,time,strength)
    return rows


def boundary_bound(model, basis, t, copies, initial_D):
    region = mask(model.regions['I'].indices)
    a = basis.coefficients(model.config.H.toarray())
    crossing = ((basis.words&region)!=0)&((basis.words&region)!=basis.words)
    norm_upper = float(np.sum(abs(a[crossing])))
    return .5+.5*min(1.,copies*(initial_D+2*t*norm_upper)),norm_upper


def one_turn_process(U, initial):
    """Process in (final output, returned system, initial output) order."""
    d = len(U)//2
    data = np.einsum('cibe,ea->cbai',U.reshape(2,d,2,d),initial.reshape(2,d).T)
    factors = data.reshape(8,d)
    return factors@adjoint(factors)


def process_bound(U, initial):
    """One intervention, arbitrary quantum memory, single-copy unrestricted tester.

    The toy interface relaxes parity. Dual eigenvalue corrections give a
    feasible upper witness even when the solver stops at finite tolerance.
    """
    import cvxpy as cp

    a,b = [one_turn_process(U,initial[:,h]) for h in (0,1)]
    delta = a-b
    decision = cp.Variable((8,8),hermitian=True)
    normalization = cp.Variable((4,4),hermitian=True)
    total = cp.kron(np.eye(2),normalization)
    primal = cp.Problem(cp.Maximize(cp.real(cp.trace(delta@decision))),
                        [decision >> 0,total-decision >> 0,
                         normalization[:2,:2]+normalization[2:,2:]==np.eye(2)])
    Z = cp.Variable((8,8),hermitian=True)
    Y = cp.Variable((2,2),hermitian=True)
    dual = cp.Problem(cp.Minimize(cp.real(cp.trace(Y))),
                      [Z >> 0,Z-delta >> 0,
                       cp.kron(np.eye(2),Y)-Z[:4,:4]-Z[4:,4:] >> 0])
    primal.solve(solver='CLARABEL')
    dual.solve(solver='CLARABEL')
    z,y = Z.value,Y.value
    z_shift = max(0.,-np.linalg.eigvalsh(z)[0],-np.linalg.eigvalsh(z-delta)[0])+1e-10
    slack = np.kron(np.eye(2),y)-z[:4,:4]-z[4:,4:]-2*z_shift*np.eye(4)
    y_shift = max(0.,-np.linalg.eigvalsh(slack)[0])+1e-10
    upper = min(1.,.5+.5*(np.trace(y).real+2*y_shift))
    identity = np.eye(2).ravel()
    tester = np.kron(np.eye(2),np.outer(identity,identity))
    normalization_error = max(abs(np.trace(tester@q).real-1.) for q in (a,b))
    return .5+.5*float(primal.value),float(upper),float(y_shift+z_shift),float(normalization_error)
