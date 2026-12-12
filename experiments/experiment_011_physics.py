"""Escrow states, access, and fixed autonomous measurements."""

from dataclasses import dataclass, replace

import numpy as np

from experiments.experiment_003_fermionic_access import norm_distance
from experiments.experiment_004_dynamics import merge
from experiments.experiment_008_states import bures_contribution, compact_word, energy_readout, observable_projection
from experiments.experiment_008_windows import amplification, intervals
from experiments.experiment_009_inference import quality
from experiments.experiment_009_physics import controlled_model, matched_hamiltonians, pack
from experiments.experiment_010_hybrid_escrow import (
    DEMO, branch_matrices, force_digest, mask_metrics, outcome_effect, pad_metrics, pad_model,
    parity_signal, qet_model, time_grid,
)
from experiments.experiment_011_verification import majority


M=1000
ENERGY='energy_support'
PAD_REGION='I'
FORCE_REFERENCE=4.475
LOCK_REFERENCE=.575


@dataclass(frozen=True)
class Record:
    message: int
    qet: np.ndarray
    pad: np.ndarray | None = None
    tag: int = 0

    @property
    def matrix(self):
        return self.qet if self.pad is None else np.kron(self.qet,self.pad)


def reduced(algebra,state):
    return algebra.ensemble(state[None])[0]


def change_hamiltonian(model,kind):
    if kind=='SYK':
        return model
    label={'quadratic':'quadratic_Majorana','decoupled':'decoupled_SYK'}[kind]
    H=next(H for name,H,_ in matched_hamiltonians(model,'I') if name==label)
    return controlled_model(model,H)


class PhysicalModel:
    def __init__(self,kind,checks):
        q,enc,P,B,theta,config=qet_model(DEMO)
        a,aenc,aP,_,_,aconfig=qet_model(DEMO,'b01')
        (pad,penc,pdesc),ref=pad_model(7)
        self.q0=q
        self.q=change_hamiltonian(q,kind); self.enc=enc
        self.p=change_hamiltonian(pad,kind); self.penc=penc
        self.pad_ground=pad.config.ground
        self.A=change_hamiltonian(a,kind); self.A0=a
        self.qalg=self.q.regions[ENERGY]; self.palg=self.p.regions[PAD_REGION]
        self.P=P;self.aP=aP;self.B=B;self.theta=theta
        self.qdesc=config;self.adesc=aconfig;self.pdesc=pdesc;self.pad_reference=ref
        self.kind=kind;self.checks=checks
        flip=a.config.parts.operators['b02'].matrix
        self.flip=flip
        target=aP[0]-aP[1]
        merge(checks,instrument_local_anticommutator=np.max(abs((flip@target+target@flip).data),initial=0.))
        inputs=(a.config.ground[:,None],flip@a.config.ground[:,None])
        self.alice_inputs=inputs
        self.inst=[tuple(p@ket for p in aP) for ket in inputs]
        self.times=time_grid()
        self.qsig,self.qpair=mask_metrics(self.qalg,self.q.evolve(self.times),q.config.ground,checks)
        self.psig,self.ppair=pad_metrics(self.p,penc,self.times,checks)
        self.parity=parity_signal(self.qsig,self.psig)
        self.hb,pairs=energy_readout(q,self.qalg)
        self.energy_meter=observable_projection(self.hb)
        self.features=tuple(pairs)+(self.hb,)
        self.local_bob=compact_word(self.qalg,tuple(q.config.parts.n+i for i in q.config.parts.operators[q.names[2]].indices))
        self.initial_a=[np.column_stack(branches) for branches in self.inst]
        amplitudes=[self.A.evolve(self.times,ket) for ket in self.initial_a]
        self.Astates=[self.qalg.ensemble(x) for x in amplitudes]
        # No projective outcome is public on the forced branch.
        dist=np.clip(norm_distance(self.Astates[0]-self.Astates[1]),0.,1.)
        gap=np.clip(bures_contribution(*self.Astates,checks),0.,1.)
        merge(checks,conditioned_instrument_hiding_at_origin=dist[0])
        dist[0]=gap[0]=0.
        self.asig={'D':dist,'F':(1-gap)**2,'fidelity_root_gap':gap,'p0':.5+.5*dist,'p1':.5-.5*dist}

    def pad_factor(self,a,t):
        return self.penc.states(self.p.evolve(t)[0])[a][0]

    def pad_density(self,a,t):
        return reduced(self.palg,self.pad_factor(a,t))

    def q_factors(self,t):
        wave=self.q.evolve(t)[0]
        return [wave[:,m:m+1] for m in (0,1)]

    def honest(self,candidate,pad,t,tag=None):
        if candidate=='A':
            wave=self.A.evolve(t,self.initial_a[pad])[0]
            return [Record(m,reduced(self.qalg,wave[:,m:m+1])) for m in (0,1)]
        label=pad if candidate=='B' and tag is None else (tag or 0)
        return [Record(m,reduced(self.qalg,x),self.pad_density(pad^m,t),label)
                for m,x in enumerate(self.q_factors(t))]

    def announced(self,candidate,physical,claim,t,kind):
        if kind in ('genuine','fake_zero','fake_one','fake_adaptive','abort_half'):
            real=self.honest(candidate,physical,t)
            if kind=='genuine':
                return real
            if kind=='abort_half':
                return [row for row in real if row.message==claim]
            label={'fake_zero':0,'fake_one':1,'fake_adaptive':claim}[kind]
            return [replace(row,message=label) for row in real]
        if candidate=='A':
            ground=self.A.evolve(t,self.A0.config.ground[:,None])[0]
            split=self.aP
            if kind.startswith('coherent'):
                hold=self.A.evolve(t,self.initial_a[physical])[0]
                parts=[split[0]@hold[:,:1]+split[1]@hold[:,1:],
                       split[1]@hold[:,:1]+split[0]@hold[:,1:]]
            else:
                parts=[ground]
            if kind=='late_encode' and claim:
                parts=[self.flip@x for x in parts]
            if kind=='coherent_choose' and (claim^physical):
                parts=[self.flip@x for x in parts]
            matrices=[reduced(self.qalg,np.column_stack([P@x for x in parts])) for P in split]
            if kind in ('late_encode','coherent_choose'):
                return [Record(m,matrices[m]) for m in (0,1)]
            if kind.endswith('postselect'):
                return [Record(claim,matrices[claim])]
            return [Record(claim,x) for x in matrices]
        initial=self.q0.config.ground[:,None]
        if kind.startswith('coherent'):
            a,b=self.q_factors(t)
            parts=[self.P[0]@a+self.P[1]@b,self.P[1]@a+self.P[0]@b]
        else:
            parts=[self.q.evolve(t,initial)[0]]
        if kind=='purify_steer':
            # Alice measures a retained pad flag in X and selects the announced
            # parity. This starts with one coherent preparation for both claims.
            x,y=(self.pad_factor(k,t) for k in (0,1))
            sign=(-1)**claim
            return [Record(m,reduced(self.qalg,z),reduced(self.palg,(x+sign*y)/2),physical if candidate=='B' else 0)
                    for m,z in enumerate(self.q_factors(t))]
        branches=[np.column_stack([P@x for x in parts]) for P in self.P]
        idx=(claim,) if kind.endswith('postselect') else (0,1)
        return [Record(claim,reduced(self.qalg,branches[m]),self.pad_density(0,t),physical if candidate=='B' else 0) for m in idx]

    def forced_decoder(self,candidate):
        signal=self.asig if candidate=='A' else self.parity
        late=amplification(signal,M)['independent_P_guess']
        found=[(i,j) for i,j in intervals(late>=.95) if self.times[j]-self.times[i]>=.5-1e-12]
        anchor=found[0][0] if found else int(late.argmax())
        if not found and late.max()<=.50000001:
            anchor=int(np.flatnonzero(self.times==FORCE_REFERENCE)[0])
        if candidate=='A':
            effect=outcome_effect(self.Astates[0][anchor],self.Astates[1][anchor])
            qo=tuple(np.einsum('tij,ji->t',rho,effect).real for rho in self.Astates)
            correct=.5*(qo[0]+1-qo[1])
            effects=(effect,None)
        else:
            effects=(outcome_effect(self.qpair[0][anchor],self.qpair[1][anchor]),
                     outcome_effect(self.ppair[0][anchor],self.ppair[1][anchor]))
            from experiments.experiment_010_hybrid_escrow import correct_from_effect
            q=correct_from_effect(self.qpair,effects[0])
            p=correct_from_effect(self.ppair,effects[1])
            correct=.5+.5*(2*q-1)*(2*p-1)
        final=np.asarray(majority(correct,M))
        bounds=amplification(signal,M)['snapshot_P_guess_upper']
        fit=quality(self.times,bounds,final,.01,.05,.5,0.)
        chosen=int(np.flatnonzero(self.times==fit['T_unlock'])[0]) if fit['feasible'] else int(final.argmax())
        if final.max()<=.50000001:
            chosen=anchor
        if candidate=='A':
            shared=int(np.flatnonzero(self.times==FORCE_REFERENCE)[0])
            if final[shared]>=.95:
                chosen=shared
        if candidate=='B':
            fit=quality(self.times,np.ones_like(bounds),final,.01,.05,.5,0.)
        return effects,float(self.times[chosen]),float(self.times[anchor]),fit,final,bounds


def force_probability(records,effects):
    """Unconditional bit-zero outcome on the physical input, before d correction."""
    E,F=effects
    total=0.
    for row in records:
        q0=np.trace(E@row.qet).real
        if F is None:
            total+=q0
        else:
            q1=np.trace(row.qet).real-q0
            p0=np.trace(F@row.pad).real
            p1=np.trace(row.pad).real-p0
            total+=q0*p0+q1*p1
    return float(np.clip(total,0.,1.))


def untwirl(zero,one):
    """Logical zero probability, averaging the public swap bits."""
    return .5*(zero+1-one)
