"""Matched Hamiltonians, decoder policies and physical diagnostics for 015B."""

from dataclasses import dataclass

import numpy as np

from experiments.experiment_003_fermionic_access import even_monomial, norm_distance
from experiments.experiment_008_windows import amplification
from experiments.experiment_009_inference import calibrate_decoders, conditionals, effect_probs, quality
from experiments.experiment_009_physics import controlled_model, matched_hamiltonians, trajectory
from experiments.experiment_009_robust_temporal_release import fitting_windows
from experiments.experiment_012_operators import adjoint
from experiments.experiment_015_operator_growth import CliffordBasis, mask


EPSILON=.01
DELTA=.05
DWELL=.5
PILOT=.575
SCHEMES=('native','fixed_link_rms')


def centered_rms(H):
    M=H.toarray() if hasattr(H,'toarray') else np.asarray(H)
    n=len(M)
    return float(np.linalg.norm(M-np.trace(M)*np.eye(n)/n)/np.sqrt(n))


@dataclass(frozen=True)
class Components:
    link: object
    quadratic: object
    quartic: object

    @classmethod
    def from_model(cls,model):
        models={name:H for name,H,_ in matched_hamiltonians(model,'I')}
        link=model.config.mu*model.config.parts.interaction
        return cls(link,models['quadratic_Majorana']-link,models['decoupled_SYK'])

    def mix(self,g,scheme):
        intra=(1.-g)*self.quadratic+g*self.quartic
        scale=centered_rms(self.quartic)/centered_rms(intra) if scheme=='fixed_link_rms' else 1.
        return self.link+scale*intra,scale


@dataclass(frozen=True)
class Policy:
    effects: tuple
    rule: tuple
    enabled_from: float
    schedule: dict


def measures(times,early,late):
    return quality(times,early,late,EPSILON,DELTA,DWELL,0.)


def frozen_curve(times,states,copies,policy):
    late=conditionals(effect_probs(states,policy.effects),copies,policy.rule).mean(axis=0)
    return np.where(times>=policy.enabled_from-1e-12,late,0.)


def fit_policy(times,states,early,calibrated,copies,full_archive=False):
    """Finite calibration with the archive or reduced sweep search."""
    candidates=[]
    limit,offsets=(5,(0.,.1,.3)) if full_archive else (2,(0.,.125))
    for ix in fitting_windows(times,early,calibrated,duration=DWELL,limit=limit,offsets=offsets):
        E,rule=calibrate_decoders(states,copies,ix)['fixed_interval']
        policy=Policy(E,rule,float(times[ix[0]]),{})
        accuracy=frozen_curve(times,states,copies,policy)
        stats=measures(times,early,accuracy)
        candidates.append((stats,Policy(E,rule,policy.enabled_from,stats),accuracy))
    if candidates:
        return max(candidates,key=lambda item:(item[0]['R_lock'] or -1,item[0]['peak_late']))
    chance=np.full(len(times),.5)
    return measures(times,early,chance),None,chance


def evaluate(model,enc,times,copies,checks,full_archive=False):
    states,signal=trajectory(model,enc,'I',times,checks)
    amp=amplification(signal,copies)
    early,adaptive=amp['snapshot_P_guess_upper'],amp['independent_P_guess']
    optimal_stats=measures(times,early,adaptive)
    fixed_stats,policy,fixed=fit_policy(times,states,early,adaptive,copies,full_archive)
    return states,signal,amp,optimal_stats,fixed_stats,policy,fixed


class Probe:
    """Infinite-temperature word weights and state-dependent Bob diagnostics."""

    def __init__(self,base,enc,descriptor,checks):
        self.basis=CliffordBasis(base.majoranas)
        self.indices=base.regions['I'].indices
        b=mask(self.indices)
        words=self.basis.words
        self.touch=(words&b)!=0
        self.inside=((words&b)==words)&(words!=0)
        self.full_right=(words&mask(range(base.config.parts.n,self.basis.n)))!=0
        ops=list(dict.fromkeys(descriptor['words']))
        self.encoders=[(name,base.config.parts.operators[name].matrix,len(base.config.parts.operators[name].indices)) for name in ops]
        self.observables=[even_monomial(base.majoranas,word) for word,_ in base.regions['I'].basis]
        self.compact=[value.toarray() for _,value in base.regions['I'].basis]
        self.env=base.regions['I'].padded.environment
        initial=enc.states(base.basis)
        first,second=(sum(x@adjoint(x) for x in bit) for bit in initial)
        self.global_hs2=float(np.vdot(first-second,first-second).real)
        self.checks=checks

    def operator_rows(self,model,t):
        V=model.vectors
        phase=np.exp(-1j*t*model.energies)
        rows=[]
        for name,O,k in self.encoders:
            A=adjoint(V)@(O@V)
            coeff=self.basis.coefficients(V@(phase[:,None]*A*phase[None,:].conj())@adjoint(V))
            w=abs(coeff)**2
            self.checks['operator_parseval']=max(self.checks.get('operator_parseval',0.),abs(float(w.sum())-1.))
            self.checks['inside_subset_of_touch']=max(self.checks.get('inside_subset_of_touch',0.),
                                                    max(0.,float(w[self.inside].sum()-w[self.touch].sum())))
            rows.append({'operator':name,'original_degree':k,'mean_degree':float(w@self.basis.degree),
                         'outside_original_degree':float(w[self.basis.degree!=k].sum()),
                         'weight_touching_Bob':float(w[self.touch].sum()),
                         'weight_inside_Bob':float(w[self.inside].sum()),
                         'weight_touching_full_right':float(w[self.full_right].sum())})
        return rows

    def spectral_budget(self,model,enc):
        """Sum of vector norms of frequency-resolved accessible moments."""
        V=model.vectors
        first,second=enc.states(model.coefficients)
        delta=sum(x@adjoint(x)-y@adjoint(y) for x,y in zip(first,second))
        omega=model.energies[:,None]-model.energies
        frequencies,inv=np.unique(np.round(omega.ravel(),10),return_inverse=True)
        phase=np.exp(-1j*frequencies*PILOT)
        power=np.zeros(int(inv.max())+1)
        rebuilt=[]
        for O in self.observables:
            amplitudes=(delta*(adjoint(V)@(O@V)).T).ravel()
            re=np.bincount(inv,weights=amplitudes.real,minlength=len(power))
            im=np.bincount(inv,weights=amplitudes.imag,minlength=len(power))
            power+=re**2+im**2
            rebuilt.append((re+1j*im)@phase)
        return float(np.sqrt(power).sum()),np.array(rebuilt)

    def state_row(self,states,i,spectral_budget,E):
        x,y=(s[0][i] for s in states)
        dx=x-y
        D=float(norm_distance(dx))
        weight=float(np.vdot(dx,dx).real/(self.env*self.global_hs2))
        moments=float(np.linalg.norm([np.trace(O@dx) for O in self.compact]))
        self.checks['moment_parseval']=max(self.checks.get('moment_parseval',0.),
            abs(moments**2-np.vdot(dx,dx).real*len(x)))
        alignment=float(np.trace(E[0]@dx).real/D) if E is not None and D>1e-14 else None
        return {'pad_trace_distance':D,'accessible_state_weight':weight,
                'spectral_budget':spectral_budget,'spectral_coherence':moments/spectral_budget if spectral_budget else 0.,
                'decoder_alignment':alignment}


def exact_two_copy(states,i):
    a,b=(s[0][i] for s in states)
    return .5+.5*float(norm_distance(np.kron(a,a)-np.kron(b,b)))
