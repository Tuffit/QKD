"""Experiment 011: bind the voluntarily declared pad to the physical escrow."""

import argparse
from collections import defaultdict
from dataclasses import replace
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_003_fermionic_access import norm_distance
from experiments.experiment_004_dynamics import merge
from experiments.experiment_006_statistics import covariance_solution
from experiments.experiment_007_protocol import TOL
from experiments.experiment_008_decoders import attack_probabilities
from experiments.experiment_008_states import observable_projection, restrict_cross
from experiments.experiment_008_windows import independent_guess
from experiments.experiment_009_physics import certified_prefix, pack, short_time
from experiments.experiment_010_hybrid_escrow import (
    delayed_choice, early_attacks, force_digest, likelihood_effect, outcome_effect, voluntary,
)
from experiments.experiment_011_physics import (
    ENERGY, FORCE_REFERENCE, LOCK_REFERENCE, M, PhysicalModel, Record, force_probability, reduced, untwirl,
)
from experiments.experiment_011_verification import (
    ALPHA, accepted_trial, classical_minimax, consistency, cq_distance, majority, pedersen_commit,
    pedersen_verify, probability, quantum_np,
)


CANDIDATES=('A','B','C','D')
CLOCKS=(0.,.575,4.)
POLICIES=('honest_pad_substitution','fabricate_zero','fabricate_one','fabricate_on_demand',
          'delayed_measurement','delayed_selective_abort','coherent_remeasure','coherent_postselect',
          'late_encode','coherent_choose','retained_purification_steer','uncorrelated_registers',
          'post_commit_pad_flip','invalid_preparation')
FILES=('reproduction','protocols','verification','records','adversarial','hiding','active','bounds',
       'trusted_external','reduced_optimization')


def display_secret(mask,pad):
    return mask^pad


def pq(block,effect):
    return float(np.trace(block@effect).real)


def quantum_blocks(records,qdim,pdim,tagged):
    dimension=qdim*(pdim or 1)
    result=[np.zeros((dimension,dimension),complex) for _ in range(4 if tagged else 2)]
    for r in records:
        result[r.message*(2 if tagged else 1)+(r.tag if tagged else 0)]+=r.matrix
    return result


def energy_probs(state,projection):
    _,V,groups=projection
    return np.clip(np.diag(V.conj().T@state@V).real@groups,0.,1.)


class Meter:
    def __init__(self,model,t,tagged,options,claim):
        self.model=model
        self.tagged=tagged
        self.energy=model.energy_meter
        self.qdim=model.qalg.dimension
        self.pdim=model.palg.dimension if options[0][0].pad is not None else 0
        self.t=t
        self.claim=claim
        rho,sigma=[sum(r.qet for r in group) for group in options]
        W=model.features
        midpoint=(rho+sigma)/2
        mean=np.asarray([[pq(d,e) for e in W] for d in (rho,sigma)])
        C=np.asarray([[pq(midpoint,(a@b+b@a)/2) for a in W] for b in W])
        C-=(np.outer(mean[0],mean[0])+np.outer(mean[1],mean[1]))/2
        weights,_,_=covariance_solution(mean[0]-mean[1],C)
        if not np.any(abs(weights)>1e-14):
            weights=np.zeros(len(W));weights[-1]=1.
        self.weights=weights.tolist()
        self.covariance=observable_projection(sum(w*e for w,e in zip(weights,W)))
        self.pad_effect=outcome_effect(model.pad_density(0,t),model.pad_density(1,t)) if self.pdim else None

    def rotated(self,row,theta):
        n=self.qdim
        V=np.cos(theta)*np.eye(n)-1j*(-1)**row.message*np.sin(theta)*self.model.local_bob
        return V@row.qet@V.conj().T

    def classical(self,records,method):
        if method in ('messages','tag'):
            x=np.zeros(4 if method=='tag' else 2)
            for row in records:
                idx=2*row.message+row.tag if method=='tag' else row.message
                x[idx]+=np.trace(row.matrix).real
            return x
        if method=='joint' and self.pdim:
            x=np.zeros((2,2))
            split=self.energy[0]>=np.median(self.energy[0])
            for row in records:
                q=energy_probs(self.rotated(row,self.model.theta),self.energy)
                pad=pq(row.pad,self.pad_effect)
                other=float(np.trace(row.pad).real)-pad
                match=q[split].sum()*pad+q[~split].sum()*other
                x[row.message]+=(match,q.sum()*(pad+other)-match)
            return np.maximum(x.ravel(),0.)
        angles={'zero':0.,'qet':self.model.theta,'pulse':np.pi/8,'covariance':0.}
        projection=self.covariance if method=='covariance' else self.energy
        x=np.zeros((2,len(projection[0])))
        for row in records:
            mass=np.trace(row.pad).real if row.pad is not None else 1.
            x[row.message]+=mass*energy_probs(self.rotated(row,angles[method]),projection)
        return x.ravel()

    def quantum(self,records):
        return quantum_blocks(records,self.qdim,self.pdim,self.tagged)


def force_records(mdl,candidate,r,time,policy):
    if policy in ('honest_pad_substitution','fabricate_zero','fabricate_one','fabricate_on_demand','uncorrelated_registers'):
        return mdl.honest(candidate,r,time)
    if candidate=='A':
        if policy=='post_commit_pad_flip':
            if time<.1:
                return mdl.honest(candidate,r,time)
            ket=mdl.A.evolve(.1,mdl.initial_a[r])[0]
            rotated=mdl.A0.config.parts.operators['b02'].matrix@ket
            wave=mdl.A.evolve(time-.1,rotated)[0]
            return [Record(m,reduced(mdl.qalg,wave[:,m:m+1])) for m in (0,1)]
        if policy.startswith('coherent'):
            return mdl.honest(candidate,r,time)
        ground=mdl.A.evolve(time,mdl.A0.config.ground[:,None])[0]
        return [Record(0,reduced(mdl.qalg,ground))]
    if policy=='post_commit_pad_flip':
        if time<.1:
            return mdl.honest(candidate,r,time)
        names=mdl.pdesc['words']
        ops=mdl.p.config.parts.operators
        changed=[]
        for m,x in enumerate(mdl.q_factors(time)):
            a=r^m
            ket=mdl.pad_factor(a,.1)
            flipped=ops[names[1-a]].matrix@(ops[names[a]].matrix@ket)
            end=mdl.p.evolve(time-.1,flipped)[0]
            changed.append(Record(m,reduced(mdl.qalg,x),reduced(mdl.palg,end),r if candidate=='B' else 0))
        return changed
    if policy=='late_encode':
        rho=reduced(mdl.palg,mdl.p.evolve(time,mdl.pad_ground[:,None])[0])
        return [Record(m,reduced(mdl.qalg,x),rho,r if candidate=='B' else 0) for m,x in enumerate(mdl.q_factors(time))]
    pad=sum(mdl.pad_density(i,time)/2 for i in (0,1)) if policy in ('retained_purification_steer','invalid_preparation') else mdl.pad_density(0,time)
    if policy.startswith('coherent') or policy=='retained_purification_steer':
        return [Record(m,reduced(mdl.qalg,x),pad) for m,x in enumerate(mdl.q_factors(time))]
    ground=mdl.q.evolve(time,mdl.q0.config.ground[:,None])[0]
    return [Record(0,reduced(mdl.qalg,ground),pad)]


def opening(mdl,candidate,physical,claim,t,policy):
    if policy=='uncorrelated_registers':
        return mdl.honest(candidate,physical,t,tag=physical^1)
    if policy=='post_commit_pad_flip':
        return force_records(mdl,candidate,physical,t,policy)
    if policy=='invalid_preparation':
        delayed=mdl.announced(candidate,physical,claim,t,'delayed')
        if candidate=='A':
            return delayed
        state=sum(mdl.pad_density(a,t)/2 for a in (0,1))
        return [replace(r,pad=state) for r in delayed]
    if policy=='honest_pad_substitution':
        return mdl.honest(candidate,physical,t)
    if policy=='late_encode' and candidate!='A':
        ops=mdl.p.config.parts.operators
        g=mdl.p.evolve(t,mdl.pad_ground[:,None])[0]
        return [Record(m,reduced(mdl.qalg,x),reduced(mdl.palg,ops[mdl.pdesc['words'][claim^m]].matrix@g),
                       physical if candidate=='B' else 0) for m,x in enumerate(mdl.q_factors(t))]
    names={'fabricate_zero':'fake_zero','fabricate_one':'fake_one','fabricate_on_demand':'fake_adaptive',
           'delayed_measurement':'delayed','delayed_selective_abort':'delayed_postselect',
           'coherent_remeasure':'coherent','coherent_postselect':'coherent_postselect',
           'retained_purification_steer':'purify_steer','late_encode':'late_encode','coherent_choose':'coherent_choose'}
    return mdl.announced(candidate,physical,claim,t,names[policy])


def alternatives(mdl,candidate,r,t):
    # Calibration alternatives are anchored to r and shared independently of the winner.
    return {'switched_pad':mdl.honest(candidate,1-r,t),
            'fabricated_outcome':opening(mdl,candidate,1-r,r,t,'fabricate_on_demand'),
            'delayed_measurement':opening(mdl,candidate,1-r,r,t,'delayed_measurement'),
            'prepared_only_at_opening':opening(mdl,candidate,1-r,r,t,'late_encode'),
            'inconsistent_registers':opening(mdl,candidate,1-r,r,t,'uncorrelated_registers'),
            'selective_abort':opening(mdl,candidate,1-r,r,t,'delayed_selective_abort')}


def fit_verifiers(mdl,candidate,r,t,data):
    h=mdl.honest(candidate,r,t)
    attacks=alternatives(mdl,candidate,r,t)
    meter=Meter(mdl,t,candidate=='B',(h,attacks['switched_pad']),r)
    sets=['messages','zero','qet','pulse','covariance']
    if candidate!='A':
        sets.append('joint')
    if candidate=='B':
        sets.append('tag')
    models={}
    for name in sets:
        ph=meter.classical(h,name)
        alt={key:meter.classical(rho,name) for key,rho in attacks.items()}
        w=likelihood_effect(ph,alt['switched_pad'])
        robust,value=classical_minimax(ph,list(alt.values()))
        for flavor,eff,bound in (('pairwise',w,float(w@alt['switched_pad'])),('family',robust,value)):
            signal=float(eff@ph)
            for key,p in alt.items():
                row={'dynamics':mdl.kind,'candidate':candidate,'clock':t,'claim':r,'verifier':name,'fit':flavor,
                     'hypothesis':key,'honest_accept':signal,'false_accept':float(eff@p),
                     'minimax_or_pairwise_optimum':bound,'classical_TV_including_abort':
                         float(.5*(np.abs(ph-p).sum()+abs(ph.sum()-p.sum()))),
                     'bins':len(ph),'covariance_weights':meter.weights if name=='covariance' else None}
                data['verification'].append(row)
                if flavor=='pairwise':
                    data['records'].append({**row,'honest_pmf':ph.tolist(),'attack_pmf':p.tolist(),
                                            'aborted_mass':max(0.,1.-p.sum())})
            models[name,flavor]=(meter,eff,signal)
    hq=meter.quantum(h)
    aq={key:meter.quantum(rows) for key,rows in attacks.items()}
    # Pairwise optima lower-bound the family minimax value. Feasible effects
    # trained against each alternative and their mean upper-bound that value.
    tests={name:quantum_np(hq,other) for name,other in aq.items()}
    mean=[sum(rows[i] for rows in aq.values())/len(aq) for i in range(len(hq))]
    tests['uniform_mixture']=quantum_np(hq,mean)
    def worst(test):
        return max(probability(test,x) for x in aq.values())
    for flavor,(effect,lower) in (('pairwise',tests['switched_pad']),('family',min(tests.values(),key=lambda x:worst(x[0])))):
        ph=probability(effect,hq)
        merge(mdl.checks,quantum_honest_calibration=abs(ph-.95))
        if flavor=='pairwise':
            merge(mdl.checks,quantum_np_duality=max(0.,probability(effect,aq['switched_pad'])-lower))
        for key,rho in aq.items():
            distance=cq_distance(hq,rho)+.5*abs(1-sum(np.trace(x).real for x in rho))
            data['verification'].append({'dynamics':mdl.kind,'candidate':candidate,'clock':t,'claim':r,'verifier':'quantum',
                'fit':flavor,'hypothesis':key,'honest_accept':ph,'false_accept':probability(effect,rho),
                'classical_TV_including_abort':None,'quantum_D_including_abort':distance,
                'equal_prior_Helstrom_success':.5+.5*distance,'primal_worst_family':worst(effect),
                'dual_lower':max(x[1] for x in tests.values()) if flavor=='family' else lower})
        models['quantum',flavor]=(meter,effect,ph)
    return models


def score_policy(mdl,candidate,voluntary_clock,force_time,effects,fit,data):
    for policy in POLICIES:
        if candidate=='A' and policy in ('retained_purification_steer','uncorrelated_registers'):
            continue
        if candidate!='A' and policy=='coherent_choose':
            continue
        forced=force_pair(mdl,candidate,force_time,effects,policy)
        openings={}
        for declaration in (0,1):
            for d in (0,1):
                claim=declaration^d
                physical=d if policy!='uncorrelated_registers' else d^1
                choices=opening(mdl,candidate,physical,claim,voluntary_clock,policy)
                openings[declaration,d]=choices,float(sum(np.trace(x.matrix).real for x in choices))
        for method,mode in fit[0]:
            per=[]
            for declaration in (0,1):
                events=[]
                for d in (0,1):
                    # c=0, logical physical pad 0, and d public, fixed before the fork.
                    claim=declaration^d
                    records,mass=openings[declaration,d]
                    meter,E,h=fit[claim][method,mode]
                    if method=='quantum':
                        actual=probability(E,meter.quantum(records))
                    else:
                        actual=float(E@meter.classical(records,method))
                    events.append((h,actual,mass))
                reference,actual,mass=np.clip(np.mean(events,axis=0),0.,1.)
                per.append((reference,min(actual,mass),mass))
            for copies in (1,M):
                p=[accepted_trial(h,x,s,copies) for h,x,s in per]
                q=float(majority(forced,copies))
                metrics=consistency(p,(q,1-q,0.))
                data['adversarial'].append({'dynamics':mdl.kind,'candidate':candidate,'clock':voluntary_clock,
                    'force_clock':force_time,'policy':policy,'verifier':method,'fit':mode,'copies':copies,
                    'public_c_fixed':0,'one_copy_abort_0':1-per[0][2],'one_copy_abort_1':1-per[1][2],**metrics})


def force_pair(mdl,candidate,time,effects,policy):
    v=[]
    for d in (0,1):
        physical=d if policy!='uncorrelated_registers' else d^1
        state=force_records(mdl,candidate,physical,time,policy)
        v.append(force_probability(state,effects))
    return untwirl(*v)


def reproduction(mdl,data):
    summary,_,upper,late=force_digest(mdl.times,mdl.parity,None,M,
                                     frozen=forced_single_copy(mdl,'D',mdl.forced_decoder('D')[0]))
    row={'dynamics':mdl.kind,**summary}
    if mdl.kind=='SYK':
        replay=early_attacks('reproduction',mdl.q,mdl.enc,(mdl.p,mdl.penc),(LOCK_REFERENCE,),mdl.checks,
                             np.sum(abs(mdl.q.basis)**2,axis=0))
        active=max(r['P_guess_two_rail'] for r in replay if r['access']==ENERGY and r['copies']==M)
        row['active_at_lock']=active
        archived={'T_lock':.575,'T_unlock':4.475,'T_end':5.575,'late_minimum':.9522998043570667,
                  'active_at_lock':.5055873298350019}
        merge(mdl.checks,experiment_010_reproduction=max(abs(row[k]-v) for k,v in archived.items()))
        qet,verifiers=voluntary('reproduction',mdl.q,mdl.enc,mdl.B,mdl.theta,(0.,4.),mdl.checks)
        attacks=delayed_choice('reproduction',mdl.q,mdl.enc,mdl.P,mdl.B,verifiers,(0.,4.),(4.475,),mdl.checks)
        row['previous_delayed_binding_violation']=max(r['tested_binding_violation'] for r in attacks)
        row['previous_pad_substitution_violation']=.90
        merge(mdl.checks,experiment_010_delayed=abs(row['previous_delayed_binding_violation']-.9138775211369927))
    data['reproduction'].append(row)


def forced_single_copy(mdl,candidate,effects):
    from experiments.experiment_010_hybrid_escrow import correct_from_effect
    E,F=effects
    if candidate=='A':
        prob=[np.einsum('tij,ji->t',rho,E).real for rho in mdl.Astates]
        return untwirl(*prob)
    q=correct_from_effect(mdl.qpair,E)
    p=correct_from_effect(mdl.ppair,F)
    return .5+.5*(2*q-1)*(2*p-1)


def hiding(mdl,candidate,effects,clock,summary,data):
    from experiments.experiment_008_windows import amplification
    signal=mdl.asig if candidate=='A' else mdl.parity
    correct=forced_single_copy(mdl,candidate,effects)
    lock=summary['T_lock']
    certified=0.
    if lock and lock>0. and candidate!='B':
        # Giving m for free reduces the two-register problem to pad discrimination.
        if candidate=='A':
            initial=tuple((ket,) for ket in mdl.initial_a)
            model,enc=pack(mdl.A,'hidden outcome mixture',initial)
            access=ENERGY
        else:
            model,enc,access=mdl.p,mdl.penc,'I'
        knots=np.unique(np.r_[np.linspace(0,lock,121),np.geomspace(lock*1e-6,lock,31)])
        certified,bounds=certified_prefix(model,enc,access,knots,M,.01,mdl.checks)
        data['bounds'].extend({'candidate':candidate,'dynamics':mdl.kind,
                               'scope':'passive full-access bound, outcome granted for D',**x} for x in bounds)
    for copies in (1,10,100,M):
        amp=amplification(signal,copies)
        curve=np.asarray(majority(correct,copies))
        upper=np.ones_like(curve) if candidate=='B' else amp['snapshot_P_guess_upper']
        from experiments.experiment_009_inference import quality
        metrics=quality(mdl.times,upper,curve,.01,.05,.5,0.)
        for i,t in enumerate(mdl.times):
            data['hiding'].append({'candidate':candidate,'dynamics':mdl.kind,'copies':copies,'clock':float(t),
                'passive_P_guess_lower':1. if candidate=='B' else float(amp['independent_P_guess'][i]),
                'passive_P_guess_upper':float(upper[i]),'prescribed_forced_P_correct':float(curve[i]),
                'earliest_fixed_window':metrics['T_unlock'],'fixed_window_end':metrics['T_end'],
                'passive_sampled_lock':metrics['T_lock'],'R_lock':metrics['R_lock'],
                'passive_certified_lock_M1000':certified if copies==M else None,
                'additional_public_label':'independent uniform swap d and fixed logical mask c'})
    if mdl.kind=='SYK':
        for t in sorted({.01,.1,LOCK_REFERENCE,*([lock] if lock and lock<2 else [])}):
            if candidate=='A':
                nom,enc=pack(mdl.A,'A',tuple((k,) for k in mdl.initial_a))
                for method in ('passive','two_projective','three_adaptive_projective','coherent_memory'):
                    p=attack_probabilities(nom,nom.regions[ENERGY],enc,t,method,mdl.checks)
                    achieved=.5+.5*(p[0]-p[1])
                    data['active'].append({'candidate':candidate,'clock':t,'method':method,'copies':M,
                                            'P_guess_lower':float(independent_guess(achieved,1-achieved,M))})
            elif candidate=='B':
                data['active'].append({'candidate':'B','clock':t,'method':'measure readable even tag','copies':M,'P_guess_lower':1.})
            else:
                rows=early_attacks(candidate,mdl.q,mdl.enc,(mdl.p,mdl.penc),(t,),mdl.checks,np.sum(abs(mdl.q.basis)**2,axis=0))
                data['active'].extend({'candidate':candidate,'clock':t,'method':x['policy'],'copies':M,
                                       'P_guess_lower':x['P_guess_two_rail']} for x in rows
                                      if x['access']==ENERGY and x['copies']==M)


def authorized_pad(recorded,declared,prepared):
    """Ideal custody control checks private record and the prepared input identifier."""
    return bool(declared==recorded==prepared)


def certificate_controls(mdl,time,effects,data):
    good=force_pair(mdl,'D',time,effects,'honest_pad_substitution')
    bad=force_pair(mdl,'D',time,effects,'uncorrelated_registers')
    public,u=pedersen_commit(0)
    if not pedersen_verify(public,0,u) or pedersen_verify(public,1,u):
        raise RuntimeError('Incorrect Pedersen commitment implementation')
    scenarios=(
        ('trusted_custody','honest',0,good,True),
        ('trusted_custody','inconsistent_physical_input',1,bad,False),
        ('pedersen','honest',0,good,True),
        ('pedersen','inconsistent_physical_input',1,bad,True),
    )
    for model,policy,stored,pzero,admitted in scenarios:
        auth=authorized_pad if model=='trusted_custody' else lambda _,r,_stored:pedersen_verify(public,r,u)
        accept=[(.95 if admitted and auth(0,r,stored) else 0.) for r in (0,1)]
        z=float(majority(pzero,M))
        q=(z,1-z,0.) if admitted else (0.,0.,1.)
        data['trusted_external'].append({'dynamics':mdl.kind,'architecture':model,'policy':policy,
            'copies':M,'physical_logical_pad':stored,'committed_logical_pad':0,'admitted':admitted,'forced_clock':time,
            'QET_required_for_binding':False,'authenticated_forced_opening':admitted and model=='trusted_custody',
            'forced_verifier_receives_u':False,'ideal_hidden_record_or_perfectly_hiding_commitment':True,
            'classical_commitment_hex':format(public,'x') if model=='pedersen' else None,
            'verification_assumption':('directly checks actual preparation and custody' if model=='trusted_custody'
                                       else 'actual opening check, binding relies on discrete log and unknown generator relation'),
            **consistency(accept,q)})


def compress_effect(algebra,basis,effect):
    return np.asarray([[pq(restrict_cross(algebra,y[:,None],x[:,None]),effect) if i==j else
                        np.trace(restrict_cross(algebra,y[:,None],x[:,None])@effect)
                        for j,y in enumerate(basis.T)] for i,x in enumerate(basis.T)])


def reduced_controls(mdl,time,effects,data):
    # Conditional m=0, d=(0,0), a two-dimensional subspace of the actual pad preparation.
    times=(LOCK_REFERENCE,time)
    R=np.column_stack([mdl.pad_factor(i,0.) for i in (0,1)])
    basis=np.linalg.qr(R)[0]
    v,later=(mdl.p.evolve(t,basis)[0] for t in times)
    p=[mdl.pad_density(i,LOCK_REFERENCE) for i in (0,1)]
    a=[quantum_np((p[i],),(p[1-i],))[0][0] for i in (0,1)]
    reduced_effect=[compress_effect(mdl.palg,v,x) for x in a]
    Q=compress_effect(mdl.palg,later,effects[1])
    dual=float(np.linalg.eigvalsh(sum(reduced_effect))[-1])
    gap=max(float(np.linalg.eigvalsh(reduced_effect[0]-Q)[-1]),
            float(np.linalg.eigvalsh(reduced_effect[1]-(np.eye(2)-Q))[-1]))
    data['reduced_optimization'].append({'dynamics':mdl.kind,'type':'pad_span_density_SDP','dimension':2,'copies':1,
        'binding_violation':max(0.,dual-1.),'inconsistency_gap':max(0.,gap),'max_sum_two_openings':dual,
        'scope':'exact maximum eigenvalue for the calibrated pad-only effects on the two-state preparation span, genuine m fixed'})
    # Fixed two-copy coherence, no IID substitution. Each accessible block is
    # built by tracing the inaccessible degrees of freedom separately.
    overlap=np.vdot(R[:,0],R[:,1])
    scale=2.+2.*float((overlap**2).real)
    if scale<1e-10:
        return
    def entangled(t):
        s=[mdl.pad_factor(i,t) for i in (0,1)]
        return sum(np.kron(A,A) for A in (restrict_cross(mdl.palg,x,y) for x in s for y in s))/scale
    ev,ef=entangled(LOCK_REFERENCE),entangled(time)
    merge(mdl.checks,entangled_trace=max(abs(np.trace(ev)-1),abs(np.trace(ef)-1)),
          entangled_psd=max(0.,float(-min(np.linalg.eigvalsh(ev).min(),np.linalg.eigvalsh(ef).min()))))
    I=np.eye(mdl.palg.dimension)
    # On two votes a fair tie is the average of the single-copy events.
    F=effects[1]
    forced=pq(ef,(np.kron(F,I)+np.kron(I,F))/2)
    accepted=[pq(ev,np.kron(x,x)) for x in a]
    data['reduced_optimization'].append({'dynamics':mdl.kind,'type':'coherent_two_copy_pad','dimension':len(ev),'copies':2,
        **consistency(accepted,(forced,1-forced,0.)),
        'scope':'same coherent two-copy state, require both pad audits, force by fair-tie majority with genuine QET m supplied'})


def manifests(mdl,data):
    model,enc=pack(mdl.A,'hidden outcome mixture',tuple((ket,) for ket in mdl.initial_a))
    A_onset=short_time(model,enc,ENERGY,{'public_labels':1},mdl.checks)
    pad_onset=short_time(mdl.p,mdl.penc,'I',{'public_labels':1},mdl.checks)
    descriptions=(
        ('A','b02^r then project b01','none','single interacting system, outcome record on Alice side'),
        ('B','independent QET and timed pad, plus even tag |00> or |11>','four additional Bob-accessible Majoranas',
         'tag can be prepared inconsistently, retained purification stays with Alice'),
        ('C','same physical encoding as D, joint energy-sign times restricted-pad-sign observable','none',
         'the joint observable uses only modes available from preparation'),
        ('D','q0123 outcome m and independently prepared encoding of r XOR m','none',
         'QET spectrum omits the pad subsystem'),
        ('trusted_custody','D with ideal private certification and protected physical state','one private trusted logical bit',
         'trusted device prepares and retains access needed to stop Alice modifying escrow'),
        ('pedersen','D with one randomized commitment to the logical pad','one 2048-bit public group element',
         'forces physical recovery without obtaining the opening randomness'),
    )
    for name,recipe,extra,note in descriptions:
        onset=A_onset if name=='A' else pad_onset
        degree=0 if name=='B' else onset['first_resolved_order']
        coefficient=onset['leading_Taylor_D']
        if name!='A' and coefficient is not None:
            coefficient*=float(mdl.qsig['D'][0])
        if name=='B':
            coefficient=1.
        data['protocols'].append({'dynamics':mdl.kind,'candidate':name,'preparation':recipe,'extra_resource':extra,'custody':note,
            'public_transcript':'c=s XOR logical r, iid uniform swap d_i; Pedersen C only for the external architecture',
            'per_copy_physical_pad':'r XOR d_i; disclosed QET m_i only on voluntary branch',
            'QET_majoranas':mdl.qdesc['N_total'],'QET_observable':mdl.adesc['Alice'] if name=='A' else mdl.qdesc['Alice'],
            'QET_Bob_observable':mdl.qdesc['Bob'],'QET_energy_access':mdl.qdesc['energy_support'],
            'QET_eta':mdl.qdesc['eta'],'QET_mu':mdl.qdesc['mu'],'seed':7,
            'pad_majoranas':0 if name=='A' else 2*mdl.p.config.parts.n,
            'pad_access':list(mdl.palg.indices) if name!='A' else [],
            'pad_operators':mdl.pdesc['words'] if name!='A' else (),
            'pad_eta':mdl.p.config.eta if name!='A' else None,'pad_mu':mdl.p.config.mu if name!='A' else None,
            'copies':M,'post_commit_secret_messages_on_force':0,
            'leading_leakage_order':degree,'leading_trace_distance_coefficient':coefficient})


def dump(output,name,rows):
    fields=tuple(dict.fromkeys(k for r in rows for k in r))
    write_csv(output/f'experiment_011_{name}.csv',fields,({k:json.dumps(v,separators=(',',':'),allow_nan=False)
                if isinstance(v,(list,tuple,dict)) else v for k,v in r.items()} for r in rows))


def run(output):
    started=perf_counter();output.mkdir(parents=True,exist_ok=True)
    data={k:[] for k in FILES};checks={};nominal=[]
    for kind in ('SYK','quadratic','decoupled'):
        print(f'{kind}: reproducing reference and committing joint candidates',flush=True)
        mdl=PhysicalModel(kind,checks)
        manifests(mdl,data)
        reproduction(mdl,data)
        for candidate in CANDIDATES:
            print(f'{kind}/{candidate}: calibrating voluntary and forced readouts',flush=True)
            effects,time,anchor,summary,_,_=mdl.forced_decoder(candidate)
            nominal.append({'candidate':candidate,'dynamics':kind,'force_clock':time,'frozen_effect_clock':anchor,**summary})
            hiding(mdl,candidate,effects,time,summary,data)
            for t in CLOCKS:
                fit=[fit_verifiers(mdl,candidate,r,t,data) for r in (0,1)]
                if t<=time:
                    score_policy(mdl,candidate,t,time,effects,fit,data)
            if candidate=='D':
                certificate_controls(mdl,time,effects,data)
                reduced_controls(mdl,time,effects,data)
        check_residuals(checks,TOL)
    for name,rows in data.items():
        dump(output,name,rows)
    metadata={'revision':repository_commit(),'seed':7,'copies':M,'voluntary_clocks':CLOCKS,'clock_units':'Jt/hbar',
              'validation':checks,'matrix_tolerance':TOL,'nominal_windows':nominal,'runtime_seconds':perf_counter()-started,
              'row_counts':{k:len(v) for k,v in data.items()},
              'game':'c fixed, public iid swaps, alternative experiments. Alice aborts count as unsuccessful opens. '
                     'Force has binary outputs and no forced failure for admitted states. Public commitment u unavailable to force.',
              'limitations':'Finite attacks and explicit budgeted decoders. A pairwise quantum SDP is exact for its two subnormalized hypotheses; family interval is bounded.'}
    from experiments.plot_experiment_011 import plots
    metadata['figures']=plots(output,data)
    from experiments.experiment_011_report import report
    report(output,metadata,data)
    (output/'experiment_011_metadata.json').write_text(json.dumps(metadata,indent=2,allow_nan=False,default=lambda x:x.item())+'\n',encoding='utf-8')
    print(f'Experiment 011 finished in {metadata["runtime_seconds"]:.1f} seconds.',flush=True)
    return metadata


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    run(parser.parse_args().output_dir)


if __name__=='__main__':
    main()
