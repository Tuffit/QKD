"""Experiment 012: operator-level consistency under protected timed custody."""

import argparse
import json
from pathlib import Path
from time import perf_counter

import cvxpy as cp
import numpy as np

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit
from experiments.experiment_003_fermionic_access import norm_distance
from experiments.experiment_004_dynamics import merge
from experiments.experiment_008_states import bures_contribution
from experiments.experiment_008_windows import amplification
from experiments.experiment_009_physics import certified_prefix, pack
from experiments.experiment_011_escrow_consistency import (
    certificate_controls, fit_verifiers, hiding, reproduction, score_policy,
)
from experiments.experiment_011_physics import ENERGY, LOCK_REFERENCE, M, PhysicalModel
from experiments.experiment_011_verification import majority, quantum_np, probability
from experiments.experiment_012_operators import (
    Deposited, adjoint, all_labels, effect_error, expectation, extreme, hermitian, parity,
    propagator, trace, two_copy_gap,
)
from experiments.experiment_012_sdp import ConsistencySDP, process_sdp, steering_binding


MODELS=('SYK','quadratic','decoupled')
METHODS_A=('zero','qet','pulse','messages','povm')
METHODS_D=('zero','qet','pulse','messages')
CLOCKS=(0.,.025,.1,.3,.575,1.,2.,4.)
FRONTIER=(.25,.5,.75,.9,.95,.99)
TABLES=('reproduction','hiding','active','bounds','spectra','two_copy','steering','frontier',
        'joint_access','transcript_attacks','trust','process','work')


def emit(output,name,rows):
    # Experiment 011's serializer is reused with a different artifact prefix.
    from experiments.experiment_002_temporal_commitment import write_csv
    fields=tuple(dict.fromkeys(k for r in rows for k in r))
    write_csv(output/f'experiment_012_{name}.csv',fields,({k:json.dumps(v,separators=(',',':'),allow_nan=False)
              if isinstance(v,(list,tuple,dict)) else v for k,v in r.items()} for r in rows))


def label(d,t,method):
    return f'{d.m.kind}_{d.candidate}_{t:.12g}_{method}'


def spectral_rows(d,t,method,compact,tables,arrays):
    name=label(d,t,method)
    rows={}
    d0,d1=(d.honest_correct(b) for b in (0,1))
    for b,effects in enumerate(compact):
        pulled=d.pulled(t,effects)
        h=d.accepted(b,pulled)
        crossed=d.accepted(b^1,pulled)
        if d.P is None:
            expected=sum(trace(E,row.qet) for E,row in zip(effects,d.m.honest('A',b,t)))
        else:
            expected=sum(trace(E,row.qet) for E,row in zip(effects,d.m.honest('D',b,t)))
        merge(d.m.checks,pullback_Born=abs(expected-h))
        for m,E in enumerate(pulled):
            merge(d.m.checks,pullback_effect_range=effect_error(E),
                  pullback_parity=float(np.max(abs(E*(d.q_parity[:,None]!=d.q_parity)))))
            lam,witness=d.spectral(b,E)
            p=float(np.vdot(witness[0],E@witness[0]).real)
            q=expectation(d.forced(b),witness)
            merge(d.m.checks,spectral_witness=abs(p-q-lam),
                  witness_norm=max(abs(np.linalg.norm(x)-1) for x in witness))
            arrays[f'{name}_{b}_{m}_E_Q']=E
            for rail,ket in enumerate(witness):
                arrays[f'{name}_{b}_{m}_w{rail}']=ket
            row={'key':f'{name}_{b}_{m}','dynamics':d.m.kind,'candidate':d.candidate,'clock':t,
                 'forced_clock':d.force_clock,'method':method,'claim':b,'message':m,'public_c':0,'public_d':0,
                 'lambda_max':lam,'epsilon_full':max(0.,lam),'epsilon_honest_span':d.projected_gap(b,E),
                 'honest_span_dimension':d.span.shape[1],'full_dimension':len(d.qF)*(1 if d.P is None else len(d.pF)),
                 'witness_p':p,'witness_q':q,'honest_accept':h,'honest_crossed_accept':crossed,
                 'honest_forced_correct':(d0,d1)[b]}
            tables['spectra'].append(row)
            rows[b,m]=row
    # For n=2 the exact count effect at 95% is the arithmetic mean. The
    # separately calibrated frontier points with other targets are excluded.
    if min(r['honest_accept'] for r in rows.values())>=.95-2e-9 and max(r['honest_accept'] for r in rows.values())<=.95+2e-9:
        for b,swap in all_labels(2):
            for m,n in all_labels(2):
                a,z=rows[b,m],rows[b^swap,n]
                value=two_copy_gap(a['lambda_max'],z['lambda_max'])
                tables['two_copy'].append({'dynamics':d.m.kind,'candidate':d.candidate,'clock':t,
                    'method':method,'claim':b,'swap_second':swap,'message_first':m,'message_second':n,
                    'epsilon_full':max(0.,value),'witness_p':two_copy_gap(a['witness_p'],z['witness_p']),
                    'witness_q':two_copy_gap(a['witness_q'],z['witness_q']),
                    'factor_witness_1':a['key'],'factor_witness_2':z['key'],
                    'full_dimension':a['full_dimension']**2})
    return max(r['epsilon_full'] for r in rows.values())


def choose_optimum(d,t,targets,tables,arrays):
    U=propagator(d.q,t)
    symmetric=d.P is not None and len(d.pad_sectors)==2
    problems=[]
    for b in range(1 if symmetric else 2):
        forced=tuple(hermitian(U@F@adjoint(U)) for F in d.q_blocks(b))
        honest=tuple(row.qet for row in d.m.honest(d.candidate,b,t))
        problems.append(ConsistencySDP(d.Q,honest,forced))
    for alpha in targets:
        effects=[]
        fitted=[problem.fit(alpha) for problem in problems]
        for b in (0,1):
            i=0 if symmetric else b
            problem=problems[i]
            E,record,(y,Z)=fitted[i]
            row=dict(record)
            key=f'{label(d,t,"sdp")}_{alpha}_{b}'
            arrays[f'{key}_dual_Z']=Z
            arrays[f'{key}_primal_A']=np.array(E)
            arrays[f'{key}_voluntary_F']=np.array(problem.forced)
            arrays[f'{key}_honest']=np.array(problem.states)
            row.update({'key':key,'candidate':d.candidate,'dynamics':d.m.kind,'clock':t,'claim':b,'dual_y':y,
                        'dual_trace':float(np.trace(Z,axis1=2,axis2=3).real.sum()),'access':'QET energy support, full even algebra'})
            tables['frontier'].append(row)
            effects.append(E)
        if alpha==.95:
            eps=spectral_rows(d,t,'sdp',effects,tables,arrays)
            return_value=effects,eps
    return return_value


def steering_rows(d,t,method,compact,epsilon,tables,arrays):
    row,(rho,sigma,dual)=steering_binding(compact)
    key=label(d,t,method)
    arrays[f'{key}_steering_rho']=rho
    arrays[f'{key}_steering_sigma']=np.asarray(sigma)
    arrays[f'{key}_steering_Y']=np.asarray(dual)
    tables['steering'].append({'key':key,'dynamics':d.m.kind,'candidate':d.candidate,'clock':t,
        'method':method,'copies':1,'pointwise_binding_upper':min(1.,2*epsilon),**row})
    # Two-copy binding has the same optimum. Partial tracing each branching
    # instrument gives single-copy strategies on fixed marginals. Independent
    # optimal strategies attain the mean of the two individual optima.
    tables['steering'].append({**tables['steering'][-1],'copies':2,'reduction':'exact using affine count effects'})


def cq_bounds(d,t,flip):
    blocks=tuple(tuple(r.matrix for r in d.m.honest(d.candidate,b,t)) for b in (0,1))
    a,b=blocks if not flip else (blocks[0],blocks[1][::-1])
    D=sum(float(norm_distance(x-y)) for x,y in zip(a,b))
    gap=sum(float(bures_contribution(x[None],y[None],d.m.checks)[0]) for x,y in zip(a,b))
    return min(1.,D),float(np.clip(gap,0.,1.))


def transcript_rows(d,t,tables):
    flip=d.candidate=='A'
    D,gap=cq_bounds(d,t,flip)
    exact_origin=t==0.
    if exact_origin:
        merge(d.m.checks,origin_fixed_or_flipped_cq=D)
        D=gap=0.
    d0,d1=(d.honest_correct(b) for b in (0,1))
    for copies in (1,2,M):
        cq_upper=D if copies==1 else min(1.,copies*D,np.sqrt(-np.expm1(2*copies*np.log1p(-min(gap,1.-1e-16)))))
        correct=float(majority((d0+d1)/2,copies))
        if d.P is not None:
            # The two QET-only records have exactly the same conditional state
            # for every pad, including at later times and with a product mask.
            methods=(('all_accessible',cq_upper),('QET_rail_only',0.))
        else:
            methods=(('all_accessible',cq_upper),)
        for access,upper in methods:
            crossed=max(0.,.95-upper)
            tables['transcript_attacks'].append({'dynamics':d.m.kind,'candidate':d.candidate,'clock':t,
                'copies':copies,'access':access,'announcements':'flip genuine m' if flip else 'keep genuine m',
                'accessible_CQ_D_upper':upper,'forced_correct_honest':correct,'crossed_accept_lower':crossed,
                'binding_violation_lower':max(0.,.95+crossed-1),
                'consistency_epsilon_lower':max(0.,crossed-(1-correct)),
                'transcript_scope':'fixed c, public iid swaps included in the state; bounds on averaged correctness'})


def finite_probe(d,t,tables,arrays):
    start=t/2
    U=propagator(d.q,start)
    # The final right Majorana pair is one physical mode. Its occupation
    # projectors are even and in the energy-meter support used throughout.
    P=np.diag((np.arange(len(U))%2)==0).astype(float)
    projectors=(P,np.eye(len(P))-P)
    blocks=[]
    for y in projectors:
        total=np.zeros((2,2),complex)
        for b in (0,1):
            vectors=U@d.m.initial_a[b]
            pieces=[y@U@j@vectors for j in projectors]
            total+=(-1)**b*np.array([[np.vdot(v,w) for v in pieces] for w in pieces])
        blocks.append(hermitian(total))
    row,(G,X,Y)=process_sdp(blocks)
    key=f'{d.m.kind}_{t:.12g}_occupation'
    arrays[f'{key}_process_difference']=np.array(blocks)
    arrays[f'{key}_process_gram']=G
    arrays[f'{key}_process_primal']=np.array(X)
    arrays[f'{key}_process_dual']=np.array(Y)
    tables['process'].append({'key':key,'dynamics':d.m.kind,'candidate':'A','first_clock':start,'clock':t,'copies':1,
        'scope':'one coherent QND occupation probe with memory, final occupation readout; upper is for this class only',**row})


def joint_access_controls(d,t,tables,arrays):
    """Bracket the larger SDP using a crossed-state dual witness and a coin POVM."""
    D,_=cq_bounds(d,t,False)
    even=np.kron(d.Q.even_mask,d.P.even_mask)
    for b in (0,1):
        h,x=[tuple(r.matrix for r in d.m.honest('D',bit,t)) for bit in (b,b^1)]
        effect,lower=quantum_np(h,x)
        effect=tuple(E*even for E in effect)
        merge(d.m.checks,joint_effect_range=max(effect_error(E) for E in effect))
        key=f'{label(d,t,"joint_povm")}_{b}'
        arrays[f'{key}_A']=np.asarray(effect)
        arrays[f'{key}_honest']=np.asarray(h)
        arrays[f'{key}_crossed']=np.asarray(x)
        qwrong=1-d.honest_correct(b^1)
        achieved=probability(effect,x)
        for alpha in FRONTIER:
            lo=max(0.,alpha-D-qwrong)
            tables['joint_access'].append({'key':key,'dynamics':d.m.kind,'candidate':'D','clock':t,'claim':b,
                'alpha':alpha,'honest_pairwise_accept':probability(effect,h),'pairwise_false_accept':achieved,
                'pairwise_quantum_dual':lower,'pairwise_primal_dual_gap':achieved-lower,
                'pairwise_epsilon_lower':max(0.,achieved-qwrong),
                'pairwise_epsilon_upper':max(extreme(E)[0] for E in effect),
                'epsilon_lower':lo,'epsilon_upper':alpha,'certified_bracket_width':alpha-lo,
                'scope':'both rails and all compact effects; inequalities bound the larger SDP without materializing it'})


def work(d,t,tables):
    h=d.m.hb
    for b in (0,1):
        rows=d.m.honest(d.candidate,b,t)
        for name,theta in (('zero',0.),('qet',d.m.theta),('pulse',np.pi/8)):
            extracted=0.
            for row in rows:
                rotation=np.cos(theta)*np.eye(len(h))-1j*(-1)**row.message*np.sin(theta)*d.m.local_bob
                extracted+=trace(h,row.qet-rotation@row.qet@adjoint(rotation))
            tables['work'].append({'dynamics':d.m.kind,'candidate':d.candidate,'clock':t,'claim':b,
                'method':name,'theta':theta,'mean_meter_energy_reduction':extracted,
                'is_full_H_work':d.m.kind=='SYK'})


def controls(model,tables):
    temp={'verification':[],'records':[],'adversarial':[],'trusted_external':[]}
    if model.kind=='SYK':
        fit=[fit_verifiers(model,'A',r,0.,temp) for r in (0,1)]
        effects,time,*_=model.forced_decoder('A')
        score_policy(model,'A',0.,time,effects,fit,temp)
        delayed=next(r for r in temp['adversarial'] if r['policy']=='late_encode' and r['verifier']=='quantum'
                     and r['fit']=='family' and r['copies']==M)
        tables['trust'].append({**delayed,'trust_model':'I','architecture':'A','case':'late physical encoding'})
    effects,time,*_=model.forced_decoder('D')
    certificate_controls(model,time,effects,temp)
    for row in temp['trusted_external']:
        trusted=row['architecture']=='trusted_custody'
        tables['trust'].append({**row,'trust_model':'III' if trusted else 'II + Pedersen',
                                'case':row['policy']})


def run(output):
    output.mkdir(exist_ok=True,parents=True)
    started=perf_counter()
    tables={k:[] for k in TABLES}
    arrays={}
    checks={}
    reference=[]
    for kind in MODELS:
        print(f'{kind}: replaying Experiment 011 and constructing forced projectors',flush=True)
        model=PhysicalModel(kind,checks)
        reproduction(model,tables)
        controls(model,tables)
        for candidate in ('A','D'):
            d=Deposited(model,candidate)
            key=f'{kind}_{candidate}'
            arrays[f'{key}_force_Q0']=d.qF
            projectors=[d.qF]
            if d.P is not None:
                arrays[f'{key}_force_P0']=d.pF
                projectors.append(d.pF)
            for E in projectors:
                I=np.eye(len(E))
                off_parity=parity(len(E))[:,None]!=parity(len(E))
                merge(checks,forced_POVM=max(effect_error(E),effect_error(I-E)),
                      forced_projective=float(np.max(abs(E@E-E))),
                      forced_normalization=float(np.max(abs(E+(I-E)-I))),
                      forced_parity=float(np.max(abs(E*off_parity))))
            effects,time,_,window,*_=model.forced_decoder(candidate)
            hiding(model,candidate,effects,time,window,tables)
            lock=window['T_lock']
            times=sorted({t for t in (*CLOCKS,min(LOCK_REFERENCE,lock or 0.),(lock or 0.)) if t<=time})
            use=(METHODS_A if candidate=='A' else METHODS_D)
            for t in times:
                transcript_rows(d,t,tables)
                for method in use:
                    compact=tuple(d.local_effects(t,b,method) for b in (0,1))
                    eps=spectral_rows(d,t,method,compact,tables,arrays)
                    if t in (0.,.575) and method==('povm' if candidate=='A' else 'qet'):
                        steering_rows(d,t,method,compact,eps,tables,arrays)
            print(f'{kind}/{candidate}: consistency-constrained measurements',flush=True)
            frontier=FRONTIER if kind=='SYK' else (.95,)
            opt,eps=choose_optimum(d,.575,frontier,tables,arrays)
            steering_rows(d,.575,'sdp',opt,eps,tables,arrays)
            work(d,.575,tables)
            if candidate=='A':
                finite_probe(d,min(lock or .01,.575),tables,arrays)
            else:
                joint_access_controls(d,.575,tables,arrays)
            h=next(r for r in tables['hiding'] if r['dynamics']==kind and r['candidate']==candidate and
                   r['copies']==M and r['clock']==0.)
            reference.append({'dynamics':kind,'candidate':candidate,'force_clock':time,'anchor':d.anchor,
                'start':window['T_unlock'],'end':window['T_end'],'late_minimum':window['late_minimum'],
                'T_lock':lock,'continuous_lock':h['passive_certified_lock_M1000'],
                'QET_rail_majoranas':model.qdesc['N_total'],'pad_rail_majoranas':0 if candidate=='A' else 16,
                'QET_access':list(d.Q.indices),'pad_access':[] if candidate=='A' else list(d.P.indices),
                'composite_preparations':M,'rail_preparations':M*(1 if candidate=='A' else 2)})
            if candidate=='D':
                known=next(r for r in tables['transcript_attacks'] if r['dynamics']==kind and r['candidate']=='D'
                           and r['copies']==M and r['clock']==0. and r['access']=='QET_rail_only')
                tables['trust'].append({'dynamics':kind,'candidate':'D','trust_model':'II','architecture':'independent',
                   'case':'genuine label, wrong declaration','copies':M,'p0':.95,'p1':.95,
                   'q0':known['forced_correct_honest'],'q1':1-known['forced_correct_honest'],'q_fail':0.,
                   'binding_violation':.90,'inconsistency_gap':known['consistency_epsilon_lower']})
                # Use exactly the forced count effect for verification at the
                # release clock. This control has no distinct early opening.
                tables['trust'].append({'dynamics':kind,'candidate':'D','trust_model':'II','architecture':'same_readout',
                   'case':'open at the forced clock','copies':M,'p0':known['forced_correct_honest'],
                   'p1':1-known['forced_correct_honest'],'q0':known['forced_correct_honest'],
                   'q1':1-known['forced_correct_honest'],'q_fail':0.,'binding_violation':0.,'inconsistency_gap':0.})
        check_residuals(checks,1e-8)
    syk=next(r for r in reference if r['dynamics']=='SYK' and r['candidate']=='D')
    if abs(syk['continuous_lock']-.5654166666666667)>1e-10:
        raise RuntimeError('Experiment 011 continuous-time certificate changed')
    for name,rows in tables.items():
        emit(output,name,rows)
    np.savez_compressed(output/'experiment_012_certificates.npz',**arrays)
    metadata={'revision':repository_commit(),'seed':7,'copies':M,'time_unit':'Jt/hbar','validation':checks,
              'reference':reference,'rows':{k:len(v) for k,v in tables.items()},'solver':f'CVXPY {cp.__version__} / SCS',
              'commitment_transcript':'c=0, each d fixed for spectra; independent public d averaged for amplified honest controls',
              'force_failure':'zero effect on the untrusted admitted quantum space',
              'archives':{'certificates':'experiment_012_certificates.npz','keys':'see key in spectra, frontier, steering and process CSV'}}
    from experiments.plot_experiment_012 import plots
    from experiments.experiment_012_report import write_report
    metadata['figures']=plots(output,tables)
    metadata['runtime_seconds']=perf_counter()-started
    (output/'experiment_012_metadata.json').write_text(json.dumps(metadata,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    write_report(output,tables,metadata)
    print(f'Experiment 012 finished in {metadata["runtime_seconds"]:.1f} seconds',flush=True)
    return metadata


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    run(parser.parse_args().output_dir)


if __name__=='__main__':
    main()
