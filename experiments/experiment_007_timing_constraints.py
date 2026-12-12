"""Timing-constrained QET commitment with explicit attack and access models."""

import argparse
import csv
from dataclasses import asdict
from importlib.metadata import version as platform_version
from itertools import product
import json
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
import scipy
from scipy.stats import beta

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_004_dynamics import merge
from experiments.experiment_004_static import MU, build_parts, configuration, precompute, screen_one
from experiments.experiment_006_local_observable_optimization import REFERENCES, RESULTS
from experiments.experiment_006_measurements import JointBasis, angle_distribution, energy_expectation, local_terms, rotated
from experiments.experiment_006_optimization import accessible_word, build_tape, physical_region, readout_distribution
from experiments.experiment_006_statistics import likelihood, sprt, sprt_trial, tv
from experiments.experiment_007_protocol import (
    MODES, TARGETS, TOL, abort_tv, acceptance, causal_graph, count_budget, decoder_for, fixed_transcript_bound,
    minimax_one_copy, timeline, violation,
)
from experiments.experiment_007_quantum import (
    LATENCIES, OPENINGS, SLACKS, archived, attack_grid, family_probabilities, hiding_bank, leakage_before, q_round,
    propagator, readouts, timing_map,
)


STAT_TIMES=(0.,.0005,.002,.01,.1,.5,.95,1.8,7.9,50.)
ALPHA_TARGET={.05:('A_moderate',.05,.05),.01:('B_stronger',.01,.01)}
SEED=7123


def write(output,name,rows):
    fields=tuple(dict.fromkeys(key for row in rows for key in row))
    def encode(row):
        return {k:json.dumps(v,separators=(',',':'),allow_nan=False) if isinstance(v,(list,tuple,dict)) else v for k,v in row.items()}
    write_csv(output/f'experiment_007_{name}.csv',fields or ('config',),(encode(r) for r in rows))


def prefix_grids():
    changes=[round(t-s,12) for t,s in product(OPENINGS,SLACKS) if t>=s]
    ts=sorted(set([*OPENINGS,*SLACKS,*changes]))
    fine=np.round(np.r_[0.,np.arange(.0001,.0101,.0001),np.arange(.012,.101,.002),
                          np.arange(.11,2.001,.01),np.arange(2.25,99.01,.25),ts],12)
    return ts,np.unique(fine)


def permits(mode,name):
    if mode=='certified_private_basis':
        return name.startswith('certified_basis_')
    if mode=='early_message':
        return name.startswith(('early_fabricated_','early_relabel_','ancilla_record_','measured_'))
    if mode=='timed_coherent_pulse':
        return name.startswith('coherent_')
    if mode=='timed_instrument_free':
        return not name.startswith(('certified_basis_','early_fabricated_','early_relabel_','ancilla_record_','late_local'))
    return not name.startswith(('certified_basis_','early_fabricated_','early_relabel_','ancilla_record_','timed_identity_'))


def legitimate(strategy,d):
    return strategy in (f'measured_A{d}',f'certified_basis_{d}')


def attack_set(name,data,mode):
    pair={s:(data[0][2][s],data[1][2][s]) for s in data[0][2] if permits(mode,s)}
    if name=='outcome_only' and mode in ('unrestricted','timed_instrument_free','timed_coherent_pulse'):
        # A receiver who uses only the announced outcome can be given any allowed
        # opening message. The optimizing bitwise transcript is handled at the decision stage.
        pair['outcome_only_fabricate_at_open']=(np.array([.5,.5]),np.array([.5,.5]))
        pair['outcome_only_mimic_at_open']=(data[0][0],data[1][0])
    return pair


def crossed_budget(honest,crossed,alpha,limit):
    values=[]
    for h,c in zip(honest,crossed):
        mask=h>c
        if tv(h,c)<=1e-12:
            values.append(None)
        else:
            values.append(count_budget(float(np.clip(h[mask].sum(),0,1)),float(np.clip(c[mask].sum(),0,1)),alpha,limit))
    return max(values) if all(v is not None for v in values) else None


def score(honest,crossed,strategies,n,alpha,mode,verifier,frozen=None):
    if frozen is None:
        decoders=[decoder_for(h,c,n,alpha) for h,c in zip(honest,crossed)]
    else:
        decoders=frozen
    values={key:tuple(acceptance(rule,n,p) for rule,p in zip(decoders,pair)) for key,pair in strategies.items()}
    bound=None
    if verifier=='outcome_only' and mode=='early_message':
        optimized=fixed_transcript_bound(decoders,n)
        values['optimized_immutable_transcript']=optimized
        bound=sum(optimized)
    elif verifier=='outcome_only' and 'outcome_only_fabricate_at_open' in values:
        values['outcome_only_fabricate_at_open']=tuple(max(acceptance(decoders[d],n,p) for p in (np.array([1.,0.]),np.array([0.,1.]))) for d in range(2))
        bound=sum(values['outcome_only_fabricate_at_open'])
    elif mode=='certified_private_basis':
        bound=1.
    worst=max(values,key=lambda key:sum(values[key]))
    h_scores=[acceptance(rule,n,p) for rule,p in zip(decoders,honest)]
    c_scores=[acceptance(rule,n,p) for rule,p in zip(decoders,crossed)]
    return {'honest':h_scores,'crossed':c_scores,'strategies':values,'worst':worst,'binding':violation(values),
            'bound_on_sum':bound,'decoders':decoders}


def reference_validations(tag,config,record,meter,shifted,verifiers,checks):
    times=np.array([0.,.01,.95])
    tape,_,res=build_tape(config,record,meter,times)
    merge(checks,**res)
    g=config.ground
    phase=np.exp(-1j*.95*config.spectrum['eigenvalues'][0])
    V=config.spectrum['eigenvectors']
    merge(checks,stationarity=np.linalg.norm(propagator(config,.95)(g[:,None]).ravel()-phase*g),
          eigenspace_unitarity=np.max(abs(V.conj().T@V-np.eye(len(g)))))
    archive={}
    with (RESULTS/'experiment_006_temporal_verification.csv').open(newline='',encoding='utf-8') as stream:
        for row in csv.DictReader(stream):
            if row['config']==tag and row['verifier'] in ('full_energy','full_joint_plus_m','announced_m_only') and float(row['Jt']) in times:
                archive[float(row['Jt']),row['verifier'],int(row['declared_bit']),row['strategy']]=row
    byname={v.name:v for v in verifiers}
    full=byname['full_energy'];joint=byname['joint_plus_m'];marginal=byname['outcome_only']; zero=byname['energy_zero_QET']
    for d in range(2):
        for name in ('honest','crossed','delayed_local_measurement','coherent_A0_erase_choose'):
            actual=readout_distribution(tape,joint,d,name)
            baseline=readout_distribution(tape,joint,d,'honest')
            for index,t in enumerate(times):
                ref=archive[t,'full_joint_plus_m',d,name]
                merge(checks,regression_006_TV=abs(tv(actual[index],baseline[index])-float(ref['TV_vs_honest'])))
            if name in ('delayed_local_measurement','coherent_A0_erase_choose'):
                merge(checks,unrestricted_zero_delay_attack=np.max(abs(actual[0]-baseline[0])))
        for index,t in enumerate(times):
            exact=tape[d]['honest']['E_post'][index]
            merge(checks,regression_006_E=abs(exact-float(archive[t,'full_energy',d,'honest']['physical_E_post'])))
        p,q=(readout_distribution(tape,zero,d,s)[0] for s in ('honest','crossed'))
        merge(checks,zero_QET_energy_no_signal=tv(p,q))
        p,q=(readout_distribution(tape,marginal,d,s)[0] for s in ('honest','crossed'))
        reference=archive[0.,'announced_m_only',d,'crossed']
        merge(checks,transcript_regression=abs(tv(p,q)-float(reference['TV_vs_honest'])))


def temporal_tables(tag,config,record,meter,shifted,verifiers,args,checks):
    ts,ht=prefix_grids()
    tape,states,res=build_tape(config,record,meter,np.asarray(ts))
    merge(checks,**res)
    bank,hiding=hiding_bank(tag,config,record,verifiers,ht,checks)
    attacks,verifier_rows,feasible,timelines=[],[],[],[]
    budgets,hide_cache={},{}
    physical_energy=shifted.sum(axis=1)
    for tb,slack in product(STAT_TIMES,SLACKS):
        # Keep all latency/slack validity rows, including ones excluded from the numerical verifier.
        for mode,delta,margin in product(MODES,LATENCIES,(-.002,0.,.002)):
            h=timeline(tb,slack,delta,mode,deadline_margin=margin)
            delayed=timeline(tb,slack,delta,mode,measurement=h.t_open,deadline_margin=margin)
            for kind,item in [('honest',h),('late_measurement',delayed)]:
                causal=bool(slack<=tb+TOL and item.causal())
                permitted=kind=='honest' or mode in ('unrestricted','early_message')
                timelines.append({'config':tag,'variant':mode,'strategy':kind,'requested_slack':slack,'deadline_margin':margin,**asdict(item),
                                  'causally_allowed':causal,'allowed_by_instrument_assumption':permitted,
                                  'L_bound_metres_per_hbar_c_over_J':slack,'geometry_status':'latency sensitivity only; no laboratory embedding claimed'})
        if slack>tb+TOL:
            continue
        # Use co-located and matched-latency decisions. Intermediate cases are in the timing CSV.
        deltas=(0.,) if slack==0 else (0.,slack)
        data=family_probabilities(config,record,meter,tape,states,ts,tb,slack,
                                  tuple(record[f'angle{d}'] for d in range(2)),verifiers)
        for verifier in verifiers:
            values=data[verifier.name]
            honest,crossed=tuple(row[0] for row in values),tuple(row[1] for row in values)
            cross_tv=tuple(float(tv(p,q)) for p,q in zip(honest,crossed))
            i=ts.index(tb)
            W=[]
            for d in range(2):
                h=tape[d]['honest']
                post=angle_distribution(h['table'][:,i:i+1],verifier.angles[d])[0].sum(axis=0)@physical_energy
                W.append(float(h['E_pre'][i]-post))
            for mode,delta in product(MODES,deltas):
                schedule=timeline(tb,slack,delta,mode)
                if not schedule.causal():
                    continue
                tested=attack_set(verifier.name,values,mode)
                attack_tv=[min(abort_tv(h,pair[d]) for name,pair in tested.items() if not legitimate(name,d)) for d,h in enumerate(honest)]
                transcript=None if mode!='early_message' else schedule.t_receive
                for alpha in TARGETS:
                    key=verifier.name,tb,alpha
                    if key not in budgets:
                        budgets[key]=crossed_budget(honest,crossed,alpha,args.instance_cap)
                    N=budgets[key] or args.instance_cap
                    result=score(honest,crossed,tested,N,alpha,mode,verifier.name)
                    hk=verifier.name,schedule.t_open,transcript,N
                    if hk not in hide_cache:
                        hide_cache[hk]=leakage_before(bank[verifier.name],ht,schedule.t_open,transcript,N)
                    leak=hide_cache[hk]
                    descriptor={'config':tag,'variant':mode,'verifier':verifier.name,'Jt_A_honest':schedule.t_A,
                                'Jt_B':tb,'Jt_open':schedule.t_open,'Jt_deadline':schedule.t_deadline,
                                'latency':delta,'slack':slack,'target_each_error':alpha,'instances':N,'checked_crossed_budget':budgets[key],
                                'physical_access':verifier.name,'access_majoranas':accessible_word(config,physical_region(config,record,verifier))}
                    best=result['worst'];scores=result['strategies'][best]
                    row={**descriptor,'decision_type':'exact_fixed_count','expected_instances':N,'maximum_instances':N,
                         'honest_accept0':result['honest'][0],'honest_accept1':result['honest'][1],
                         'honest_reject0':1-result['honest'][0],'honest_reject1':1-result['honest'][1],
                         'crossed_accept0':result['crossed'][0],'crossed_accept1':result['crossed'][1],
                         'worst_shared_strategy':best,'alternative_accept0':scores[0],'alternative_accept1':scores[1],
                         'epsilon_bind_tested':result['binding'],'rigorous_sum_bound_under_model':result['bound_on_sum'],
                         'min_W':min(W),'W0':W[0],'W1':W[1],
                         'TV_cross0':cross_tv[0],'TV_cross1':cross_tv[1],'TV_cross_min':min(cross_tv),
                         'TV_attack0':attack_tv[0],'TV_attack1':attack_tv[1],'TV_attack_min':min(attack_tv),
                         'one_copy_minimax_tested_sum':minimax_one_copy(honest,tested,alpha)
                                                       if alpha==.05 and slack==delta==0 and tb in (0.,.01,.95) else None,
                         **leak}
                    verifier_rows.append(row)
                    if alpha==.05:
                        for strategy,success in result['strategies'].items():
                            fed=tested.get(strategy)
                            attacks.append({**descriptor,'shared_strategy':strategy,'p0':success[0],'p1':success[1],
                                            'p0_plus_p1':sum(success),'single_instance_abort0':None if fed is None else max(0.,1-fed[0].sum()),
                                            'single_instance_abort1':None if fed is None else max(0.,1-fed[1].sum()),
                                            'classical_TV0':None if fed is None else abort_tv(honest[0],fed[0]),
                                            'classical_TV1':None if fed is None else abort_tv(honest[1],fed[1]),
                                            'interpretation':'explicit attainable strategy under specified access'})
                    if alpha in ALPHA_TARGET:
                        target,bind_bound,leak_bound=ALPHA_TARGET[alpha]
                        flags={'honesty':min(result['honest'])>=1-alpha-TOL,
                               'crossed_rejection':max(result['crossed'])<=alpha+TOL,
                               'binding':result['binding']<=bind_bound+TOL,
                               'hiding_upper_bound':leak['upper_advantage']<=leak_bound+TOL,
                               'positive_work':min(W)>1e-12,'positive_open_delay':schedule.t_open>0.,
                               'verified_budget':budgets[key] is not None}
                        feasible.append({'record_type':'budget_tradeoff',**row,'target':target,'passes_sampled_joint_targets':all(flags.values()),
                                         'failure_modes':[s for s,v in flags.items() if not v]})
    # A two-hypothesis sequential diagnostic is evaluated against a concrete delayed policy as well.
    cases=[(v,d,t) for v,d,t in product(verifiers,range(2),(0.,.01)) if v.name in ('local_energy','joint_plus_m')]
    for verifier,d,t in cases:
        i=ts.index(t)
        h,c,late=(readout_distribution(tape,verifier,d,strategy)[i] for strategy in ('honest','crossed','delayed_local_measurement'))
        for alpha in TARGETS:
            seed=SEED+1000*list(REFERENCES).index(tag)+len(verifier_rows)%997
            fit=sprt(h,c,alpha,args.sprt_trials,args.sprt_cap,seed)
            delayed=sprt_trial(late,likelihood(h,c),args.sprt_trials,args.sprt_cap,fit['boundary'],np.random.default_rng(seed+100000))
            trials=args.sprt_trials
            events=round(trials*delayed['accepted'])
            interval=[float(beta.ppf(.025,events,trials-events+1)) if events else 0.,
                      float(beta.ppf(.975,events+1,trials-events)) if events<trials else 1.]
            leak=leakage_before(bank[verifier.name],ht,t,None,args.sprt_cap)
            verifier_rows.append({'config':tag,'variant':'unrestricted','verifier':verifier.name,'Jt_B':t,'declared_bit':d,
                                  'decision_type':'crossed_calibrated_SPRT','target_each_error':alpha,
                                  'maximum_instances':args.sprt_cap,'delayed_attack_accept':delayed['accepted'],
                                  'delayed_attack_accept_exact_binomial_95_CI':interval,
                                  'delayed_mean_instances':delayed['mean'],'instances':args.sprt_cap,**fit,**leak})
    return {'timing_constraints':timelines,'adversarial_optimization':attacks,'verification_errors':verifier_rows,
            'hiding_binding_tradeoff':hiding+feasible,
            'feasible_regions':feasible}


def pareto(rows):
    groups={}
    for row in rows:
        row['pareto']=False
        groups.setdefault((row['config'],row['variant'],row['target']),[]).append(row)
    for group in groups.values():
        frontier=[]
        for row in sorted(group,key=lambda x:x['upper_advantage']):
            x=np.array([-row['upper_advantage'],-row['epsilon_bind_tested'],row['TV_attack_min'],row['min_W'],-np.log1p(row['instances'])])
            if frontier:
                W=np.asarray([w for _,w in frontier])
                if np.any(((W>=x-1e-12).all(axis=1))&((W>x+1e-12).any(axis=1))):
                    continue
                obsolete=(x>=W-1e-12).all(axis=1)&(x>W+1e-12).any(axis=1)
                for (other,_),remove in zip(frontier,obsolete):
                    if remove:
                        other['pareto']=False
                frontier=[pair for pair,remove in zip(frontier,obsolete) if not remove]
            row['pareto']=True
            frontier.append((row,x))


def limited_robustness(baseline,meta,weights,args):
    tag='B'
    config,record,meter,shifted,verifiers=baseline
    times=[0.,.002,.008,.01]
    selected={'local_energy','joint_plus_m'}
    baseline_verifiers=[v for v in verifiers if v.name in selected]
    tape,states,_=build_tape(config,record,meter,np.asarray(times))
    data=family_probabilities(config,record,meter,tape,states,times,.01,.002,tuple(record[f'angle{d}'] for d in range(2)),baseline_verifiers)
    rules={}
    for name,items in data.items():
        h,c=tuple(v[0] for v in items),tuple(v[1] for v in items)
        for alpha in ALPHA_TARGET:
            budget=crossed_budget(h,c,alpha,args.instance_cap)
            n=budget or args.instance_cap
            rules[name,alpha]=(budget,n,[decoder_for(x,y,n,alpha) for x,y in zip(h,c)])
    rows=[]
    for seed in (11,13,17,19):
        parts=build_parts(10,5,seed)
        for mu in (MU,.1):
            actual=configuration(parts,1.,mu)
            current=screen_one(parts,REFERENCES[tag][2],precompute(actual))
            shifted,_,_=local_terms(actual,meter,tag,tuple(parts.operators[current[f'A{d}']].matrix for d in range(2)))
            tape,states,_=build_tape(actual,current,meter,np.asarray(times))
            leakage_times=np.unique(np.r_[0.,np.arange(.0005,.0081,.0005),.008])
            freeze_angles=tuple(record[f'angle{d}'] for d in range(2))
            alternate=readouts(tag,actual,meter,shifted,meta,weights,tuple(current[f'angle{d}'] for d in range(2)))
            frozen=readouts(tag,actual,meter,shifted,meta,weights,freeze_angles)
            bank,_=hiding_bank(tag,actual,current,[v for v in frozen if v.name in selected],leakage_times,{})
            for mode,which in [('frozen',frozen),('honest_angle_recalibrated',alternate),('honest_crossed_decoder_reoptimized',alternate)]:
                shortlist=[v for v in which if v.name in selected]
                data=family_probabilities(actual,current,meter,tape,states,times,.01,.002,freeze_angles,shortlist)
                for verifier in shortlist:
                    name=verifier.name
                    hd=data[name];h,c=tuple(v[0] for v in hd),tuple(v[1] for v in hd)
                    policies=attack_set(name,hd,'unrestricted')
                    W=[]
                    for d in range(2):
                        ket=[(m,psi[:,-1:]) for m,psi in states[d,'honest']]
                        Bob=parts.operators[current[f'B{d}']].matrix
                        W.append(float(energy_expectation(actual.H_B,ket)[0]-energy_expectation(actual.H_B,rotated(ket,Bob,verifier.angles[d]))[0]))
                    invalid=[min(abort_tv(h[d],p[d]) for label,p in policies.items() if not legitimate(label,d)) for d in range(2)]
                    results={}
                    for alpha in ALPHA_TARGET:
                        budget,n,frozen_dec=rules[name,alpha]
                        result=score(h,c,policies,n,alpha,'unrestricted',name,
                                     frozen_dec if mode!='honest_crossed_decoder_reoptimized' else None)
                        leak=leakage_before(bank[name],leakage_times,.008,None,n)
                        tests={'honesty':min(result['honest'])>=1-alpha-TOL,'crossed_rejection':max(result['crossed'])<=alpha+TOL,
                               'binding':result['binding']<=alpha+TOL,'hiding_upper_bound':leak['upper_advantage']<=alpha+TOL,
                               'positive_work':min(W)>1e-12,'verified_budget':budget is not None}
                        results[alpha]=(n,result,leak,[key for key,value in tests.items() if not value])
                    n,result,leak,failed=results[.05]
                    n_B,result_B,leak_B,failed_B=results[.01]
                    rows.append({'config':'B','seed':seed,'mu':mu,'eta':1.,'Jt_B':.01,'slack':.002,'mode':mode,'verifier':name,
                                 'N':n,'min_W':min(W),'min_honest_accept':min(result['honest']),'max_crossed_accept':max(result['crossed']),
                                 'TV_attack_min':min(invalid),'epsilon_bind_tested':result['binding'],
                                 'passes_A':not failed,'passes_B':not failed_B,'failure_modes':failed,'failure_modes_B':failed_B,
                                 'instances_B':n_B,'min_honest_accept_B':min(result_B['honest']),
                                 'max_crossed_accept_B':max(result_B['crossed']),'epsilon_bind_tested_B':result_B['binding'],
                                 'achievable_advantage_B':leak_B['achievable_advantage'],'upper_advantage_B':leak_B['upper_advantage'],**leak})
    return rows


def summarize(rows,robust):
    feasible={}
    for mode in MODES:
        m=[r for r in rows if r['variant']==mode]
        feasible[mode]={target:sum(r['passes_sampled_joint_targets'] for r in m if r['target']==target)
                        for target,_,_ in ALPHA_TARGET.values()}
        feasible[mode]['best_positive_open_binding_with_work']=min((r['epsilon_bind_tested'] for r in m
                                                                    if r['Jt_open']>0 and r['min_W']>1e-12),default=None)
        feasible[mode]['by_config']={tag:{target:sum(r['passes_sampled_joint_targets'] for r in m
                                                   if r['config']==tag and r['target']==target)
                                        for target,_,_ in ALPHA_TARGET.values()} for tag in REFERENCES}
    heldout={}
    for mode in sorted({r['mode'] for r in robust}):
        for verifier in sorted({r['verifier'] for r in robust}):
            chosen=[r for r in robust if r['mode']==mode and r['verifier']==verifier]
            summary={}
            for col in ('min_W','TV_attack_min','achievable_advantage','epsilon_bind_tested'):
                x=[r[col] for r in chosen]
                summary[col]={'median':float(np.median(x)),'IQR':np.quantile(x,[.25,.75]).tolist(),
                              'min':float(min(x)),'max':float(max(x))}
            summary['fraction_A']=sum(r['passes_A'] for r in chosen)/len(chosen)
            summary['fraction_B']=sum(r['passes_B'] for r in chosen)/len(chosen)
            heldout[f'{mode}/{verifier}']=summary
    return feasible,heldout


def select_examples(feasible):
    examples={}
    def select(mode,readout,t,slack=0.):
        return next(r for r in feasible if r['config']=='B' and r['variant']==mode and r['verifier']==readout and
                    r['Jt_B']==t and r['slack']==slack and r['latency']==0. and r['target']=='A_moderate')
    for mode in MODES:
        examples[mode]=select(mode,'joint_plus_m',0.)
    examples['early_m_only']=select('early_message','outcome_only',.01)
    examples['early_late_local']=select('early_message','joint_plus_m',.01,.002)
    examples['early_fabricated_joint']=select('early_message','full_joint',.5,.05)
    examples['unrestricted_m_only']=select('unrestricted','outcome_only',0.)
    examples['unrestricted_augmented_zero_rotation']=select('unrestricted','joint_plus_m_zero_QET',0.)
    examples['unrestricted_energy_zero_rotation']=select('unrestricted','energy_zero_QET',0.)
    examples['B_energy_positive_delay']=select('unrestricted','local_energy',.002)
    examples['B_coherent_positive_delay']=select('timed_coherent_pulse','joint_plus_m',.01,.002)
    examples['B_augmented_positive_delay']=select('unrestricted','joint_plus_m',.01,.002)
    return examples


def write_report(path,metadata):
    counts=metadata['feasibility']; examples=metadata['examples']
    m=examples['early_m_only']; q=examples['B_augmented_positive_delay']; energy=examples['B_energy_positive_delay']
    pulse=examples['B_coherent_positive_delay']; early=examples['early_late_local']
    m0=examples['unrestricted_m_only']; active=examples['unrestricted']
    zero=examples['unrestricted_augmented_zero_rotation']; energy_zero=examples['unrestricted_energy_zero_rotation']
    robust=metadata['heldout']['honest_crossed_decoder_reoptimized/joint_plus_m']
    fabricated=examples['early_fabricated_joint']
    report=f'''# Experiment 007 — Timing-constrained QET commitment

## Protocol and clocks

The reference Hamiltonian uses `J={metadata['J']:g}`, `η={metadata['eta']:g}`, `μ={metadata['mu']:.16g}`, and identical left/right disorder draws from seed {metadata['seed']}. Configuration A has {metadata['sides']['A']} Majoranas per side. B and C have {metadata['sides']['B']} and {metadata['sides']['C']} per side. In `A₀/A₁/B₀/B₁` order, their archived observables are `{metadata['operator_IDs']['A']}`, `{metadata['operator_IDs']['B']}`, and `{metadata['operator_IDs']['C']}`. Configuration B is the anticommuting candidate. C supplies the commuting control.

The verifier uses the even Majorana algebra needed for its selected readout and both public Bob controls. Alice controls the original left partition and can retain a private ancilla unless the variant explicitly requires external dephasing. A simulator carries out the specified common evolution `exp(-iHt/ℏ)`. The Hamiltonian is fixed by the preparation, and physical work is the difference of energy expectations before and after Bob's operation. The final spectral measurement supplies a single verification record per independently prepared instance.

For an honest measurement of bit `b`, the unnormalized branch immediately before Bob's operation is `ψ_m = exp(-iH(t_B−t_A)/ℏ) (I + m A_b) ψ_ground / 2`, up to the common phase accumulated before measurement. For declared bit `d`, Bob uses `U_d(m) = cos(θ_d) I − i m sin(θ_d) B_d` with the archived honest-calibrated angle. Given spectral projector `Π_y`, the single-copy joint probability is `||Π_y U_d(m) ψ_m||²`. The energy-only rule sums over `m`. The fixed-size crossed decoder counts membership in the event `P_honest(y) > P_crossed(y)` on the selected alphabet and randomizes at its binomial threshold. Cheating strategies can change the branch and the announced sign together, subject to the variant's immutable record and abort rule.

Times in the tables are `Jt/ℏ`. Preparation is at -0.01 and commitment initiation at 0 in these units. The honest instrument measures at 0. In the early-message variant Alice sends a classical outcome at 0. It arrives after the chosen latency and must be received by the separate commitment receipt deadline. Alice declares the bit at `t_open`. Bob receives it at `t_open + latency`, then applies his conditional unitary at `t_B`. Final spectral verification is idealized as immediate after that operation and checked against a separately represented deadline. Alice knows her basis and private outcomes at measurement and Bob learns only messages that have arrived. Equal clock readings at zero are ordered protocol events. All laboratory distances and propagation times are parameters. A usable slack `Δ(Jt)` allows `L ≤ cℏ Δ(Jt)/J` for a one-way light signal, before processing time.

In the unrestricted variant there is no early record. In the early-message variant the message is immutable but its claimed origin is unaudited. A preselected classical sign, late basis choice, ancilla readout, relabeling and abort are tested as separate strategies. In the instrument-free timing variant an irreversible random-outcome instrument with Kraus operators `I/√2` satisfies a timing trigger and leaves the physical state undisturbed. In the coherent-pulse variant the timing mechanism forces a local coupling with an outcome ancilla. Alice can retain the quantum ancilla and attempt a local inverse at opening. The certified variant additionally logs the actual projective basis in a private authenticated record and checks it at opening. Any restriction on reopening there comes from that record and external dephasing.

## Delayed choices and causality

The ground is stationary up to a phase. For an Alice projective measurement on the freely evolved ground followed by the same Bob unitary, the conditional state and verification law depend on `t_B - t_A`. Absolute waiting alone cannot replace elapsed time after measurement. Independent matrix-exponential checks gave a maximum residual of {max(c.get('direct_absolute_vs_elapsed',0.) for c in metadata['validation'].values()):.3g}. Delaying measurement to `t_A = t_B` reproduces the zero-wait state even along the long-delay map. Zero-delay coherent erase-and-choose also reproduces both honest openings.

The event graph has two sites with an Alice and Bob agent per site. Independent local challenges cannot influence the opposite response before one-way transit. Each honest agent can respond to its local challenge and exchange opening information after the transit time. Delayed strategies can depend on local challenges and pre-shared randomness or entanglement at commitment, and on remote challenges once they become available. A challenge-response law that binds these events to the simulated QET instrument remains to be specified. The Hamiltonian includes explicit left-right interactions. Implementing its dynamics in separated laboratories would require a physical interaction channel and an independently justified bound on its causal influence. The event graph is a light-cone feasibility check on a hypothetical arrangement. [Kent, Summoning, No-Signaling and Relativistic Bit Commitments](https://arxiv.org/abs/1804.05246)

## Decisions, hiding, and tested binding

For each declaration, a public single-copy likelihood region is converted to an exact binomial count rule. Its randomized boundary is calibrated to a specified honest acceptance probability. Runs with an abort in any copy count as failures. The binding metric maximizes the sum of opening probabilities of the same initial strategy. Its values are achievable lower bounds except where the model provides an explicit upper bound. The single-copy minimax LP optimizes classical decoders over the tested family. For a verifier using only immutable `m`, the diagonal-effect optimization has an exact attained bound over arbitrary classical transcripts, including transcripts selected with entanglement. In the certified regime the authenticated label bounds the opening sum by one.

An unaudited classical deadline leaves Alice free to send a fabricated sign and defer her basis choice. One invalid opening is within TV {early['TV_attack_min']:.6g} of B's honest joint record at verification 0.01 and opening 0.008 with an early message. The outcome-only count decision can force a sender to choose a transcript compatible with one bit, even when the sender has never measured. Its exact optimum opening sum is {m['rigorous_sum_bound_under_model']:.6g} in the example at `Jt_B=0.01`. That immutable transcript itself has honest single-copy distance {m['D_single_max']:.6g} and yields achievable guessing advantage {m['achievable_advantage']:.6g} over 1/2 at the checked {m['instances']:,} instances. A classical deadline therefore fails to certify when or in which basis Alice measured and gives no sampled binding-and-hiding operating point.

With B's joint spectrum at verification 0.5 and opening 0.45, the strategy `{fabricated['worst_shared_strategy']}` has opening probabilities {fabricated['alternative_accept0']:.6g} and {fabricated['alternative_accept1']:.6g} at {fabricated['instances']:,} instances. This uses the same immutable early message for both declarations and demonstrates late basis choice against an energy-spectrum verifier.

At verification 0.01 and opening 0.008, B's outcome-augmented rule gives tested violation {q['epsilon_bind_tested']:.6g} with unrestricted choice and {pulse['epsilon_bind_tested']:.6g} with a timed coherent pulse. Both numbers exceed the 0.05 target. The unrestricted leakage interval is [{q['achievable_advantage']:.6g}, {q['upper_advantage']:.6g}] at {q['instances']:,} instances. For B's local energy readout at `Jt_B=0.002`, the checked count is {energy['instances']:,} and the closest tested strategy has TV {energy['TV_attack_min']:.6g}. The verification can cost hundreds of thousands of preparations even for the easier crossed comparison. The achievable and upper guessing advantages at that budget are {energy['achievable_advantage']:.6g} and {energy['upper_advantage']:.6g}.

At zero delay, minimum honest-versus-crossed TV across B's declarations is {m0['TV_cross_min']:.6g} for the outcome alone, {zero['TV_cross_min']:.6g} for the outcome and joint spectrum with Bob's rotation set to zero, and {active['TV_cross_min']:.6g} for the joint record with QET. The rotation raises joint-record TV for declaration 0 by {active['TV_cross0']-zero['TV_cross0']:.6g}. Energy alone with the rotation set to zero gives TV {energy_zero['TV_cross_min']:.3g}. The QET rotation creates a measurable energy signal, with most crossed discrimination in the augmented record already present in the transcript. The unrestricted delayed strategy still reproduces the honest distribution at zero delay for both declarations.

The hiding calculation uses complete even algebras on the declared accessible regions. After an early outcome arrives it uses the block-diagonal classical-quantum state with the public message. The maximum is taken over the sampled pre-opening interval. Additive and fidelity product bounds refer to independently prepared instances encoding the same bit. A separate independent-measurement attack, and exact small tensor powers when tractable, are reported. These are passive snapshot calculations. An adaptive Bob can change the dynamics and is outside this calculation.

The two-hypothesis SPRT includes independent fixed-cap evaluations against an explicitly simulated delayed strategy. It uses {metadata['SPRT_trials']} trials per tested hypothesis and a cap of {metadata['SPRT_cap']:,} independent preparations per run. The CSV reports mean instance use, the cap, and 95% binomial intervals for simulated acceptance errors. The fixed-count probabilities are exact within numerical precision for the specified IID model. A missing crossed budget means the selected count test could not meet both crossed error constraints within the {metadata['verification_instance_cap']:,}-preparation cap. The SPRT calibration only covers the specified honest-versus-crossed hypotheses. The strategy table reports finite-family attack results, and its one-copy minimax and transcript bounds have the corresponding restricted domains.

### Positive-delay points satisfying the sampled targets

| Variant | A | B |
|---|---:|---:|
'''
    for mode,values in counts.items():
        report+=f"| {mode} | {values['A_moderate']} | {values['B_stronger']} |\n"
    report+=f'''
The Pareto and feasibility tables pair each verifier with the hiding algebra it needs. The 0.95/0.99 targets also require checked crossed rejection and positive work. Every passing certified point relies on external irreversible basis certification. A tighter verification deadline rejects the scheduled observation, and added deadline slack preserves the results at fixed operation time under the immediate-readout idealization.

The limited held-out check uses four independent disorder seeds at two coupling strengths for B. Frozen, honest-angle-only, and honest/crossed decoder calibrations share the reference budget for each target. Honest and crossed calibration data are used to set the decoder and attacks are evaluated separately. With the joint-plus-outcome decoder reoptimized in each held-out case, the median minimum work is {robust['min_W']['median']:.6g} and the median tested binding violation is {robust['epsilon_bind_tested']['median']:.6g}. The passing fractions are {robust['fraction_A']:.0%} and {robust['fraction_B']:.0%} for Targets A and B. The metadata contains the interquartile ranges and extrema of work, adversarial TV, accumulated leakage, and violation for all calibration modes.

## Research implication

These simulations characterize timing-sensitive verification, passive leakage, and attacks on proposed commitments. The externally certified cases illustrate conditional timed commitment in the model. An implementable primitive would also need a physical instrument and authenticated record with the stated guarantees. The QET record needs Alice's opening message and supplies no autonomous release of a secret. State preparation fixes the Hamiltonian, the lab schedule would need to govern its run time, and the recorded leakage shows that Bob can sometimes learn the bit before opening. Revivals and time-translation of the measurement separate the modeled extraction clock from a unique wall-clock deadline. Bob's ability to simulate or accelerate the evolution is left unrestricted. A dedicated autonomous release design would encode a secret at preparation and specify a readout that requires no further Alice message. A computational puzzle would additionally need a separately justified hardness or sequentiality lower bound. The standard quantum bit-commitment impossibility results remain relevant without additional physical assumptions. [Mayers](https://arxiv.org/abs/quant-ph/9605044), [Lo and Chau](https://arxiv.org/abs/quant-ph/9711065)

Retain the model as a study of QET-based verification and its limits. If timed commitment is pursued, test a separately enforceable physical primitive, such as an independently characterized storage or authenticated timing constraint, and verify it against the composite attacks at the full instance budget.

## Reproduction

Run `python -m experiments.experiment_007_timing_constraints` from the repository root with its numerical dependencies available. Use `python -m unittest discover -v` for the scientific regression tests. The metadata records the archived reference settings, timing grids, tolerances, seeds, resource caps, and residuals.
'''
    path.write_text(report,encoding='utf-8')


def run(args):
    started=perf_counter();args.output_dir.mkdir(parents=True,exist_ok=True)
    reference,weights=archived()
    data={};checks={};baseline={};cache={}
    pairs=attack_grid()
    for tag,(n,a,names) in REFERENCES.items():
        print(f'Reference {tag}: archived validation and delayed-choice map',flush=True)
        if n not in cache:
            parts=build_parts(n,a)
            cache[n]=(configuration(parts),JointBasis.build(parts))
        config,meter=cache[n]
        record=screen_one(config.parts,names,precompute(config))
        archived_angles=reference[tag]['energy_angles']
        residuals={'archived_angles':max(abs(record[f'angle{d}']-archived_angles[d]) for d in range(2)),**config.checks}
        for d in range(2):
            record[f'angle{d}']=archived_angles[d]
        shifted,_,more=local_terms(config,meter,tag,tuple(config.parts.operators[record[f'A{d}']].matrix for d in range(2)))
        merge(residuals,**more)
        verifiers=readouts(tag,config,meter,shifted,reference,weights)
        reference_validations(tag,config,record,meter,shifted,verifiers,residuals)
        measured=timing_map(tag,config,record,meter,shifted,pairs,residuals)
        data.setdefault('delayed_measurement_map',[]).extend(measured)
        print(f'Reference {tag}: {len(measured)} timing rows, testing shared strategies and budgets',flush=True)
        for name,rows in temporal_tables(tag,config,record,meter,shifted,verifiers,args,residuals).items():
            data.setdefault(name,[]).extend(rows)
        check_residuals(residuals,TOL)
        checks[tag]=residuals
        baseline[tag]=(config,record,meter,shifted,verifiers)
    before_robust=perf_counter()-started
    events,data['causal_events']=causal_graph(.01)
    pareto(data['feasible_regions'])
    print('Reference validations passed. Starting limited held-out checks.',flush=True)
    data['robustness']=limited_robustness(baseline['B'],reference,weights,args)
    feasible,heldout=summarize(data['feasible_regions'],data['robustness'])
    examples=select_examples(data['feasible_regions'])
    for name,rows in data.items():
        write(args.output_dir,name,rows)
    from experiments.plot_experiment_007 import plots
    figures=plots(args.output_dir,data,events)
    metadata={'revision':repository_commit(),'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,
              'runtime_seconds':perf_counter()-started,'reference_stages_seconds':before_robust,'validation':checks,
              'initial_state':'unique ground state','units':'Jt/ℏ','seed':7,'SPRT_seed':SEED,'matrix_tolerance':TOL,
              'matplotlib':platform_version('matplotlib'),'archived_energy_angles':{tag:reference[tag]['energy_angles'] for tag in REFERENCES},
              'archived_local_pair_indices':{tag:reference[tag]['best_TV_region'] for tag in REFERENCES},
              'archived_covariance_weights':{tag:[weights[tag,d] for d in range(2)] for tag in REFERENCES},
              'sides':{tag:n for tag,(n,_,_) in REFERENCES.items()},'operator_IDs':{tag:'/'.join(names) for tag,(_,_,names) in REFERENCES.items()},
              'eta':1.,'mu':MU,'J':1.,'SPRT_trials':args.sprt_trials,'SPRT_cap':args.sprt_cap,'verification_instance_cap':args.instance_cap,
              'parameter_grid':{'initial_map_rows':len(pairs),'verification_Jt':STAT_TIMES,'slack_Jt':SLACKS,'latencies_JL_over_hbar_c':LATENCIES,
                                'deadline_margins_Jt':[-.002,0.,.002],
                                'hiding_times_Jt':prefix_grids()[1].tolist(),'target_each_error':TARGETS},
              'attack_limit':'Shared finite commitment family, bit-conditional opening, all aborts fail. Pre-shared entanglement is permitted in abstract causal graph. No general spacetime embedding or adaptive Bob simulation.',
              'decision_method':'Same classical alphabet under fixed readout. Exact binomial likelihood-event tails with randomized threshold. One-copy classical minimax LP and exact diagonal transcript bound where applicable.',
              'robustness_scope':'Four independent seeds, two couplings at eta=1 for B. Attack evaluation was separate from honest/crossed calibration.',
              'feasibility':feasible,'heldout':heldout,'examples':examples,'figures':figures,'row_counts':{k:len(v) for k,v in data.items()}}
    (args.output_dir/'experiment_007_metadata.json').write_text(json.dumps(metadata,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    write_report(args.output_dir/'experiment_007_report.md',metadata)
    return metadata


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    parser.add_argument('--instance-cap',type=int,default=2_000_000)
    parser.add_argument('--sprt-cap',type=int,default=4000)
    parser.add_argument('--sprt-trials',type=int,default=256)
    args=parser.parse_args()
    if min(args.instance_cap,args.sprt_cap,args.sprt_trials)<1:
        parser.error('Instance budgets must be positive')
    result=run(args)
    print(f'Experiment 007 completed in {result["runtime_seconds"]:.1f} seconds')


if __name__=='__main__':
    main()
