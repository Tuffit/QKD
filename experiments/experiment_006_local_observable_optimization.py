"""Local pairing-energy witnesses, verification statistics, and hiding tradeoffs."""

import argparse
import csv
from itertools import chain, product
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, time_grid, write_csv
from experiments.experiment_004_dynamics import merge
from experiments.experiment_004_static import BASELINE, MU, build_parts, configuration, precompute, screen_one
from experiments.experiment_006_measurements import JointBasis, angle_distribution, energy_expectation, local_terms, projection, rotated
from experiments.experiment_006_optimization import (
    Verifier, build_tape, calibrate_angles, calibrate_weights, choices, evaluation, region_screen, subsets,
)
from experiments.experiment_006_statistics import (
    ERROR_TARGETS, TOL, covariance_solution, leakage_bounds, moments, sample_requirements, sprt, tv,
)


REFERENCES = {'A':(8,4,BASELINE), 'B':(10,5,('q1234','b03','b56','q5679')),
              'C':(10,5,('q0123','b03','b58','q5679'))}
RESULTS = ROOT/'results'
THRESHOLDS=(1e-4,1e-3,1e-2,5e-2)
SEEDS=(7,11,13,17,19)
MUS=(.05,.07,MU,.1,.125)
ETAS=(.9,1.)
RESOURCE_TIMES=(0.,.0005,.002,.006,.01,.1,.95)


def dump(directory,name,rows):
    fields=tuple(dict.fromkeys(k for row in rows for k in row))
    def encode(row):
        return {k:json.dumps(v,separators=(',',':'),allow_nan=False) if isinstance(v,(list,dict,tuple)) else v for k,v in row.items()}
    write_csv(directory/f'experiment_006_{name}.csv',fields or ('config',),(encode(row) for row in rows))


def grid():
    segments=[(0,2,.01),(2,20,.1),(0,.2,.002),(0,.002,.0001),(.9,1.1,.002),(1.7,1.95,.005)]
    with (RESULTS/'experiment_002_discrimination_intervals.csv').open(newline='',encoding='utf-8') as file:
        segments.extend((float(row['start_Jt']),float(row['end_Jt']),.25) for row in csv.DictReader(file)
                        if row['criterion']=='W_signs' and float(row['start_Jt'])>20.)
    primary=time_grid(segments)
    log=np.geomspace(1e-6,.1,61)
    return primary,log,np.unique(np.r_[primary,log])


def regress(tag,record,tape,times):
    checks={}
    if tag=='A':
        verification=json.loads((RESULTS/'experiment_001.json').read_text(encoding='utf-8'))['verification']
        with (RESULTS/'experiment_002_temporal_verification.csv').open(newline='',encoding='utf-8') as stream:
            archive={(float(r['Jt']),r['strategy']):r for r in csv.DictReader(stream)}
        for d in range(2):
            for b,label in ((d,'honest'),(1-d,'crossed')):
                p=tape[d][label]['E_post']
                merge(checks, experiment_001_final_energy=abs(p[0]-verification['final_shifted_bob_energy'][b][d]),
                      experiment_001_angle=abs(record[f'angle{d}']-verification['theta_radians_by_declared_bit'][d]))
                label=f'honest_{d}' if b==d else f'crossed_{b}_to_{d}'
                times_to_check=(0.,.01,.95,1.,5.,20.,50.)
                for t in times_to_check:
                    i=int(np.searchsorted(times,t))
                    if i<len(times) and times[i]==t:
                        merge(checks,experiment_002_final_energy=abs(p[i]-float(archive[t,label]['E_post'])))
    else:
        with (RESULTS/'experiment_004_shortlisted_candidates.csv').open(newline='',encoding='utf-8') as stream:
            row=next(r for r in csv.DictReader(stream) if r['candidate']==record['candidate'])
        for d in range(2):
            merge(checks,experiment_004_angle=abs(record[f'angle{d}']-float(row[f'angle{d}'])))
            for b,label in ((d,'honest'),(1-d,'crossed')):
                merge(checks,experiment_004_final_energy=abs(tape[d][label]['E_post'][0]-float(row[f'E{b}{d}'])))
    check_residuals(checks,TOL)
    return checks


def time_reoptimization(tag,tape,shifted,times,regions):
    rows=[]
    for indices,d,i in product(regions,range(2),range(len(times))):
        region=shifted[:,indices]
        h,c=(tape[d][s]['p'][i].sum(axis=0) for s in ('honest','crossed'))
        (mh,ch),(mc,cc)=moments(h,region),moments(c,region)
        cov=(ch+cc)/2
        w,S,audit=covariance_solution(mh-mc,cov)
        rows.append({'config':tag,'Jt':times[i],'support':list(indices),'declared_bit':d,
                     'method':'idealized_time_reoptimized','weights':w.tolist(),'SNR':S,'single_channel_upper':S,
                     'delta_mu':(mh-mc).tolist(),'pooled_covariance':cov.tolist(),**audit})
    return rows


def with_angle_energy(row,tape,shifted):
    d=row['declared_bit']
    h,c=(tape[d][name] for name in ('honest','crossed'))
    energy=shifted.sum(axis=1)
    row['honest_physical_W']=float(h['E_pre'][0]-angle_distribution(h['table'][:,:1],row['theta'],row['outcome_independent'])[0].sum(axis=0)@energy)
    row['crossed_physical_W']=float(c['E_pre'][0]-angle_distribution(c['table'][:,:1],row['theta'],row['outcome_independent'])[0].sum(axis=0)@energy)
    return row


def analyze_reference(tag,config,record,meter,times,primary,log,args):
    angles=(record['angle0'],record['angle1'])
    alice=tuple(config.parts.operators[record[f'A{i}']].matrix for i in range(2))
    shifted, terms, checks=local_terms(config,meter,tag,alice)
    tape,states,diagnostics=build_tape(config,record,meter,times)
    merge(checks,**diagnostics,**regress(tag,record,tape,times))
    levels=shifted.sum(axis=1)
    for d,strategy in product(range(2),('honest','crossed')):
        data=tape[d][strategy]
        merge(checks,H_B_exact_mean=np.max(abs(data['p'].sum(axis=1)@levels-data['E_post'])),
              H_B_exact_pre_mean=np.max(abs(data['table'][0].sum(axis=1)@levels-data['E_pre'])))
    cache={}
    detail=list(terms)
    regions,joint,more=region_screen(tag,config,record,tape,states,meter,shifted,detail,cache)
    merge(checks,**more)
    best_tv=tuple(max(regions,key=lambda r:(r['TV_min'],-r['paired_majoranas']))['support'])
    best_snr=tuple(max(regions,key=lambda r:(r['S_min'],-r['paired_majoranas']))['support'])
    full=tuple(range(len(meter.operators)))
    local_cov,weights,more=calibrate_weights(tag,config,tape,meter,shifted,sorted({full,best_tv,best_snr}))
    merge(checks,**more)
    readout=projection(meter.signs,shifted,best_tv)
    angle_rows,optimized=calibrate_angles(tag,tape,(readout,readout),angles,args.angle_points)
    for row in angle_rows:
        with_angle_energy(row,tape,shifted)
    verifiers=choices(tape,regions,weights,meter,shifted,angles,optimized)
    temporal,tradeoff,hide,experiments,alternatives=evaluation(tag,config,record,states,tape,meter,shifted,times,
                                                               primary,log,verifiers,cache,checks)
    # Export exact shortlisted outcome records at selected times, including classical m.
    for verifier in verifiers:
        for d,t in product(range(2),RESOURCE_TIMES):
            i=int(np.searchsorted(times,t))
            ro=verifier.readouts[d]
            for strategy,data in tape[d].items():
                p=ro.apply(angle_distribution(data['table'][:,i:i+1],verifier.angles[d],verifier.outcome_independent)[0])
                joint.append({'config':tag,'Jt':t,'declared_bit':d,'strategy':strategy,'measurement':verifier.name,
                              'support':list(ro.indices),'physical_sites':[config.parts.a+j for j in ro.indices],
                              'levels':ro.levels.tolist(),'joint_m_minus_plus':p.tolist(),'public_theta':verifier.angles[d]})
    chosen=next(v for v in verifiers if v.name=='best_TV_subset')
    public=[experiments[chosen.name,d] for d in range(2)]
    fixed={'indices':list(chosen.readouts[0].indices),'weights':list(chosen.readouts[0].weights),
           'angles':list(chosen.angles),'likelihood_rules':[(x['p'][0]>x['q'][0]).tolist() for x in public]}
    means=[float(tape[d]['honest']['E_post'][0]) for d in range(2)]
    summary={'candidate':record['candidate'],'n':config.parts.n,'best_TV_region':list(best_tv),'best_SNR_region':list(best_snr),
             'energy_angles':angles,'calibrated_angles':optimized,'honest_final_energy_zero':means,'fixed_transfer':fixed,
             'exact_match_strategies_at_zero':{str(d):experiments['full_joint_plus_m',d]['matches_at_zero'] for d in range(2)},
             'max_residuals':checks}
    return ({'local_terms':detail[len(terms):],'region_scan':regions,'covariance_optimization':local_cov+time_reoptimization(tag,tape,shifted,times,sorted({full,best_tv,best_snr})),
             'joint_distributions':joint+alternatives,'angle_optimization':angle_rows,'temporal_verification':temporal,
             'consistent_access_hiding':hide,'tradeoff_pareto':tradeoff},experiments,summary)


def front(rows):
    for access in ('fixed_physical','trusted_interface'):
        for tag in REFERENCES:
            ordered=sorted((r for r in rows if r['config']==tag and r['access']==access),key=lambda r:r['L_sampled'])
            values=[]
            tol=1e-12
            for row in ordered:
                score=np.asarray([-row['L_sampled'],row['V_min'],-row['accessible_majoranas'],
                                  -row['measurement_cost_pair_terms'],row['W_honest_min']])
                row['pareto']=True
                if values:
                    current=np.asarray([v for _,v in values])
                    if np.any(((current>=score-tol).all(axis=1))&((current>score+tol).any(axis=1))):
                        row['pareto']=False
                        continue
                    dominated=(score>=current-tol).all(axis=1)&(score>current+tol).any(axis=1)
                    for (old,_),loses in zip(values,dominated):
                        if loses:
                            old['pareto']=False
                    values=[v for v,loses in zip(values,dominated) if not loses]
                values.append((row,score))
    result={}
    for tag in REFERENCES:
        for access,threshold in product(('fixed_physical','trusted_interface'),THRESHOLDS):
            inside=[r for r in rows if r['config']==tag and r['access']==access and r['L_sampled']<=threshold]
            def choose(eligible):
                return max(eligible,key=lambda r:(r['V_min'],-r['measurement_cost_pair_terms'],-r['L_sampled']),default=None)
            result[f'{tag}/{access}/{threshold}']={'best_any':choose(inside),
                                                  'best_useful_positive_time':choose([r for r in inside if r['useful_extraction'] and r['Jt']>0])}
    return result


def resource_budgets(tag,experiments,times,args):
    fixed,sequential,accumulated=[],[],[]
    def leakage(item,public,i,N,budget,phase):
        if N is None:
            return
        H=public['H']
        # Disjoint commitments give equal states at zero. The trivial algebra
        # of an outcome-only opening gives equal states at every delay.
        D,F,p0,p1=(0.,1.,.5,.5) if times[i]==0 or public['empty_access'] else (H['D'][i],H['F'][i],H['p0'][i],H['p1'][i])
        accumulated.append({**item,'instances':N,'budget_method':budget,'phase':phase,'D_single':D,'F_squared_single':F,
                            'same_secret_IID':True,**leakage_bounds(D,F,p0,p1,N)})
    for (verifier,d),public in experiments.items():
        for t,target in product(RESOURCE_TIMES,ERROR_TARGETS):
            i=int(np.searchsorted(times,t))
            p,q=(public[k][i] for k in ('p','q'))
            label={'config':tag,'verifier':verifier,'declared_bit':d,'Jt':t,'target':target}
            if tv(p,q) <= 1e-12:
                estimate={'target':target,'TV':float(tv(p,q)), 'Chernoff':0.,'unresolved_at_1e-12':True,
                          'binary_LR_feasible_N':None,'chernoff_sufficient_each_error_N':None}
            else:
                estimate=sample_requirements(p,q,public['levels'],target)
            fixed.append({**label,**estimate})
            for kind in ('binary_LR_feasible_N','chernoff_sufficient_each_error_N'):
                leakage(label,public,i,estimate[kind],kind,'fixed_sample')
            if verifier in ('best_TV_subset','full_joint_plus_m') and t in (0.,.01):
                identifier=18071+1000*list(REFERENCES).index(tag)+len(sequential)
                s=sprt(p,q,target,args.sprt_trials,args.sprt_cap,identifier)
                sequential.append({**label,**s,'fixed_exact_binary_N':estimate.get('binary_LR_feasible_N'),
                                   'fixed_gaussian_LR_N':estimate.get('gaussian_LR_N')})
                leakage(label,public,i,args.sprt_cap,'maximum_prepared_instances','SPRT')
    return fixed,sequential,accumulated


TRANSFER_FIELDS=('config','seed','eta','mu','mode','status','support','weights','angles','decision_rule_H_bins',
                 'energy_support_majoranas','paired_readout_is_full_H_B','TV0','TV1','V_min','W0','W1','W_min',
                 'false_accept0','false_accept1','false_reject0','false_reject1','meets_V_0p001_AND_W_positive','configuration_s')


def transfer_fit(tag,config,record,meter,tape,states,shifted,frozen,points):
    indices=tuple(frozen['indices'])
    fixed=projection(meter.signs,shifted,indices,frozen['weights'])
    new_angles=(record['angle0'],record['angle1'])
    frozen_rules=[np.asarray(mask,dtype=bool) for mask in frozen['likelihood_rules']]
    def expected(readout,d,theta,label):
        return readout.apply(angle_distribution(tape[d][label]['table'],theta)[0]).sum(axis=0)
    def evaluate(mode,readout,thetas,rules):
        row={'mode':mode,'status':'ok','support':[config.parts.a+i for i in readout.indices],
             'weights':list(readout.weights),'angles':list(thetas),'paired_readout_is_full_H_B':bool(config.eta==1. and len(readout.indices)==len(meter.operators) and np.allclose(readout.weights,1)),
             'energy_support_majoranas':list(config.energy_support)}
        fitted=[]
        for d in range(2):
            h,c=(expected(readout,d,thetas[d],s) for s in ('honest','crossed'))
            mask=h>c if rules is None else rules[d]
            if len(mask)!=len(h):
                raise ValueError('Frozen public bins did not retain their baseline labels')
            fitted.append(np.flatnonzero(mask).tolist())
            B=config.parts.operators[record[f'B{d}']].matrix
            branches=states[d,'honest']
            W=float(energy_expectation(config.H_B,branches)[0]-energy_expectation(config.H_B,rotated(branches,B,thetas[d]))[0])
            row.update({f'TV{d}':float(tv(h,c)),f'W{d}':W,f'false_accept{d}':float(c[mask].sum()),f'false_reject{d}':float(h[~mask].sum())})
        row.update(decision_rule_H_bins=fitted,V_min=min(row['TV0'],row['TV1']),W_min=min(row['W0'],row['W1']))
        row['meets_V_0p001_AND_W_positive']=row['V_min']>=.001 and row['W_min']>1e-12
        return row
    optimal=None
    grid=np.unique(np.r_[np.linspace(-np.pi/2,np.pi/2,points,endpoint=False),new_angles,0.])
    # An injective weighted sum preserves the full joint sign record. It attains
    # the best TV available to any weighted grouping on that support and angle.
    raw={d:[tuple(angle_distribution(tape[d][s]['table'],th)[0].sum(axis=0) for s in ('honest','crossed')) for th in grid]
         for d in range(2)}
    for candidate in subsets(len(meter.operators)):
        dyadic=2.**np.arange(len(candidate))
        for weights in (None,dyadic/np.linalg.norm(dyadic)):
            readout=projection(meter.signs,shifted,candidate,weights)
            scores=[[float(tv(readout.apply(h),readout.apply(c))) for h,c in raw[d]] for d in range(2)]
            winners=[int(np.argmax(v)) for v in scores]
            value=min(scores[d][i] for d,i in enumerate(winners))
            if optimal is None or value>optimal[0]+1e-14:
                optimal=(value,readout,[float(grid[i]) for i in winners])
    return [evaluate('frozen',fixed,frozen['angles'],frozen_rules),evaluate('honest_angle_calibrated',fixed,new_angles,frozen_rules),
            evaluate('instance_reoptimized_subset_angle_LR',optimal[1],optimal[2],None)]


def transfer(directory,summaries,meters,args):
    path=directory/'experiment_006_disorder_transfer.csv'
    checkpoint=directory/'experiment_006_transfer_checkpoint.json'
    settings=list(product(SEEDS,ETAS,MUS))[:args.transfer_configs]
    signature=json.loads(json.dumps({'protocols':{tag:s['fixed_transfer'] for tag,s in summaries.items()},
                                     'optimization_family':'uniform_or_injective_dyadic',
                                     'angle_points':args.transfer_angle_points,'settings':settings}))
    rows=[]
    if args.resume and path.exists():
        if not checkpoint.exists() or json.loads(checkpoint.read_text(encoding='utf-8'))!=signature:
            raise ValueError('Transfer checkpoint differs from the requested public protocol or budget')
        with path.open(newline='',encoding='utf-8') as handle:
            rows=list(csv.DictReader(handle))
    # A block is complete for a candidate only when all three modes (or a recorded failure) are present.
    def row_key(row):
        return str(row['config']),int(row['seed']),float(row['eta']),float(row['mu'])
    grouped={}
    for row in rows:
        grouped.setdefault(row_key(row),[]).append(row)
    completed={key for key,family in grouped.items() if len(family)==3 or (len(family)==1 and family[0]['status']!='ok')}
    rows=[row for row in rows if row_key(row) in completed]
    if args.resume and path.exists():
        write_csv(path,TRANSFER_FIELDS,rows)
    mode='a' if args.resume and path.exists() else 'w'
    checkpoint.write_text(json.dumps(signature,indent=2)+'\n',encoding='utf-8')
    cache={}
    with path.open(mode,newline='',encoding='utf-8') as handle:
        writer=csv.DictWriter(handle,fieldnames=TRANSFER_FIELDS)
        if mode=='w':
            writer.writeheader()
        for seed,eta,mu in settings:
            started=perf_counter()
            for n in (8,10):
                tags=[tag for tag,(size,_,_) in REFERENCES.items() if size==n and (tag,seed,eta,mu) not in completed]
                if not tags:
                    continue
                blocks=[]
                key=(n,seed)
                if key not in cache:
                    cache[key]=build_parts(n,n//2,seed)
                try:
                    config=configuration(cache[key],eta,mu)
                    correlations=precompute(config)
                    for tag in tags:
                        record=screen_one(config.parts,REFERENCES[tag][2],correlations)
                        alice=tuple(config.parts.operators[record[f'A{d}']].matrix for d in range(2))
                        shifted,_,_=local_terms(config,meters[n],tag,alice)
                        tape,states,_=build_tape(config,record,meters[n],np.array([0.]),all_strategies=False,actual_energy=False)
                        block=transfer_fit(tag,config,record,meters[n],tape,states,shifted,summaries[tag]['fixed_transfer'],args.transfer_angle_points)
                        blocks.extend({'config':tag,**row} for row in block)
                except (ValueError,RuntimeError) as exc:
                    failed=[tag for tag in tags if not any(row['config']==tag for row in blocks)]
                    blocks.extend({'config':tag,'mode':'failed','status':str(exc)} for tag in failed)
                for entry in blocks:
                    row={'seed':seed,'eta':eta,'mu':mu,'configuration_s':perf_counter()-started,**entry}
                    encoded={k:json.dumps(v,separators=(',',':')) if isinstance(v,list) else v for k,v in row.items()}
                    writer.writerow(encoded)
                    rows.append(encoded)
                handle.flush()
            if any((tag,seed,eta,mu) not in completed for tag in REFERENCES):
                print(f'Transfer checkpoint seed={seed} eta={eta:g} mu={mu:.8g} ({perf_counter()-started:.1f}s)',flush=True)
    return rows


def transfer_summary(rows):
    out={}
    for key in product(REFERENCES,('frozen','honest_angle_calibrated','instance_reoptimized_subset_angle_LR')):
        selected=[row for row in rows if (row['config'],row['mode'])==key and row['status']=='ok' and int(row['seed'])!=7]
        if not selected:
            continue
        x=np.array([float(row['V_min']) for row in selected])
        y=np.array([float(row['W_min']) for row in selected])
        def describe(vector):
            return {'median':float(np.median(vector)),'min':float(vector.min()),'max':float(vector.max()),
                    'IQR':np.quantile(vector,[.25,.75]).tolist()}
        out['/'.join(key)]={'n':len(selected),'V_min':describe(x),'W_min':describe(y),
                            'fraction_pass_joint_threshold':sum(str(row['meets_V_0p001_AND_W_positive'])=='True' for row in selected)/len(selected)}
    return out


def run(args):
    start=perf_counter()
    args.output_dir.mkdir(parents=True,exist_ok=True)
    primary,log,times=grid()
    records,summary,meters={}, {},{}
    datasets={}
    base_cache={}
    for tag,(n,a,ops) in REFERENCES.items():
        print(f'Configuration {tag}: preparing {"/".join(ops)}',flush=True)
        if n not in base_cache:
            parts=build_parts(n,a)
            base_cache[n]=configuration(parts)
            meters[n]=JointBasis.build(parts)
        config=base_cache[n]
        record=screen_one(config.parts,ops,precompute(config))
        records[tag]=record
        data,experiments,summary[tag]=analyze_reference(tag,config,record,meters[n],times,primary,log,args)
        print(f'Configuration {tag}: validated observables and hiding, evaluating copy budgets',flush=True)
        for name,rows in zip(('sample_complexity','preliminary_sprt','accumulated_leakage'),resource_budgets(tag,experiments,times,args)):
            data[name]=rows
        for name,rows in data.items():
            datasets.setdefault(name,[]).extend(rows)
    threshold_results=front(datasets['tradeoff_pareto'])
    for name,rows in datasets.items():
        dump(args.output_dir,name,rows)
    reference_seconds=perf_counter()-start
    transfer_results=transfer(args.output_dir,summary,meters,args)
    checkpoint_times={}
    for row in transfer_results:
        key=(int(row['seed']),float(row['eta']),float(row['mu']))
        checkpoint_times[key]=max(checkpoint_times.get(key,0.),float(row['configuration_s']))
    from experiments.plot_experiment_006 import make_plots
    figures=make_plots(args.output_dir,datasets,transfer_results)
    report={'configuration':{'J':1,'eta':1,'mu':MU,'seed':7,'identical_disorder_between_sides':True}, 'references':summary,
            'baseline_005_dependency':False,'runtime_seconds':perf_counter()-start,'reference_stages_seconds':reference_seconds,
            'transfer_recorded_elapsed_seconds':sum(checkpoint_times.values()),'resumed_transfer':args.resume,
            'repository_revision':repository_commit(),'numpy_version':np.__version__,'scipy_version':scipy.__version__,
            'absolute_tolerance':TOL,'angle_points':args.angle_points,'transfer_angle_points':args.transfer_angle_points,
            'temporal_points':len(primary),'early_log_points':len(log),'temporal_grid_Jt':primary.tolist(),
            'finite_instance_times':RESOURCE_TIMES,'error_targets':ERROR_TARGETS,'SPRT_trials_per_hypothesis':args.sprt_trials,
            'SPRT_max_prepared_instances':args.sprt_cap,'SPRT_seed_base':18071,
            'SPRT_policy':'Nominal equal Wald boundaries, outward factor 1.25 if pilot exceeds target; report separate test trials. '
                          'On expiration decide by sign of cumulative LR, with fair tie breaking. Fixed comparison uses the same cap.',
            'likelihood_rule':'Public functions of declared bit and trained classical outcome distributions. Equal prior LR threshold 1. '
                              'Exact binomial numbers are checked feasible sizes, not minimality certificates.',
            'measurement_cost':'Number of commuting pair terms read for a chosen shot; no device-time calibration.',
            'physical_access':'Fixed physical access is the union of both publicly selectable readout and nontrivial Bob-control supports. '
                              'Trusted interface assumes infrastructure withholds the additional control modes until opening. '
                              'Pre-opening access in either model treats the complete even algebra on the permitted region.',
            'hiding_window':'Maximum over sampled times up to the proposed opening time; includes the log-early grid. '
                            'This is a sampled maximum and does not bound unsampled delays.',
            'optimization':'Each-bit covariance solution uses the audited PSD eigenspaces. Common SNR uses deterministic multistart '
                           'epigraph search and is reported with a single-channel upper bound. Temporal primary readouts are frozen.',
            'readout_note':'Weights are unit Euclidean norm for optimized witnesses. Physical unweighted terms retain unit coefficients. '
                           'Joint readout retains all commuting signs. Joint-plus-m appends Alice’s announced outcome.',
            'covariance_rank_relative_tolerance':1e-11,'log_fit_rule':'Positive Jt <= 1e-3 and D > 1e-12.',
            'transfer':'Frozen per-reference physical subset labels, pairing weights, angles and seed-7 LR decisions. '
                       'Honest calibration changes angles only. Instance reoptimization searches uniform and injective weighted sums '
                       'over all subsets and a bounded angle grid. An injective weighted sum preserves the full joint outcome record. '
                       'At eta<1 energy expectations include the full right SYK contribution; pair witnesses keep their own support.',
            'transfer_configurations_requested':args.transfer_configs,'transfer_summary':transfer_summary(transfer_results),
            'descriptive_hiding_thresholds':THRESHOLDS,'best_threshold_points':threshold_results,
            'accumulation_assumption':'Repeated states are independently prepared. Bounds and attacks refer to repeated encodings of the same bit. '
                                      'Independent secrets concern a different, bit-string decision problem. No stopping transcript is included.',
            'figures':figures}
    (args.output_dir/'experiment_006_metadata.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=RESULTS)
    parser.add_argument('--angle-points',type=int,default=65)
    parser.add_argument('--transfer-angle-points',type=int,default=17)
    parser.add_argument('--transfer-configs',type=int,default=50)
    parser.add_argument('--sprt-trials',type=int,default=256)
    parser.add_argument('--sprt-cap',type=int,default=5000)
    parser.add_argument('--resume',action='store_true',help='Resume compatible completed transfer blocks')
    args=parser.parse_args()
    if min(args.angle_points,args.transfer_angle_points)<3 or not 0<=args.transfer_configs<=50 or min(args.sprt_trials,args.sprt_cap)<1:
        parser.error('Invalid angle, transfer or sequential budget')
    report=run(args)
    print(f'Experiment 006 completed in {report["runtime_seconds"]:.1f} seconds')


if __name__=='__main__':
    main()
