"""Experiment 009: engineer and test fixed-decoder temporal release schedules."""

import argparse
import csv
from dataclasses import asdict, replace
from itertools import product
import json
from math import pi
from pathlib import Path
from platform import python_version
from time import perf_counter

import matplotlib
import numpy as np
import scipy

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_004_dynamics import merge
from experiments.experiment_004_static import MU, build_parts, configuration
from experiments.experiment_006_local_observable_optimization import REFERENCES, RESULTS
from experiments.experiment_007_protocol import TOL
from experiments.experiment_008_states import PRIMARY, ReleaseModel, cq_observation, reduce
from experiments.experiment_008_windows import amplification, fit_count_decision, intervals
from experiments.experiment_009_controls import acceleration, comb_bounds, finite_attacks, readout_comparison
from experiments.experiment_009_inference import (
    COPIES, DELTAS, DURATIONS, EPSILONS, HELD_OUT, RELATIVE_DURATIONS, TRAINING, aggregate, assert_seed_split,
    calibrate_decoders, choose_rule, conditionals, effect_probs, lock_index, metric_grid, pareto, quality, scheduled_scores,
    time_calibrated_conditionals, time_slice,
)
from experiments.experiment_009_physics import (
    Recipe, cancellation_recipe, certified_prefix, controlled_model, matched_hamiltonians, prepare, short_time, spectral, trajectory,
)


TABLES=('baseline_reproduction','encoding_screen','commutators','spectral','temporal_lock','continuous_bounds',
        'decoder_performance','release_curves','active_attacks','matched_models','qet_comparison','training',
        'heldout','robustness_summary','physical_controls')
COUPLINGS=((1.,.05),(1.,.07),(1.,MU),(1.,.1),(1.,.125),(.9,.05),(.9,MU),(.9,.125))


def serial(value):
    return json.dumps(value,allow_nan=False,separators=(',',':'),default=lambda x:x.item())


def write(output,name,rows):
    fields=list(dict.fromkeys(key for row in rows for key in row)) or ['candidate']
    write_csv(output/f'experiment_009_{name}.csv',fields,
              ({k:serial(v) if isinstance(v,(list,dict,tuple)) else v for k,v in row.items()} for row in rows))


class Study:
    def __init__(self):
        self.checks={}
        self.configurations={}
        self.parts={}
        self.models={}
        self.prepared={}
        self.catalog={}
        self.data={k:[] for k in TABLES}

    def model(self,tag,eta=1.,mu=MU,seed=7):
        n,a,names=REFERENCES[tag]
        key=n,a,seed
        parameter=key+(eta,mu)
        if parameter not in self.configurations:
            if key not in self.parts:
                self.parts[key]=build_parts(n,a,seed)
            self.configurations[parameter]=configuration(self.parts[key],eta,mu)
        model_key=tag,eta,mu,seed
        if model_key not in self.models:
            self.models[model_key]=ReleaseModel(self.configurations[parameter],names)
            merge(self.checks,**self.models[model_key].checks)
        return self.models[model_key]

    def get(self,tag,recipe,eta=1.,mu=MU,seed=7):
        key=tag,recipe,eta,mu,seed
        if key not in self.prepared:
            model=self.model(tag,eta,mu,seed)
            self.prepared[key]=prepare(model,recipe,self.checks)
        return self.prepared[key]

    def access(self,key,region,seed=7):
        tag,recipe,eta,mu=self.catalog[key]
        model,encoding,record=self.get(tag,recipe,eta,mu,seed)
        return model,encoding,record,model.regions[region]


def grid(full=False):
    early=np.geomspace(1e-6,.1,76 if full else 46)
    main=np.arange(.1,10.001,.025 if full else .08)
    late=np.arange(10.,100.001,.25 if full else .5)
    return np.unique(np.round(np.r_[0.,early,main,late,10.,100.],12))


def archived_recipes():
    return [Recipe(name,archive=name) for name in (*PRIMARY,'III_opposite_A1','matched_support_unitary')]


def reproduce(study):
    meta=json.loads((RESULTS/'experiment_008_metadata.json').read_text(encoding='utf-8'))
    references=[{**row,'baseline':f'008_schedule_{i+1}'} for i,row in enumerate(meta['candidates'])]
    peak={**meta['reference_peak'],'baseline':'008_single_copy_peak'}
    needed={(x['config'],x['encoding'],x['access']):x for x in (*references,peak)}
    values={k:[] for k in needed}
    with (RESULTS/'experiment_008_dynamics.csv').open(newline='',encoding='utf-8') as stream:
        for row in csv.DictReader(stream):
            key=row['config'],row['encoding'],row['access']
            if key in values:
                values[key].append((float(row['Jt']),float(row['D']),float(row['P_guess'])))
    for key,target in needed.items():
        tag,recipe,access=key
        model,enc,props=study.get(tag,Recipe(recipe,archive=recipe))
        ordered=np.asarray(sorted(values[key]))
        times=ordered[:,0]
        _,signal=trajectory(model,enc,access,times,study.checks)
        merge(study.checks,experiment_008_curve=np.max(abs(signal['D']-ordered[:,1])))
        if 'copies' in target:
            amp=amplification(signal,target['copies'])
            index=times<=target['T_lock']+1e-12
            window=(times>=target['T_unlock']-1e-12)&(times<=target['T_end']+1e-12)
            early=float(amp['snapshot_P_guess_upper'][index].max())
            late=float(amp['independent_P_guess'][window].min())
            actual=quality(times,amp['snapshot_P_guess_upper'],amp['independent_P_guess'],.01,.05,.1,0.)
            for field in ('T_lock','T_unlock','T_end'):
                merge(study.checks,experiment_008_schedule_clock=abs(target[field]-actual[field]))
            merge(study.checks,experiment_008_early_upper=abs(early-target['early_max_P_guess_upper']),
                  experiment_008_late_minimum=abs(late-target['minimum_late_P_guess']))
            study.data['baseline_reproduction'].append({**target,'computed_early_upper':early,'computed_late_minimum':late,
                                                        'R_lock':target['T_lock']/target['T_unlock'],'sample_points':len(times)})
            for i,t in enumerate(times):
                study.data['release_curves'].append({'candidate':target['baseline'],'Jt':float(t),'copies':target['copies'],
                    'passive_upper':float(amp['snapshot_P_guess_upper'][i]),'time_calibrated':float(amp['independent_P_guess'][i]),
                    'late_threshold':.95,'early_threshold':.51,'source':'fixed Experiment 008 baseline'})
        else:
            index=int(np.argmax(signal['D']))
            merge(study.checks,experiment_008_peak=abs(.5+.5*signal['D'][index]-target['P_guess']))
            study.data['baseline_reproduction'].append({**target,'computed_peak_time':float(times[index]),
                                                        'computed_peak_guess':.5+.5*float(signal['D'][index]),'sample_points':len(times)})
    check_residuals(study.checks,TOL)
    return references


def register(study,tag,recipe,eta,mu):
    key=f'{tag}/{recipe.name}/eta{eta:g}/mu{mu:.11g}'
    study.catalog[key]=(tag,recipe,eta,mu)
    return key


def screen(study,key,times,expanded,stage):
    tag,recipe,eta,mu=study.catalog[key]
    model,enc,props=study.get(tag,recipe,eta,mu)
    packed=enc.states(model.evolve(times))
    rows=[]
    for access,algebra in model.regions.items():
        signal=cq_observation(algebra,reduce(algebra,packed),study.checks)
        if props['public_labels']==1:
            merge(study.checks,screen_initial_local_hiding=signal['D'][0])
            for field,value in (('D',0.),('F',1.),('p0',.5),('p1',.5),('fidelity_root_gap',0.)):
                signal[field][0]=value
        common={'profile':key,'stage':stage,'config':tag,'eta':eta,'mu':mu,'recipe':recipe.name,
                'seed':7,'N':model.config.parts.n,'access':access,'majoranas':len(algebra.indices),
                'access_indices':list(algebra.indices),'W_prepare':props['W_prepare'],'D_global':props['D_global'],
                'D_initial':float(signal['D'][0]),'peak_D':float(signal['D'].max())}
        metrics=metric_grid(common,times,signal,expanded)
        rows.extend(metrics)
        if stage=='screen':
            study.data['encoding_screen'].append({**props,**common,'peak_time':float(times[signal['D'].argmax()])})
            study.data['commutators'].append(short_time(model,enc,access,common|{'public_labels':props['public_labels']},study.checks))
    study.data['temporal_lock'].extend(rows)
    return rows


def primary(rows,resources=True):
    return [r for r in rows if r['feasible'] and r['epsilon']==.01 and r['delta']==.05 and
            r['minimum_duration']==.5 and r['minimum_relative_duration']==0. and (r['copies']<=1000 or not resources)]


def best_from(groups,limit):
    selected=[]
    for group in groups:
        for row in sorted(group,key=lambda r:(r['R_lock'],r['delta_read'],-r['copies']),reverse=True)[:limit]:
            key=row['profile'],row['access'],row['copies']
            if key not in [(r['profile'],r['access'],r['copies']) for r in selected]:
                selected.append(row)
    return selected


def screening(study):
    times=grid()
    B=study.model('B')
    linear=[]
    for access,degree in product(('I','III'),(2,4)):
        design=cancellation_recipe(B,access,degree)
        if design:
            recipe,details=design
            linear.append(recipe)
            study.data['encoding_screen'].append({'recipe':recipe.name,'stage':'seed_7_linear_response_design',
                                                  'weights':recipe.weights,'words':recipe.words,**details})
    # Include a commuting pair of even generators so G^2=I is explicitly tested.
    linear.append(Recipe('commuting_bilinear_pair',('b01','b23'),(1.,1.),pi/4))
    all_rows=[]
    for tag in REFERENCES:
        recipes=archived_recipes()
        if tag=='B':
            recipes.extend(linear)
            pair=('b04','q0124')
            recipes.extend(Recipe(f'{word}_{k}',(word,),(1.,),phi)
                           for word in pair for k,phi in enumerate((pi/8,pi/4,3*pi/8)))
        for recipe in recipes:
            all_rows.extend(screen(study,register(study,tag,recipe,1.,MU),times,True,'screen'))
    base=primary(all_rows)
    selected=best_from((base,[r for r in base if r['access']=='I'],
                        [r for r in base if r['recipe'].startswith(('tangent','commuting'))]),2)
    # Two operator profiles enter a bounded scan over archived eta and mu values.
    profiles=[]
    for row in selected:
        tag,recipe,_,_=study.catalog[row['profile']]
        if (tag,recipe) not in profiles:
            profiles.append((tag,recipe))
    if len(profiles)<2:
        profiles.extend([('B',Recipe('III_opposite_A1',archive='III_opposite_A1')),
                         ('B',Recipe('matched_support_unitary',archive='matched_support_unitary'))])
    for (tag,recipe),(eta,mu) in product(profiles[:2],COUPLINGS):
        if (eta,mu)!=(1.,MU):
            all_rows.extend(screen(study,register(study,tag,recipe,eta,mu),times,False,'parameter_scan'))
    feasible=primary(all_rows)
    all_budget=primary(all_rows,False)
    if not feasible:
        return []
    short=best_from((feasible,[r for r in feasible if r['access']=='I'],[r for r in feasible if r['config']=='B'],
                     [r for r in feasible if r['recipe'].startswith(('tangent','commuting'))],
                     [r for r in all_budget if r['copies']>1000]),2)
    return short[:10]


def local_grid(schedule):
    first=schedule['T_lock']
    a=schedule['T_unlock']
    b=min(a+2.,schedule['T_end'])
    return np.unique(np.round(np.r_[grid(True),np.linspace(first*.8,first*1.25,61),
                                    np.arange(max(0.,a-.24),min(100.,b+.12)+1e-12,.0125)],12))


def fitting_windows(times, early, late, duration=.5, limit=5, offsets=(0.,.1,.3)):
    lock=lock_index(early,.01)
    for left,right in intervals(late>=.95-1e-12)[:limit]:
        if times[right]-times[left]<duration:
            continue
        left=max(left,lock+1)
        for start in np.unique([np.searchsorted(times,times[left]+offset) for offset in offsets]):
            end=np.searchsorted(times,times[start]+duration) if start<len(times) else len(times)
            if start<end<=right:
                yield np.arange(start,end+1)


def fit_profile(study,row,times):
    model,enc,props,algebra=study.access(row['profile'],row['access'])
    states,signal=trajectory(model,enc,row['access'],times,study.checks)
    copies=row['copies']
    amp=amplification(signal,copies)
    core={k:row[k] for k in ('profile','config','recipe','eta','mu','access','majoranas','access_indices','W_prepare','D_global','copies')}
    fit=quality(times,amp['snapshot_P_guess_upper'],amp['independent_P_guess'],.01,.05,.5,0.)
    study.data['temporal_lock'].append({**core,**fit,'stage':'refined','decoder':'time_calibrated',
                                        'epsilon':.01,'delta':.05,'minimum_duration':.5,'minimum_relative_duration':0.,
                                        'hiding_model':'sampled passive upper bound'})
    proposals=[]
    for idx in fitting_windows(times,amp['snapshot_P_guess_upper'],amp['independent_P_guess']):
        fitted=calibrate_decoders(states,copies,idx)
        E,rule=fitted['fixed_interval']
        conditional=conditionals(effect_probs(states,E),copies,rule)
        evaluate=conditional.mean(axis=0)
        valid=evaluate.copy()
        valid[:idx[0]]=0.
        found=quality(times,amp['snapshot_P_guess_upper'],valid,.01,.05,.5,0.)
        if found['feasible']:
            proposals.append(({**core,**found,'hiding_model':'sampled passive upper bound','epsilon':.01,'delta':.05,
                               'minimum_duration':.5,'minimum_relative_duration':0.,'stage':'refined',
                               'decoder':'fixed_interval'},fitted))
    if proposals:
        winner=max(proposals,key=lambda x:(x[0]['R_lock'],x[0]['delta_read']))
        study.data['temporal_lock'].append(winner[0])
        return winner
    return None


def schedule_grid(schedule):
    T,a,b=(schedule[k] for k in ('T_lock','T_unlock','T_end'))
    prefix=np.r_[0.,np.geomspace(max(T*1e-6,1e-12),T,41),np.linspace(0.,T,51)]
    return np.unique(np.r_[prefix,np.linspace(a,b,61)])


def combine_training(states_by_seed,select):
    combined=[]
    for b in (0,1):
        combined.append(tuple(np.concatenate([rows[b][j][select] for rows in states_by_seed],axis=0)
                              for j in range(len(states_by_seed[0][b]))))
    return tuple(combined)


def training(study,profiles):
    ranked=[]
    for i,(candidate,reference) in enumerate(profiles):
        print(f'Calibration profile {i+1}/{len(profiles)}: {candidate["recipe"]}, {candidate["access"]}',flush=True)
        schedule={**candidate,'candidate':f'profile_{i+1}'}
        times=schedule_grid(schedule)
        choose=times>=schedule['T_unlock']
        snapshots=[]
        for seed in TRAINING:
            model,enc,_,_=study.access(schedule['profile'],schedule['access'],seed)
            snapshots.append(trajectory(model,enc,schedule['access'],times,study.checks))
        ensemble=combine_training([s for s,_ in snapshots],choose)
        common=calibrate_decoders(ensemble,schedule['copies'],np.arange(len(ensemble[0][0])))['fixed_interval']
        alternatives=[]
        for label,decoder in (('reference_only',reference['fixed_interval']),('pooled_training',common)):
            trial=[]
            for seed,(states,signal) in zip(TRAINING,snapshots):
                p=effect_probs(states,decoder[0])
                C=conditionals(p,schedule['copies'],decoder[1])
                early=amplification(signal,schedule['copies'])['snapshot_P_guess_upper']
                scores=scheduled_scores(times,early,C,schedule)
                row={'candidate':schedule['candidate'],'decoder_fit':label,'seed':seed,**scores}
                trial.append(row)
                study.data['training'].append(row)
            # The reference per-profile schedule remains frozen through final evaluation.
            key=(sum(r['joint'] for r in trial),min(r['late_minimum'] for r in trial),
                 float(np.median([r['late_minimum'] for r in trial])))
            alternatives.append((key,label,decoder,trial[0]['joint']))
        winner=max(alternatives,key=lambda x:(x[3],x[0]))
        key,fit,decoder,ref_pass=winner
        refined={**schedule,'training_joint_count':key[0],'training_worst_late':key[1],
                 'decoder_fit':fit,'seed7_frozen_window_pass':bool(ref_pass)}
        ranked.append((refined,decoder))
    ranked.sort(key=lambda row:(row[0]['seed7_frozen_window_pass'],row[0]['training_joint_count'],
                                row[0]['R_lock'],row[0]['training_worst_late']),reverse=True)
    if not ranked:
        return []
    best_R=max(ranked,key=lambda x:(x[0]['seed7_frozen_window_pass'],x[0]['R_lock']))
    selected=[ranked[0]]
    if best_R[0]['candidate']!=ranked[0][0]['candidate']:
        selected.append(best_R)
    elif len(ranked)>1:
        independent=next((r for r in ranked[1:] if r[0]['profile']!=ranked[0][0]['profile']),ranked[1])
        selected.append(independent)
    return selected


def certify(study,model,enc,schedule):
    T=schedule['T_lock']
    knots=np.unique(np.r_[np.linspace(0.,T,101),np.geomspace(max(T*1e-6,1e-12),T,41)])
    certified,records=certified_prefix(model,enc,schedule['access'],knots,schedule['copies'],.01,study.checks)
    study.data['continuous_bounds'].extend({'candidate':schedule['candidate'],'T_lock_sampled':T,
                                           'T_lock_certified':certified,**row} for row in records)
    return certified


def refine_final(study,schedule,decoder):
    model,enc,props,algebra=study.access(schedule['profile'],schedule['access'])
    tag,recipe,eta,mu=study.catalog[schedule['profile']]
    times=np.unique(np.r_[grid(True),schedule_grid(schedule),local_grid(schedule)])
    states,signal=trajectory(model,enc,schedule['access'],times,study.checks)
    M=schedule['copies']
    early=amplification(signal,M)['snapshot_P_guess_upper']
    idx=np.flatnonzero((times>=schedule['T_unlock'])&(times<=schedule['T_end']))
    onset=calibrate_decoders(states,M,idx)['fixed_at_unlock']
    time_specific=time_calibrated_conditionals((signal['p0'],signal['p1']),M)
    curves={'time_calibrated':time_specific,'fixed_at_unlock':conditionals(effect_probs(states,onset[0]),M,onset[1]),
            'fixed_interval':conditionals(effect_probs(states,decoder[0]),M,decoder[1])}
    certified=certify(study,model,enc,schedule)
    schedule['T_lock_certified']=certified
    schedule['R_lock_certified']=certified/schedule['T_unlock']
    schedule['final_fixed_scores']=scheduled_scores(times,early,curves['fixed_interval'],schedule)
    for name,curve in curves.items():
        metric=scheduled_scores(times,early,curve,schedule)
        details={'candidate':schedule['candidate'],'decoder':name,'copies':M,
                 'T_lock':schedule['T_lock'],'T_unlock':schedule['T_unlock'],'T_end':schedule['T_end'],**metric}
        if name!='time_calibrated':
            E,count=decoder if name=='fixed_interval' else onset
            details.update(count_rule=count,effect_real=[x.real.tolist() for x in E],effect_imag=[x.imag.tolist() for x in E])
        study.data['decoder_performance'].append(details)
    for i,t in enumerate(times):
        study.data['release_curves'].append({'candidate':schedule['candidate'],'Jt':float(t),'copies':M,'D_single':float(signal['D'][i]),
                                            'passive_upper':float(early[i]),'time_calibrated':float(time_specific[:,i].mean()),
                                            'fixed_at_unlock':float(curves['fixed_at_unlock'][:,i].mean()),
                                            'fixed_interval':float(curves['fixed_interval'][:,i].mean()),
                                            'late_threshold':.95,'early_threshold':.51,'source':'optimized reference seed'})
    # Direct reconstruction of the same difference seen by the installed effect.
    spec=spectral(model,enc,schedule['access'],decoder[0][0],np.linspace(0.,min(100.,max(10.,schedule['T_end'])),151),study.checks)
    study.data['spectral'].append({'candidate':schedule['candidate'],'access':schedule['access'],**spec})
    attacks=finite_attacks(model,enc,schedule['access'],schedule,study.checks)
    study.data['active_attacks'].extend(attacks)
    schedule['early_attack_P_max']=max(r['P_guess'] for r in attacks)
    schedule['early_attack_certified_prefix_P_max']=max((r['P_guess'] for r in attacks if r['inside_certified_prefix']),default=None)
    study.data['physical_controls'].extend(acceleration(model,enc,schedule['access'],schedule,props,study.checks))
    Wtimes=times[idx]
    study.data['qet_comparison'].extend(readout_comparison(model,enc,schedule['access'],schedule,Wtimes,
                                                         curves['fixed_interval'][:,idx],study.checks))
    if schedule['access']!='III':
        paired,_=trajectory(model,enc,'III',Wtimes,study.checks)
        effect,fitted=calibrate_decoders(paired,M,np.arange(len(Wtimes)))['fixed_interval']
        paired_cond=conditionals(effect_probs(paired,effect),M,fitted)
        study.data['qet_comparison'].extend(readout_comparison(model,enc,'III',schedule,Wtimes,paired_cond,study.checks))
    return model,enc,props,recipe,decoder


def reference_spectra(study):
    for tag in REFERENCES:
        for recipe in archived_recipes():
            model,enc,record=study.get(tag,recipe)
            use='III'
            times=np.linspace(0.,20.,101)
            states,_=trajectory(model,enc,use,np.asarray([1.5]),study.checks)
            E=calibrate_decoders(states,1,np.asarray([0]))['fixed_at_unlock'][0][0]
            spec=spectral(model,enc,use,E,times,study.checks)
            study.data['spectral'].append({'candidate':f'baseline/{tag}/{recipe.name}','access':use,**spec})


def heldout_row(study,schedule,seed,mode,perturbation,times,early,output):
    result=scheduled_scores(times,early,output,schedule)
    row={'candidate':schedule['candidate'],'seed':seed,'mode':mode,'perturbation':perturbation,
         'T_lock_requested':schedule['T_lock'],'T_unlock_requested':schedule['T_unlock'],'T_end_requested':schedule['T_end'],
         'copies':schedule['copies'],**result}
    # Report sample-end ratio only if the actual window first passes with this decoder.
    test=np.where(times>=schedule['T_unlock'],output.mean(axis=0),0.)
    quality_row=quality(times,early,test,.01,.05,.5,0.)
    row['R_lock']=quality_row['R_lock']
    row['failure_modes']=[key for key in ('hides','decodes') if not row[key]]
    study.data['heldout'].append(row)


def blind_transfer(study,schedule,decoder):
    times=schedule_grid(schedule)
    idx=np.flatnonzero(times>=schedule['T_unlock'])
    copies=schedule['copies']
    tag,recipe,eta,mu=study.catalog[schedule['profile']]
    region=schedule['access']
    spec=[(seed,'none',eta,mu,1.,0.,0.) for seed in HELD_OUT]
    spec.extend((7,label,e,m,time,flip,angle) for label,e,m,time,flip,angle in
                (('mu_minus_5_percent',eta,mu*.95,1.,0.,0.),('mu_plus_5_percent',eta,mu*1.05,1.,0.,0.),
                 ('eta_minus_.03',eta-.03,mu,1.,0.,0.),('clock_minus_2_percent',eta,mu,.98,0.,0.),
                 ('clock_plus_2_percent',eta,mu,1.02,0.,0.),('assignment_error_1_percent',eta,mu,1.,.01,0.),
                 ('encoding_angle_plus_.02',eta,mu,1.,0.,.02),('bounded_even_detuning',eta,mu,1.,0.,0.)))
    for seed,case,e,m,clock,flip,dphi in spec:
        if dphi:
            if recipe.archive=='III_opposite_A1':
                word=REFERENCES[tag][2][1]
                adjusted=Recipe(recipe.name,(word,),(1.,),pi/4+dphi)
            elif recipe.archive=='III_opposite_A0':
                adjusted=Recipe(recipe.name,(REFERENCES[tag][2][0],),(1.,),pi/4+dphi)
            elif not recipe.archive:
                adjusted=replace(recipe,phi=recipe.phi+dphi)
            else:
                adjusted=recipe
        else:
            adjusted=recipe
        model,enc,props=study.get(tag,adjusted,e,m,seed)
        if dphi and adjusted==recipe:
            # Unitary flip mismatch for encodings without a nominal phi.
            from experiments.experiment_009_physics import pack
            g=model.config.ground[:,None]
            initial=enc.states(model.basis)
            if recipe.archive=='matched_support_unitary':
                initial=tuple((np.cos(dphi)*bit[0]-1j*np.sin(dphi)*g,) for bit in initial)
            elif recipe.archive=='II_unitary':
                initial=tuple((np.cos(dphi)*bit[0]-1j*np.sin(dphi)*g,) for bit in initial)
            else:
                continue
            model,enc=pack(model,enc.name,initial)
        if case=='bounded_even_detuning':
            local=model.config.parts.operators[model.names[2]].matrix
            model=controlled_model(model,model.config.H+.05*mu*local)
        states,signal=trajectory(model,enc,region,times*clock,study.checks)
        early=amplification(signal,copies)['snapshot_P_guess_upper']
        calibrated=calibrate_decoders(states,copies,idx)['fixed_interval']
        for mode,(effect,rule) in (('frozen',decoder),('physical_readout_calibrated',calibrated)):
            p=flip+(1-2*flip)*effect_probs(states,effect)
            heldout_row(study,schedule,seed,mode,case,times,early,conditionals(p,copies,rule))
        # Schedule calibration uses both model hypotheses, before the secret is loaded.
        # It searches the same declared horizon and fits a single effect to each tested interval.
        deep=np.unique(np.r_[grid(),times])
        local,signal=trajectory(model,enc,region,deep*clock,study.checks)
        amp=amplification(signal,copies)
        early=amp['snapshot_P_guess_upper']
        late=amp['independent_P_guess']
        proposals=[]
        for subset in fitting_windows(deep,early,late):
            E,R=calibrate_decoders(local,copies,subset)['fixed_interval']
            p=flip+(1-2*flip)*effect_probs(local,E)
            C=conditionals(p,copies,R)
            attainable=C.mean(axis=0)
            attainable[:subset[0]]=0.
            policy=quality(deep,early,attainable,.01,.05,.5,0.)
            if policy['feasible']:
                proposals.append((policy,C))
        if proposals:
            best,conditional=max(proposals,key=lambda item:item[0]['R_lock'])
            heldout_row(study,{**schedule,**best},seed,'public_model_rescheduled',case,deep,early,conditional)
        else:
            E,R=calibrated
            p=flip+(1-2*flip)*effect_probs(local,E)
            heldout_row(study,schedule,seed,'public_model_rescheduled',case,deep,early,
                        conditionals(p,copies,R))


def compare_models(study,schedule,model,enc,properties):
    access=schedule['access']
    copies=schedule['copies']
    times=np.unique(np.r_[grid(),local_grid(schedule)])
    original_g=model.config.ground
    first,second=enc.states(model.basis)
    interaction=model.config.mu/2
    for name,H,edges in matched_hamiltonians(model,access):
        active=model if name=='interacting_SYK' else controlled_model(model,H)
        states,signal=trajectory(active,enc,access,times,study.checks)
        amp=amplification(signal,copies)
        early=amp['snapshot_P_guess_upper']
        results=quality(times,early,amp['independent_P_guess'],.01,.05,.5,0.)
        policies=[]
        for idx in fitting_windows(times,early,amp['independent_P_guess']):
            E,R=calibrate_decoders(states,copies,idx)['fixed_interval']
            late=conditionals(effect_probs(states,E),copies,R).mean(axis=0)
            late[:idx[0]]=0.
            metric=quality(times,early,late,.01,.05,.5,0.)
            if metric['feasible']:
                policies.append((metric,E,R))
        best=max(policies,key=lambda row:row[0]['R_lock'],default=None)
        row={'candidate':schedule['candidate'],'model':name,'nominal_access':access,'copies':copies,
             'dimension':len(original_g),'majoranas':len(model.regions[access].indices),'ground_preparation':'same SYK initial state',
             'encoding_global_D':properties['D_global'],'encoding_budget_reference_H':properties['W_prepare'],
             'encoding_energy_under_control':float(np.mean([np.vdot(x,H@x).real for x in (np.column_stack(first),np.column_stack(second))])
                                                   -np.vdot(original_g,H@original_g).real),
             'H_bandwidth':float(active.energies[-1]-active.energies[0]),'one_link_strength':interaction if edges else 0.,
             'connection_support':edges,'time_calibrated_R':results['R_lock'],'time_calibrated_peak':results['peak_late'],
             'R_lock':None,'R_certified':None,'qualifying_fixed_interval':bool(best)}
        series=short_time(active,enc,access,{'public_labels':properties['public_labels']},study.checks)
        row.update(leading_order=series['first_resolved_order'],leading_D=series['leading_Taylor_D'])
        if best:
            chosen,E,R=best
            row.update(chosen)
            T=chosen['T_lock']
            held,slices=certified_prefix(active,enc,access,np.linspace(0.,T,91),copies,.01,study.checks)
            row['T_lock_certified']=held
            row['R_certified']=held/chosen['T_unlock']
            perturb=[]
            check_times=schedule_grid(chosen)
            for scale in (.95,1.05):
                rho,q=trajectory(active,enc,access,check_times*scale,study.checks)
                values=scheduled_scores(check_times,amplification(q,copies)['snapshot_P_guess_upper'],
                                        conditionals(effect_probs(rho,E),copies,R),chosen)
                perturb.append(values['joint'])
            row['passes_of_two_clock_perturbations']=sum(perturb)
        study.data['matched_models'].append(row)


def assess(schedules,references,heldout):
    baseline=max(r['T_lock']/r['T_unlock'] for r in references)
    a,b,c=[],[],[]
    details=[]
    for row in schedules:
        score=row['final_fixed_scores']
        ratio=row['R_lock']
        certified=row['R_lock_certified']
        transfer=next(g for g in heldout if g['candidate']==row['candidate'] and g['mode']=='frozen' and g['perturbation']=='none')
        nominal=score['joint']
        A=bool(nominal and ratio>=5*baseline)
        B=bool(nominal and ratio>=.1 and row['delta_read']>=.5 and row['copies']<=1000)
        C=bool(nominal and ratio>=.5 and row['delta_read']>=.5 and transfer['joint_fraction']>=.8)
        a.append(A);b.append(B);c.append(C)
        details.append({'candidate':row['candidate'],'A_sampled':A,'B_sampled':B,'C_frozen_transfer':C,
                        'A_certified_passive_ratio':bool(nominal and certified>=5*baseline),
                        'B_certified_passive_ratio':bool(nominal and certified>=.1 and row['copies']<=1000),
                        'tested_active_early_pass':row['early_attack_P_max']<=.51,
                        'tested_active_certified_prefix_pass':(row['early_attack_certified_prefix_P_max']<=.51
                                                              if row['early_attack_certified_prefix_P_max'] is not None else None),
                        'frozen_heldout_joint':transfer['joint_fraction']})
    return {'stronger_baseline_R_lock':baseline,'A_threshold_R_lock':5*baseline,'A':any(a),'B':any(b),'C':any(c),
            'candidate_results':details}


def run(output):
    assert_seed_split(TRAINING,HELD_OUT)
    started=perf_counter()
    output.mkdir(exist_ok=True,parents=True)
    study=Study()
    print('Reproducing archived Experiment 008 schedules.',flush=True)
    baselines=reproduce(study)
    print('Reference validation passed. Screening physical encodings and archived coupling values.',flush=True)
    shortlist=screening(study)
    refined=[]
    for row in shortlist:
        proposal=fit_profile(study,row,local_grid(row))
        if proposal:
            refined.append(proposal)
    if not refined:
        # Diagnose the shorter verified 008 schedule with exactly its own physical budget.
        b=min(baselines,key=lambda r:r['T_unlock'])
        profile=register(study,b['config'],Recipe(b['encoding'],archive=b['encoding']),1.,MU)
        model,enc,props,algebra=study.access(profile,b['access'])
        schedule={**b,'profile':profile,'recipe':b['encoding'],'W_prepare':props['W_prepare'],
                  'R_lock':b['T_lock']/b['T_unlock'],'delta_read':b['T_end']-b['T_unlock']}
        times=schedule_grid(schedule)
        states,_=trajectory(model,enc,b['access'],times,study.checks)
        refined=[(schedule,calibrate_decoders(states,b['copies'],np.flatnonzero(times>=b['T_unlock'])))]
    screen_seconds=perf_counter()-started
    by_ratio=sorted(refined,key=lambda proposal:proposal[0]['R_lock'],reverse=True)
    candidates=by_ratio[:3]
    for restriction in (lambda r:r['access']=='I',lambda r:r['config']=='B',lambda r:r['copies']<=1000):
        alternative=next((item for item in by_ratio if restriction(item[0])),None)
        if alternative and all(x[0]!=alternative[0] for x in candidates):
            candidates.append(alternative)
    selected=training(study,candidates[:5])
    for schedule,decoder in selected:
        print(f'Frozen schedule {schedule["candidate"]}: evaluating continuous bounds, controls, and 20 held-out seeds.',flush=True)
        model,enc,props,recipe,decoder=refine_final(study,schedule,decoder)
        compare_models(study,schedule,model,enc,props)
        blind_transfer(study,schedule,decoder)
        check_residuals(study.checks,TOL)
    print('Computing reference frequency reconstructions and writing the numerical artifacts.',flush=True)
    reference_spectra(study)
    study.data['physical_controls'].extend(comb_bounds(t,study.checks) for t in (.02,.1,.3,.6,1.))
    study.data['robustness_summary']=aggregate(study.data['heldout'])
    pareto(study.data['temporal_lock'])
    check_residuals(study.checks,TOL)
    schedules=[s for s,_ in selected]
    decisions=assess(schedules,baselines,study.data['robustness_summary'])
    for name,rows in study.data.items():
        write(output,name,rows)
    from experiments.plot_experiment_009 import plots
    figures=plots(output,study.data,schedules,baselines,decisions)
    metadata={'revision':repository_commit(),'python':python_version(),'scipy':scipy.__version__,'numpy':np.__version__,
              'matplotlib':matplotlib.__version__,'unit_time':'Jt/hbar','J':1.,'matrix_tolerance':TOL,'seed7_eta':1.,'reference_mu':MU,
              'references':REFERENCES,'training_seeds':TRAINING,'held_out_seeds':HELD_OUT,'archive':'Experiment 008 numerical trajectories',
              'grids':{'coarse_time':grid().tolist(),'fine_common_time':grid(True).tolist(),'couplings':COUPLINGS,'early_advantage':EPSILONS,
                       'late_error':DELTAS,'minimum_duration':DURATIONS,'minimum_relative_duration':RELATIVE_DURATIONS,'copies':COPIES},
              'optimization':{'coarse_catalog_size':len(study.catalog),'refined_profiles_tried':len(shortlist),
                              'refined_passing_fixed_profiles':len(refined),'training_profiles':len(candidates),
                              'selected_frozen_profiles':len(schedules),'duration_for_nominal_selection':.5,
                              'selection':'Seed 7 candidate screening and local refinement. Eight training seeds compare pooled and seed 7 calibrations. Final selection frozen before 20 independent seeds.'},
              'selected_schedules':schedules,'all_milestones':decisions,'validation':study.checks,
              'runtime_seconds':perf_counter()-started,'screen_seconds':screen_seconds,
              'row_counts':{k:len(v) for k,v in study.data.items()},'figures':figures}
    from experiments.experiment_009_report import report
    report(output,metadata,study.data)
    (output/'experiment_009_metadata.json').write_text(json.dumps(metadata,indent=2,allow_nan=False,default=lambda x:x.item())+'\n',encoding='utf-8')
    print(f"Experiment 009 completed in {metadata['runtime_seconds']:.1f} seconds.",flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    run(parser.parse_args().output_dir)


if __name__=='__main__':
    main()
