"""Controlled interaction strength and disorder sweep for Experiment 015B."""

import argparse
import csv
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_009_inference import HELD_OUT, conditionals, effect_probs, scheduled_scores
from experiments.experiment_009_physics import Recipe, certified_prefix, controlled_model, trajectory
from experiments.experiment_009_robust_temporal_release import Study, compare_models, grid as archive_grid, local_grid
from experiments.experiment_013_keyed import Bank
from experiments.experiment_013_preparation_key import force_window
from experiments.experiment_015_operator_growth import mask
from experiments.experiment_015b_dynamics import (
    Components, DWELL, PILOT, Probe, SCHEMES, centered_rms, evaluate, exact_two_copy, fit_policy, frozen_curve, measures,
)
from experiments.experiment_015b_statistics import paired_results, predictors


STRENGTHS=(0.,.25,.5,.75,1.)
HELD_STRENGTHS=(0.,.5,1.)
PROFILES=('009_opposite_b01','015_matched_support')
TABLES=('archive','paired_reference','sweep','operators','curves','certificates','clock_only','heldout_pairs','prediction')


def dump(path,kind,rows):
    fields=tuple(dict.fromkeys(k for r in rows for k in r))
    write_csv(path/f'experiment_015b_{kind}.csv',fields,rows)


def archive_profiles():
    text=(ROOT/'results'/'experiment_009_metadata.json').read_text(encoding='utf-8')
    profiles=json.loads(text)['selected_schedules']
    return (next(x for x in profiles if x['candidate']=='profile_1'),
            next(x for x in profiles if x['config']=='A' and x['recipe']=='matched_support_unitary' and x['copies']==1000))


def reference(study,profile,seed):
    return study.get(profile['config'],Recipe(profile['recipe'],archive=profile['recipe']),profile['eta'],profile['mu'],seed)


def reproduce(profile,out,checks):
    study=Study()
    m,e,d=reference(study,profile,7)
    compare_models(study,profile,m,e,d)
    with (ROOT/'results'/'experiment_009_matched_models.csv').open(encoding='utf-8',newline='') as stream:
        old={r['model']:r for r in csv.DictReader(stream) if r['candidate']=='profile_1'}
    for run in study.data['matched_models']:
        expected=old[run['model']]
        for key in ('R_lock','R_certified','T_lock','T_unlock','T_end','late_minimum','time_calibrated_R'):
            wanted=expected[key]
            current=run.get(key)
            if not wanted:
                if current is not None:
                    raise RuntimeError(f'Unexpected archive result for {run["model"]}/{key}')
                continue
            checks['009_archive']=max(checks.get('009_archive',0.),abs(float(wanted)-current))
        out['archive'].append({k:v for k,v in run.items() if k not in ('connection_support',)})
    with (ROOT/'results'/'experiment_015_summary.csv').open(encoding='utf-8',newline='') as stream:
        paired={r['dynamics']:r for r in csv.DictReader(stream)}
    for kind in paired:
        bank=Bank(kind)
        q=force_window(bank,'reference',bank.force('reference'))['worst_bit_time_iid_keys']
        target=float(paired[kind]['minimum_fixed_decode'])
        checks['015_archive']=max(checks.get('015_archive',0.),abs(q-target))
        out['paired_reference'].append({'dynamics':kind,'copies':1000,'t_start':bank.release[0],
            't_end':bank.release[1],'archived_minimum':target,'reproduced_minimum':q})


def grid(seed):
    spacing=.05 if seed==7 else .125
    return np.unique(np.round(np.r_[0.,np.geomspace(1e-5,.8,52),
                                    np.arange(.1,20.001,spacing),
                                    np.arange(20.,60.001,.25),PILOT],12))


def copy_metrics(prefix,row):
    fields=('T_lock','T_unlock','T_end','R_lock','feasible','late_minimum','peak_late')
    return {f'{prefix}_{k}':row[k] for k in fields}


def row_data(key,seed,g,scheme,active,checks,probe,copies,times,values,scale):
    state,_,amp,adaptive,frozen,_,_=values
    sig=amp['snapshot_P_guess_upper']
    idx=int(np.searchsorted(times,PILOT))
    model_operators=probe.operator_rows(active,PILOT)
    budget,reconstructed=probe.spectral_budget(active,key['encoding'])
    x,y=(s[0][idx] for s in state)
    direct=np.array([np.trace(O@(x-y)) for O in probe.compact])
    checks['transition_reconstruction']=max(checks.get('transition_reconstruction',0.),
                                          float(np.max(abs(direct-reconstructed))))
    rms=centered_rms(active.config.H)
    # These features are recorded before any held-out release window is fit.
    state_features=probe.state_row(state,idx,budget,key['seed7_effect'])
    if state_features['spectral_coherence']>1.+1e-8:
        raise RuntimeError('Spectral triangle inequality violated')
    values={'profile':key['name'],'seed':seed,'g':g,'normalization':scheme,'copies':copies,
            'intra_multiplier':scale,'rms_energy':rms,'bandwidth':float(np.ptp(active.energies)),
            'pilot':PILOT,'pilot_passive_upper':float(sig[idx]),
            **copy_metrics('optimal_local_then_count',adaptive),**copy_metrics('frozen',frozen),
            **{f'pilot_{k}':value for k,value in state_features.items()}}
    for v in ('mean_degree','outside_original_degree','weight_touching_Bob','weight_inside_Bob','weight_touching_full_right'):
        values[f'pilot_{v}']=float(np.mean([r[v] for r in model_operators]))
    return values


def add_seed7(out,row,model,enc,probe,times,state,signal,amp,adaptive,frozen,accuracy,checks):
    if row['frozen_T_lock'] is not None and row['frozen_T_lock']>0.:
        certified,intervals=certified_prefix(model,enc,'I',np.linspace(0.,row['frozen_T_lock'],91),
                                              row['copies'],.01,checks)
        row['certified_T_lock']=certified
        row['certified_R']=certified/row['frozen_T_unlock'] if row['frozen_T_unlock'] else None
        for s in intervals:
            out['certificates'].append({k:row[k] for k in ('profile','g','normalization','seed')}|
                {k:s[k] for k in ('start','end','P_guess_upper','certified_prefix')})
    identifiers={k:row[k] for k in ('profile','g','normalization','seed','copies')}
    marks={0,int(np.searchsorted(times,PILOT)),*range(0,len(times),25)}
    if frozen['T_unlock'] is not None:
        marks.add(int(np.searchsorted(times,frozen['T_unlock'])))
    for i,t in enumerate(times):
        out['curves'].append({**identifiers,'clock':float(t),'accessible_D':float(signal['D'][i]),
            'exact_one_copy':.5+.5*float(signal['D'][i]),'collective_passive_upper':float(amp['snapshot_P_guess_upper'][i]),
            'collective_passive_lower':max(float(amp['independent_P_guess'][i]),.5+.5*float(amp['fidelity_D_lower'][i])),
            'time_calibrated_count':float(amp['independent_P_guess'][i]),'frozen_count':float(accuracy[i]),
            'exact_two_copy':exact_two_copy(state,i) if i in marks else None})
        if i in marks:
            D=probe.state_row(state,i,row['pilot_spectral_budget'],None)
            for x in probe.operator_rows(model,float(t)):
                out['operators'].append({**identifiers,'clock':float(t),**x,**D})


def scalar_clock(row,target_rms):
    s=target_rms/row['rms_energy']
    data={k:row[k] for k in ('profile','seed','g','copies')}
    data.update(original_rms=row['rms_energy'],target_rms=target_rms,global_H_multiplier=s)
    for f in ('T_lock','T_unlock','T_end'):
        t=row[f'frozen_{f}']
        data['native_'+f]=t
        data['scalar_'+f]=t/s if t is not None else None
    a,b=data['scalar_T_unlock'],data['scalar_T_end']
    data['R_invariant']=row['frozen_R_lock']
    data['mapped_window_meets_common_dwell']=bool(a is not None and b-a>=DWELL-1e-12)
    data['mapped_window_duration']=b-a if a is not None else None
    return data


def evaluate_seed(profile,name,seed,trained,out,checks):
    # Local cache only. Test-seed states do not change the fitted seed-7 policy.
    base,enc,descriptor=reference(Study(),profile,seed)
    copies=profile['copies']
    c=Components.from_model(base)
    probe=Probe(base,enc,descriptor,checks)
    archive_search=seed==7 and name==PROFILES[0]
    t=np.unique(np.r_[archive_grid(),local_grid(profile)]) if archive_search else grid(seed)
    gs=STRENGTHS if seed==7 else HELD_STRENGTHS
    target=centered_rms(base.config.H)
    # Compute each H=SYK only once per seed; both entries share it exactly.
    syk=None
    for g in gs:
        for scheme in SCHEMES:
            k=(name,g,scheme)
            H,scale=c.mix(g,scheme)
            if g==1. and syk is not None:
                model,runs=syk
            else:
                model=controlled_model(base,H)
                runs=evaluate(model,enc,t,copies,checks,archive_search)
                if g==1.:
                    syk=(model,runs)
            if scheme=='fixed_link_rms':
                checks['matched_rms']=max(checks.get('matched_rms',0.),abs(centered_rms(H)-target))
            coefficients=probe.basis.coefficients(H.toarray())
            actual=coefficients[probe.full_right&((probe.basis.words&mask(range(8)))!=0)]
            expected=probe.basis.coefficients(c.link.toarray())[probe.full_right&((probe.basis.words&mask(range(8)))!=0)]
            checks['inter_side_coefficients']=max(checks.get('inter_side_coefficients',0.),float(np.max(abs(actual-expected))))
            checks['prepared_input_unchanged']=max(checks.get('prepared_input_unchanged',0.),float(np.max(abs(model.basis-base.basis))))
            state,signal,amp,adaptive,frozen,policy,accuracy=runs
            if seed==7:
                trained[k]=policy
            F=trained[k]
            key={'name':name,'encoding':enc,'seed7_effect':F.effects if F else None}
            row=row_data(key,seed,g,scheme,model,checks,probe,copies,t,runs,scale)
            if F is not None:
                transfer=frozen_curve(t,state,copies,F)
                transfer_stats=measures(t,amp['snapshot_P_guess_upper'],transfer)
                row.update(copy_metrics('transferred',transfer_stats))
                if F.schedule['feasible']:
                    # Score the reference's actual declared clocks, even if
                    # they fall between the coarse held-out samples.
                    slice_t=np.unique(np.r_[t[t<=F.schedule['T_lock']],F.schedule['T_lock'],
                        np.linspace(F.schedule['T_unlock'],F.schedule['T_end'],31)])
                    st,ss=trajectory(model,enc,'I',slice_t,checks)
                    from experiments.experiment_008_windows import amplification
                    sched=scheduled_scores(slice_t,amplification(ss,copies)['snapshot_P_guess_upper'],
                                           conditionals(effect_probs(st,F.effects),copies,F.rule),F.schedule)
                    row.update({f'seed7_schedule_{v}':x for v,x in sched.items()})
            if seed==7:
                add_seed7(out,row,model,enc,probe,t,state,signal,amp,adaptive,frozen,accuracy,checks)
            out['sweep'].append(row)
            if scheme=='native':
                clock=scalar_clock(row,target)
                fixed_dwell,_,_=fit_policy(t/clock['global_H_multiplier'],state,amp['snapshot_P_guess_upper'],
                                            amp['independent_P_guess'],copies,archive_search)
                out['clock_only'].append({**clock,**copy_metrics('scalar_refit',fixed_dwell)})


def run(output):
    output.mkdir(parents=True,exist_ok=True)
    began=perf_counter()
    out={k:[] for k in TABLES}
    checks={}
    profiles=archive_profiles()
    print('Replaying exact Experiment 009 and the two-rail Experiment 015 endpoints',flush=True)
    reproduce(profiles[0],out,checks)
    check_residuals(checks,1e-8)
    trained={}
    for name,profile in zip(PROFILES,profiles):
        print(f'{name}: preliminary sweep on seed 7',flush=True)
        evaluate_seed(profile,name,7,trained,out,checks)
        print(f'{name}: three strengths on 20 held-out seeds',flush=True)
        for i,seed in enumerate(HELD_OUT,1):
            evaluate_seed(profile,name,seed,trained,out,checks)
            if i%5==0:
                print(f'  {i}/20',flush=True)
    out['heldout_pairs']=paired_results(out['sweep'],out['clock_only'])
    out['prediction']=predictors(out['sweep'])
    check_residuals(checks,1e-8)
    for key,data in out.items():
        dump(output,key,data)
    meta={'revision':repository_commit(),'heldout_seeds':HELD_OUT,'preliminary_seed':7,
        'preliminary_strengths':STRENGTHS,'heldout_strengths':HELD_STRENGTHS,'fixed_access':'I: 12,13,14,15',
        'thresholds':{'passive':.51,'decoding':.95,'duration':DWELL},
        'archived_profile_009_copies':100000,'profile_015_pad_only_copies':1000,
        'rms_target':'centered SYK Hilbert-Schmidt RMS for same profile and seed',
        'global_clock_control':'uniform scaling of original H on mapped sample times',
        'heldout_certificates':'not computed; held-out statistics use sampled passive bounds',
        'fixed_fit':'009 seed 7 uses original grid/search; others first two windows, offsets 0 and .125',
        'validation':checks,'rows':{k:len(v) for k,v in out.items()},'runtime_seconds':perf_counter()-began}
    from experiments.experiment_015b_outputs import publish
    meta['figures']=publish(output,out,meta)
    (output/'experiment_015b_metadata.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(f'Experiment 015B completed in {perf_counter()-began:.1f}s',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    run(parser.parse_args().output_dir)


if __name__=='__main__':
    main()
