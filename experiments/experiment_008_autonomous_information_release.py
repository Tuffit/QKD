"""Experiment 008: release of a prepared bit through fixed coupled SYK dynamics."""

import argparse
import csv
from dataclasses import replace
from itertools import product
import json
from pathlib import Path
from platform import python_version
from time import perf_counter

import numpy as np
import scipy

from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_004_static import MU, build_parts, configuration
from experiments.experiment_004_dynamics import merge
from experiments.experiment_006_local_observable_optimization import REFERENCES, RESULTS, SEEDS
from experiments.experiment_007_protocol import TOL, product_exact
from experiments.experiment_008_decoders import attack_table, controls, decoder_columns, effect_probabilities
from experiments.experiment_008_states import PRIMARY, PHIS, ReleaseModel, block_matrix, check_evolution, compact_word, cq_observation, reduce, scaling, validated
from experiments.experiment_008_windows import (
    COPIES, amplification, crossing_times, fit_count_decision, fixed_count_guess, independent_guess, pareto, summarize_windows,
)


def initial_grid():
    return np.unique(np.round(np.r_[0.,np.geomspace(1e-6,.1,76),np.arange(.1,2.001,.025),
                                    np.arange(2.,10.001,.1),np.arange(10.,100.001,.25),
                                    .01,.5,.95,7.9,27.5,50.],12))


def encode_json(value):
    return json.dumps(value,allow_nan=False,separators=(',',':'),default=lambda x:x.item())


def write(output,name,rows):
    fields=tuple(dict.fromkeys(k for row in rows for k in row))
    values=({k:encode_json(v) if isinstance(v,(list,tuple,dict)) else v for k,v in r.items()} for r in rows)
    write_csv(output/f'experiment_008_{name}.csv',fields,values)


def reference_003(model):
    reference={}
    with (RESULTS/'experiment_003_hiding.csv').open(newline='',encoding='utf-8') as handle:
        for row in csv.DictReader(handle):
            t=float(row['Jt'])
            if t in (0.,.01,.1,.5,.95,1.,1.5,10.,50.,100.):
                reference[row['model'],t]=float(row['D'])
    present=sorted({t for _,t in reference})
    if len(present)<6:
        raise RuntimeError('Experiment 003 comparison grid not available')
    pulse=next(model.encodings())
    factors=pulse.states(model.evolve(present))
    for region,algebra in model.regions.items():
        m=cq_observation(algebra,reduce(algebra,factors),model.checks)
        for t,value in zip(present,m['D']):
            if (region,t) in reference:
                merge(model.checks, experiment_003_trace_distance=abs(value-reference[region,t]))


def common_row(tag,model,desc,access):
    cfg=model.config
    return {'config':tag,'encoding':desc['encoding'],'family':desc['family'],'access':access,
            'majoranas':len(model.regions[access].indices),'support':list(model.regions[access].indices),'N':cfg.parts.n,
            'seed':cfg.parts.seed,'eta':cfg.eta,'mu':cfg.mu,'phi':desc['phi'],'average_injected_energy':desc['average_injected_energy']}


def metrics_for(model,encoding,wave):
    factors=encoding.states(wave)
    return {access:cq_observation(algebra,reduce(algebra,factors),model.checks)
            for access,algebra in model.regions.items()}


def amplification_rows(common,times,m,states,windows,checks):
    candidates=[0.,.00001,.001,.01,.1,.5,1.,10.,30.,50.,100.,float(times[np.argmax(m['D'])])]
    candidates.extend(r[k] for r in windows if r['qualifies'] and r['epsilon']==.01 and r['delta']==.05
                      for k in ('T_lock','T_unlock','T_end'))
    idx=np.unique([int(np.argmin(abs(times-t))) for t in candidates])
    rows=[]
    budgets={n:amplification(m,n) for n in (*COPIES,2)}
    for i in idx:
        first,second=(block_matrix(bit,i) for bit in states)
        exact=product_exact(first,second,2)
        if exact is not None:
            ex=budgets[2]
            merge(checks, exact_product_bounds=max(0.,.5+.5*exact-ex['snapshot_P_guess_upper'][i]-2e-7,
                                                  ex['independent_P_guess'][i]-(.5+.5*exact)-2e-10,
                                                  ex['fidelity_D_lower'][i]-exact-2e-7))
        for copies in COPIES:
            values={key:float(value[i]) for key,value in budgets[copies].items()}
            merge(checks, product_bound_ordering=max(0.,values['independent_P_guess']-values['snapshot_P_guess_upper']-2e-7))
            rows.append({**common,'Jt':float(times[i]),'copies':copies,**values,
                         'exact_product_D':float(m['D'][i]) if copies==1 else None,
                         'exact_two_copy_D_control':exact if copies==1 else None})
    return rows


def analyse(tag,model,enc,times,wave,data,full=True):
    desc=model.describe(enc)
    check_evolution(model,enc,wave,times,desc,model.checks)
    if full:
        pilot=metrics_for(model,enc,wave)
        extra=crossing_times(times,pilot.values(),depth=2)
        if extra:
            order=np.argsort(np.r_[times,extra])
            times=np.r_[times,extra][order]
            wave=np.concatenate((wave,model.evolve(extra)),axis=0)[order]
    factors=enc.states(wave)
    for access,algebra in model.regions.items():
        common=common_row(tag,model,desc,access)
        states=reduce(algebra,factors)
        m=cq_observation(algebra,states,model.checks)
        physical_initial=float(m['D'][0])
        if enc.family!='IV':
            merge(model.checks, local_encoding_hiding=physical_initial)
            for field,v in (('D',0.),('F',1.),('fidelity_root_gap',0.),('p0',.5),('p1',.5)):
                m[field][0]=v
        desc[f'initial_D_{access}']=physical_initial
        if enc.family=='IV':
            merged=tuple((sum(bit),) for bit in states)
            bare=cq_observation(algebra,tuple((x[0][:1],) for x in merged),model.checks)
            desc[f'initial_quantum_only_D_{access}']=float(bare['D'][0])
            merge(model.checks, public_instrument_nonselective_hiding=bare['D'][0])
        peak=int(np.argmax(m['D']))
        windows=summarize_windows({**common,'peak_D':float(m['D'][peak]),'peak_Jt':float(times[peak]),
                                   'initial_D':float(m['D'][0])},times,m)
        data['unlocking_windows' if full else 'parameter_optimization'].extend(windows)
        if not full:
            continue
        data['amplification'].extend(amplification_rows(common,times,m,states,windows,model.checks))
        compare,frozen,energy,work,word=decoder_columns(model,algebra,states,factors,m,peak,model.checks)
        for i,t in enumerate(times):
            data['dynamics'].append({**common,'Jt':float(t),'D':float(m['D'][i]),'P_guess':.5+.5*m['D'][i],'F_squared':m['F'][i],
                                     'fidelity_root_gap':m['fidelity_root_gap'][i],
                                     'P_plus_given_bit0':m['p0'][i],'P_plus_given_bit1':m['p1'][i],'public_only_D':m['public_D'][i],
                                     'energy_P_guess':compare['energy'][i],'best_even_word_P_guess':compare['fixed_even_word'][i],
                                     'energy_0':energy['energy'][0,i],'energy_1':energy['energy'][1,i],
                                     'E_total_above_ground_0':desc['injected_energy_0'],'E_total_above_ground_1':desc['injected_energy_1'],
                                     'passive_work':0.,'fixed_rotation_total_work0':work[0,i],'fixed_rotation_total_work1':work[1,i]})
            data['decoders'].append({**common,'Jt':float(t),'calibration_Jt':float(times[peak]),'fixed_even_word':list(word),
                                     'Helstrom':.5+.5*m['D'][i],'public_only':.5+.5*m['public_D'][i],
                                     **{name:v[i] for name,v in compare.items()},
                                     **{f'{name}_frozen_classifier':v[i] for name,v in frozen.items()},
                                     'energy_0_after_fixed_rotation':energy['energy_fixed_rotation'][0,i],
                                     'energy_1_after_fixed_rotation':energy['energy_fixed_rotation'][1,i],
                                     'bit_independent_fixed_angle':np.pi/8})
    if full:
        data['encoding_properties'].append({**desc,'config':tag})
        data['short_time'].extend(scaling(model,enc,tag,model.checks))


def selected_candidates(rows):
    # Nominal moderate target. Prefer a long hidden prefix, then a long usable
    # interval, with instance count as a tie-breaker. Keep B as the main reference.
    group=[r for r in rows if r['epsilon']==.01 and r['delta']==.05 and r['config']=='B' and r['qualifies']]
    if group:
        best=max(group,key=lambda r:(r['T_lock'],r['delta_unlock'],-r['copies']))
        restricted=max((r for r in group if r['access']=='I'),
                       key=lambda r:(r['T_lock'],r['delta_unlock'],-r['copies']),default=best)
        inexpensive=min(group,key=lambda r:(r['copies'],r['T_unlock'],-r['delta_unlock']))
        selected=[]
        for rationale,row in (('longest_hidden_prefix',best),('longest_restricted_right_prefix',restricted),
                              ('earliest_window_at_lowest_budget',inexpensive)):
            if not any(all(old[k]==row[k] for k in ('encoding','access','copies')) for old in selected):
                selected.append({**row,'selection_rationale':rationale})
        return selected
    fallback=[r for r in rows if r['config']=='B' and r['encoding']=='II_unitary' and
              r['access']=='II' and r['epsilon']==.01 and r['delta']==.05 and r['copies']==100]
    return fallback[:1]


def robustness(model,encodings,candidates):
    rows=[]
    cache={}
    for idx,candidate in enumerate(candidates):
        encoding=encodings[candidate['encoding']]
        access=candidate['access']
        copies=candidate['copies']
        if candidate['qualifies']:
            lock,t0,t1=(candidate[k] for k in ('T_lock','T_unlock','T_end'))
        else:
            lock=candidate['T_lock'] or 0.
            peak=candidate['peak_Jt']
            t0,t1=max(lock,peak-.25),min(float(initial_grid()[-1]),peak+.25)
        prefix=np.unique(np.r_[0.,np.linspace(0.,lock,31),initial_grid()[initial_grid()<=lock]])
        late=np.linspace(t0,t1,45)
        times=np.r_[prefix,late]
        orig=reduce(model.regions[access],encoding.states(model.evolve(times)))
        index=len(prefix)+len(late)//2
        effects=[]
        for first,second in zip(*orig):
            e,V=np.linalg.eigh(first[index]-second[index])
            keep=V[:,e>1e-14]
            effects.append(keep @ keep.conj().T)
        calibration=effect_probabilities(block_matrix(orig[0],index),block_matrix(orig[1],index))
        frozen_decision=fit_count_decision(*calibration,copies)
        nominal=model.config
        settings=[('heldout_disorder',seed,nominal.eta,nominal.mu,0.,0.,0.,0.,0.) for seed in SEEDS[1:]]
        settings.extend((name,7,eta,mu,angle,clock,flip,prep,phase) for name,eta,mu,angle,clock,flip,prep,phase in (
            ('reference',nominal.eta,nominal.mu,0.,0.,0.,0.,0.),
            ('eta_minus_.05',nominal.eta-.05,nominal.mu,0.,0.,0.,0.,0.),
            ('mu_plus_5_percent',nominal.eta,nominal.mu*1.05,0.,0.,0.,0.,0.),
            ('minus_2_percent_time',nominal.eta,nominal.mu,0.,-.02,0.,0.,0.),
            ('plus_2_percent_time',nominal.eta,nominal.mu,0.,.02,0.,0.,0.),
            ('measurement_flip_1_percent',nominal.eta,nominal.mu,0.,0.,.01,0.,0.),
            ('preparation_ground_admixture_2_percent',nominal.eta,nominal.mu,0.,0.,0.,.02,0.),
            ('local_dephasing_2_percent',nominal.eta,nominal.mu,0.,0.,0.,0.,.02),
            ('angle_plus_.02_radians',nominal.eta,nominal.mu,.02,0.,0.,0.,0.)))
        for label,seed,eta,mu,angle,clock,flip,prep,phase in settings:
            if angle and encoding.family=='IV':
                continue
            key=seed,eta,mu
            if key not in cache:
                cache[key]=model if key==(7,nominal.eta,nominal.mu) else ReleaseModel(
                    configuration(build_parts(nominal.parts.n,nominal.parts.a,seed),eta,mu),model.names)
            actual=cache[key]
            chosen=next(e for e in actual.encodings() if e.name==encoding.name)
            if angle and chosen.angle is not None:
                phi=chosen.angle
                abc=[]
                for (bit,) in chosen.coefficients:
                    matrix=bit*(np.sin(phi+angle)/np.sin(phi))
                    matrix[0,0]=np.cos(phi+angle)
                    abc.append((matrix,))
                chosen=replace(chosen,coefficients=tuple(abc),angle=phi+angle)
            elif angle:
                abc=[]
                for (bit,) in chosen.coefficients:
                    # I perturbs the local flip in the equivalent half-identity,
                    # half-flip channel. II perturbs the one deterministic flip.
                    matrix=bit.copy()
                    matrix[:,-1]*=np.cos(angle)
                    matrix[0,-1]=-1j*np.sin(angle)/np.sqrt(bit.shape[1])
                    abc.append((matrix,))
                chosen=replace(chosen,coefficients=tuple(abc))
            algebra=actual.regions[access]
            states=reduce(algebra,chosen.states(actual.evolve(times*(1+clock))))
            if phase:
                n=nominal.parts.n
                B=compact_word(algebra,tuple(n+i for i in nominal.parts.operators[model.names[2]].indices))
                states=tuple(tuple((1-phase)*rho+phase*B@rho@B for rho in bit) for bit in states)
            if prep:
                g=algebra.ensemble(actual.config.ground[None,:,None])[0]
                states=tuple(tuple((1-prep)*rho+prep*g*(1/len(bit)) for rho in bit) for bit in states)
            signal=cq_observation(algebra,states,actual.checks)
            frozen=np.asarray([sum(np.einsum('tij,ji->t',rho,E).real for rho,E in zip(bit,effects)) for bit in states])
            updated=effect_probabilities(block_matrix(states[0],index),block_matrix(states[1],index))
            for mode,prob in [('frozen',frozen),('recalibrated',None),('time_calibrated_Helstrom',np.array([signal['p0'],signal['p1']]))]:
                if prob is None:
                    from scipy.linalg import block_diag
                    matrices=[block_matrix(bit,index) for bit in states]
                    vals,V=np.linalg.eigh(matrices[0]-matrices[1])
                    projector=V[:,vals>1e-14]@V[:,vals>1e-14].conj().T
                    full=tuple(np.stack([block_matrix(bit,i) for i in range(len(times))]) for bit in states)
                    prob=np.asarray([np.einsum('tij,ji->t',rho,projector).real for rho in full])
                    merge(actual.checks, recalibrated_effect=np.max(abs(prob[:,index]-updated)))
                probabilities=flip+(1-2*flip)*np.clip(prob,0,1)
                if mode=='time_calibrated_Helstrom':
                    observed=independent_guess(*probabilities,copies)
                    decision=(None,None)
                else:
                    decision=frozen_decision if mode=='frozen' else fit_count_decision(*probabilities[:,index],copies)
                    observed=fixed_count_guess(*probabilities,copies,decision)
                optimistic=amplification(signal,copies)['snapshot_P_guess_upper']
                minimum=float(np.min(observed[len(prefix):]))
                early=float(np.max(optimistic[:len(prefix)]))
                rows.append({'candidate':idx,'reference_qualified':candidate['qualifies'],'encoding':encoding.name,'access':access,'setting':label,'seed':seed,'eta':eta,'mu':mu,
                             'copies':copies,'mode':mode,'T_lock':lock,'T_unlock':t0,'T_end':t1,'early_guess_upper':early,
                             'minimum_late_guess':minimum,'passes':early<=.51+1e-10 and minimum>=.95-1e-10,
                             'count_threshold':decision[0],'count_direction':decision[1],
                             'angle_error':angle,'clock_fraction_error':clock,'measurement_flip':flip,
                             'preparation_mixture':prep,'dephasing_probability':phase})
    for actual in cache.values():
        validated(actual.checks)
    return rows


def select_attacks(model,encodings,candidates):
    cases={(n,a,t) for n,a,t in product((*PRIMARY,'III_opposite_A1'),('I','II','III'),(.01,.1,.5,1.))}
    for r in candidates:
        if r['qualifies']:
            cases.add((r['encoding'],r['access'],r['T_lock']))
    rows=attack_table('B',model,encodings,sorted(cases),model.checks)
    for row in rows:
        match=next((r for r in candidates if r['qualifies'] and all(r[k]==row[k] for k in ('encoding','access','copies')) and
                    r['T_lock']==row['early_cutoff_Jt']),None)
        row['at_selected_lock_budget']=bool(match)
        row['exceeds_selected_early_target']=bool(match and row['P_guess']>.5+match['epsilon']+1e-10)
        row['evaluation_phase']='early'
    late_cases={(r['encoding'],r['access'],(r['T_unlock']+r['T_end'])/2) for r in candidates if r['qualifies']}
    later=attack_table('B',model,encodings,sorted(late_cases),model.checks)
    for row in later:
        row['evaluation_phase']='late_midpoint'
        row['at_selected_late_budget']=any(r['qualifies'] and all(r[k]==row[k] for k in ('encoding','access','copies'))
                                           for r in candidates)
    rows.extend(later)
    return rows


TABLES=('encoding_properties','dynamics','decoders','amplification','short_time','unlocking_windows','parameter_optimization',
        'early_access_attacks','hamiltonian_controls','robustness')


def run(output):
    started=perf_counter()
    output.mkdir(parents=True,exist_ok=True)
    data={name:[] for name in TABLES}
    models={}; validation={}; times=initial_grid()
    for tag,(n,a,names) in REFERENCES.items():
        print(f'Reference {tag}: validating encodings and sampled evolution',flush=True)
        model=ReleaseModel(configuration(build_parts(n,a)),names)
        models[tag]=model
        wave=model.evolve(times)
        if tag=='A':
            reference_003(model)
        for enc in model.encodings():
            analyse(tag,model,enc,times,wave,data)
        validated(model.checks)
        validation[tag]=model.checks
    reference_done=perf_counter()-started
    model=models['B']
    encodings={e.name:e for e in model.encodings()}
    nominal=[r.copy() for r in data['unlocking_windows']]
    data['parameter_optimization'].extend(nominal)
    print('Reference validation passed. Testing Hamiltonian perturbations and early local instruments.',flush=True)
    for i,(eta,mu) in enumerate(((.9,MU),(1.,.05),(1.,.125),(.9,.1))):
        alt=ReleaseModel(configuration(model.config.parts,eta,mu),model.names)
        wave=alt.evolve(times)
        for enc in alt.encodings(False):
            analyse(f'B_scan_{i}',alt,enc,times,wave,data,full=False)
        validation[f'B_scan_{i}']=alt.checks
        validated(alt.checks)
    pareto(data['unlocking_windows'])
    pareto(data['parameter_optimization'])
    candidates=selected_candidates(data['unlocking_windows'])
    data['early_access_attacks']=select_attacks(model,encodings,candidates)
    for name in PRIMARY:
        data['hamiltonian_controls'].extend(controls('B',model,encodings[name],model.checks))
    for row in data['early_access_attacks']:
        if row['attack']=='early_fixed_local_pulse':
            data['hamiltonian_controls'].append({'config':'B','encoding':row['encoding'],'access':row['access'],
                                                'model':'B_restricted_Bob_pulse','scale':1.,'laboratory_Jt':row['early_cutoff_Jt'],
                                                'effective_Jt':row['early_cutoff_Jt'],'P_guess':row['P_guess'],'copies':row['copies'],
                                                'assumption':'Fixed accessible even pulse, with H and Alice subsystem unchanged'})
    validated(model.checks)
    print('Evaluating held-out disorder and normalized control errors.',flush=True)
    data['robustness']=robustness(model,encodings,candidates)
    for name,rows in data.items():
        write(output,name,rows)
    from experiments.plot_experiment_008 import plots
    figures=plots(output,data,candidates)
    metadata={'revision':repository_commit(),'python':python_version(),'numpy':np.__version__,'scipy':scipy.__version__,
              'reference_archive':'Experiments 003, 004, 006 and 007; no Experiment 005 found in this checkout',
              'reference_settings':{tag:{'N':n,'partition':a,'operators':names,'seed':7,'eta':1.,'mu':MU,'J':1.}
                                    for tag,(n,a,names) in REFERENCES.items()},
              'matrix_tolerance':TOL,'validation':validation,'units':'Jt/ℏ; energies in J','base_times':times.tolist(),
              'refinement':'Two interior samples per straddled interval for single-copy and selected product thresholds',
              'copies':COPIES,'rotation_angles':PHIS,'matched_support_seed_base':8027,'heldout_seeds':SEEDS[1:],
              'timing_caveat':'Sampled passive bounds and explicit local attack lower bounds; no guarantee between samples or against optimal adaptive control',
              'candidate_selection':'Nominal epsilon .01 and delta .05. B: longest hidden prefix, longest restricted-right prefix, and earliest release at lowest budget.',
              'reference_seconds':reference_done,'runtime_seconds':perf_counter()-started,
              'row_counts':{k:len(v) for k,v in data.items()},'candidates':candidates,'figures':figures}
    from experiments.experiment_008_report import report
    metadata.update(report(output,data,metadata))
    (output/'experiment_008_metadata.json').write_text(json.dumps(metadata,indent=2,allow_nan=False,default=lambda x:x.item())+'\n',encoding='utf-8')
    print(f"Experiment 008 completed in {metadata['runtime_seconds']:.1f} s",flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    run(parser.parse_args().output_dir)


if __name__=='__main__':
    main()
