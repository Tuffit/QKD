"""Spatially protected SYK cells versus matched quadratic benchmarks."""

import argparse
import csv
import json
import platform
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_017_locality_bound import endpoint as endpoint_017
from experiments.experiment_018_physics import (
    Path as OneParticlePath, car_error, crossing, endpoint, engineered, guessing, honest_decoding, transfer,
)
from experiments.experiment_017_strategies import Evolution
from experiments.experiment_019_cells import (
    Spec, bond, embedded, evolve, hopping, local_disorder, make_device, occupations, reduced_distance,
    regions, rms, size,
)
from experiments.experiment_019_metrics import (
    active, calibrated, growth, holevo_parts, likelihood, local_readout, sampled_metrics, score,
    sector_structure, spatial,
)
from majorana_algebra import majorana_operators


TOL = 1e-8
PILOT = 7
HELD_OUT = tuple(range(1901,1921))
STRENGTHS = (0.,.05,.10,.25,.50,1.,2.)
PHASES = np.linspace(0.,2.,81)
PREP = ('vacuum','filled')
SHORTLIST = (
    Spec('engineered',3,8,'none','engineered',0.),
    Spec('spatial SYK',3,8,'SYK','uniform',.25),
    Spec('hybrid interior',3,8,'SYK','engineered',.10,'interior'),
)
FOLLOWUP = Spec('SYK weak follow-up',3,8,'SYK','uniform',.05)
CANDIDATES = (*SHORTLIST,FOLLOWUP)
PERTURBATIONS = (('independent local disorder','none',0.),('weak links','link',.01),
                 ('strong links','link',.10),('onsite field','onsite',.05),
                 ('weak shortcut','shortcut',.005),('preparation flip','none',.03),('clock uncertainty','none',.05))
TABLES = ('nominal','curves','resources','cells','sectors','spatial','mechanism','growth','active',
          'robustness','budget','negative','readout','pareto','archive')


def check(checks,key,x):
    x = float(x)
    if not np.isfinite(x):
        raise RuntimeError(f'Nonfinite validation residual for {key}')
    if key in ('active_certificate','passive_certificate','envelope_certificate') and x>TOL:
        raise RuntimeError(f'{key} exceeded the proven envelope by {x:.6g}')
    checks[key] = max(checks.get(key,0.),x,0.)


def catalog():
    configurations = []
    for L,m in ((2,4),(2,6),(2,8),(3,4),(3,6),(3,8),(4,6)):
        configurations.extend((Spec('engineered',L,m,'none','engineered',0.),Spec('uniform',L,m,'none','uniform',0.)))
        levels = STRENGTHS if (L,m)==(3,8) else (.10,.25,1.)
        configurations.extend(Spec('spatial SYK',L,m,'SYK','uniform',s) for s in levels)
        configurations.extend(Spec('quadratic RMS',L,m,'quadratic RMS','uniform',s) for s in (.25,1.))
        configurations.append(Spec('quadratic norm',L,m,'quadratic norm','uniform',.25))
        if L>=3:
            levels = STRENGTHS if (L,m)==(3,8) else (.10,.25,.50)
            for place in ('all','interior') if L==3 else ('all','interior','selected'):
                configurations.extend(Spec(f'hybrid {place}',L,m,'SYK','engineered',s,place) for s in levels)
    return [*configurations,FOLLOWUP]


def common(spec,preparation,seed):
    return dict(model=spec.name,length=spec.length,majoranas_per_cell=spec.majoranas,strength=spec.strength,
                family=spec.family,geometry=spec.geometry,placement=spec.placement,
                preparation=preparation,seed=seed)


def finite_or_none(x):
    return float(x) if x is not None and np.isfinite(x) else None


def bond_checks(out,checks):
    for majoranas in (4,6,8):
        p = majoranas//2
        H = bond(p)
        spectrum = np.linalg.eigvalsh(H.toarray())
        check(checks,'full_link_operator_norm',abs(float(max(abs(spectrum)))-2.))
        check(checks,'CAR',car_error(p))
        H4,H2,Hnorm,raw,_ = local_disorder(p,PILOT,0)
        check(checks,'local_rms_match',max(abs(rms(H4)-1),abs(rms(H2)-1)))
        norm = lambda A:float(np.max(abs(np.linalg.eigvalsh(A.toarray()))))
        check(checks,'local_norm_match',abs(norm(H4)-norm(Hnorm)))
        for parity,error,width in sector_structure(H4,majoranas):
            check(checks,'local_sector_projection',abs(error-(1. if p==4 else 0.)))
            out.append(dict(majoranas_per_cell=majoranas,local_parity=parity,
               quadratic_projection_residual=error,sector_energy_width=width,raw_syk_rms=raw,
               syk_norm_at_unit_rms=norm(H4),quadratic_norm_at_unit_rms=norm(H2),
               quadratic_rms_at_matched_norm=rms(Hnorm)))
    chi = tuple(majorana_operators(6))
    for j in (0,1):
        check(checks,'independent_bond_locality',size(hopping(chi,2,j,j+1)-embedded(bond(2),j,3,4,2)))


def validate_device(device,seed,record_rows,checks):
    H = device.H
    values = H.tocoo()
    occ = np.array([i.bit_count() for i in range(H.shape[0])])
    check(checks,'hermiticity',size(H-H.getH()))
    check(checks,'centered_total_energy',abs(H.diagonal().mean()))
    check(checks,'parity',np.max(abs(values.data[(occ[values.row]-occ[values.col])%2==1]),initial=0.))
    check(checks,'complete_cells',abs(H.shape[0]-device.d**device.L))
    for prep in PREP:
        psi = device.initial(prep)
        d = float(holevo_parts(psi[None],device,tuple(range(1,device.L)),signed=True)[0][0])
        check(checks,'initial_complement',d)
        check(checks,'initial_same_parity',abs(occ[np.argmax(abs(psi[:,0]))]%2-occ[np.argmax(abs(psi[:,1]))]%2))
    if device.spec.strength==0:
        check(checks,'lambda_zero',size(H-device.transport))
    if device.shortcut_cap==0:
        check(checks,'link_norm_cap',max(device.edges)-1.)
    if device.spec.strength:
        for ell in device.spec.selected():
            stats = device.local_rows[ell]
            if device.spec.family in ('SYK','quadratic RMS'):
                check(checks,'onsite_rms_by_cell',abs(stats['local_rms']-device.spec.strength))
            elif device.spec.family=='quadratic norm':
                H4,*_ = local_disorder(device.spec.modes,seed,ell)
                target = device.spec.strength*np.max(abs(np.linalg.eigvalsh(H4.toarray())))
                check(checks,'onsite_norm_by_cell',abs(stats['local_norm']-target))
    tag = common(device.spec,'both',seed)
    record_rows['resources'].append(dict(tag,hilbert_dimension=H.shape[0],parity_sector_dimension=H.shape[0]//2,
        modes_per_cell=device.spec.modes,total_modes=device.L*device.spec.modes,
        accessible_modes=device.spec.modes,access='even algebra of final complete cell',
        max_link=float(max(device.edges)),link_norms=' '.join(f'{x:.12g}' for x in device.edges),
        total_link_norm=float(sum(device.edges)),hamiltonian_rms=rms(H),onsite_centered_norm_sum=device.onsite_radius,
        hamiltonian_centered_norm_upper=float(sum(device.edges)+device.onsite_radius),
        copies=1,mode_preparations=device.L*device.spec.modes,output_rail_occupations=2))
    record_rows['cells'].extend(dict(tag,**r) for r in device.local_rows)


def propagation(device,prep,times,checks,worst=False,flip=0.):
    initial = device.initial(prep)
    wave = evolve(device.H,initial,times)
    rhos = regions(wave,device,(device.L-1,))
    if flip:
        rhos = (1-flip)*rhos+flip*rhos[:,::-1]
    traces = np.trace(rhos,axis1=-1,axis2=-2)
    check(checks,'state_normalization',np.max(abs(traces-1.)))
    check(checks,'state_positivity',-min(np.linalg.eigvalsh(rhos).ravel()))
    p = occupations(rhos,device.spec.modes)
    check(checks,'occupation_probability',np.max(abs(p.sum(axis=-1)-1.)))
    collected = honest_decoding(p,1)
    D = reduced_distance(rhos)
    g,q = device.certificate(times,prep,worst=worst)
    bound = g if q is None else np.minimum(g,q)
    check(checks,'envelope_certificate' if worst else 'passive_certificate',np.max(D-bound))
    check(checks,'frozen_below_helstrom',np.max(collected['guess']-(.5+.5*D)))
    return wave,rhos,p,collected,.5+.5*D,bound


def schedule(times,clock,guess):
    admissible = np.flatnonzero((times>=.65*clock-1e-12)&(times<=1.35*clock+1e-12))
    # Snap the quadratic peak deterministically on exact ties.
    ranking = [(round(float(guess[i]),13),-abs(times[i]-clock),i) for i in admissible]
    return max(ranking)[-1]


def activity_metrics(H,transport,initial,wave):
    if H.shape[0] > 4096:
        raise ValueError('declared exact resource ceiling')
    weights = np.array([i.bit_count() for i in range(H.shape[0])])
    initial_N = weights[np.argmax(abs(initial[:,0]))]
    changed = (H-transport)@initial
    return (np.linalg.norm(changed)/np.sqrt(2.),np.linalg.norm(changed[weights!=initial_N])/np.sqrt(2.),
            float(np.max(np.sum(abs(wave[:,weights!=initial_N])**2,axis=1))))


def nominal(out,checks):
    schedules = {}
    cached_targets = {}
    for spec in catalog():
        device = make_device(spec)
        validate_device(device,PILOT,out,checks)
        times = device.clock*PHASES
        for prep in PREP:
            tag = common(spec,prep,PILOT)
            wave,rhos,p,dec,optimal,upper = propagation(device,prep,times,checks)
            key = (spec.length,spec.majoranas,prep)
            if key not in cached_targets:
                bench = make_device(Spec('engineered',spec.length,spec.majoranas,'none','engineered',0.))
                cached_targets[key] = evolve(bench.H,bench.initial(prep),[bench.clock])[0]
            refocus = np.mean(abs(np.einsum('di,tdi->ti',cached_targets[key].conj(),wave))**2,axis=1)
            if spec.family=='none' and prep=='vacuum':
                J = device.edges/2
                check(checks,'quadratic_path',np.max(abs(optimal-guessing(OneParticlePath(J).probability(times),1))))
                if spec.geometry=='engineered':
                    w,_ = engineered(spec.length)
                    check(checks,'PST_regression',np.max(abs(optimal-guessing(transfer(times,w,spec.length-1),1))))
            if spec.length==2 and spec.majoranas==8 and spec.strength in (0.,.25) and prep=='vacuum' and spec.name!='uniform':
                exact = Evolution.build(device.H.toarray()).at(times[31])@device.initial(prep)
                check(checks,'independent_propagation',np.max(abs(exact-wave[31])))
                growth(device,wave,times,tag,out['growth'],check,checks)
            if spec in CANDIDATES or (spec.length==4 and spec.majoranas==6 and spec.strength==.25):
                spatial(device,wave,times,cached_targets[key],tag,out,check,checks)
            norm_action,charged_action,escaped = activity_metrics(device.H,device.transport,device.initial(prep),wave)
            original,structural,cert = device.security_clock(prep)
            i = schedule(times,device.clock,dec['guess'])
            profile = sampled_metrics(times,optimal,dec['guess'])
            if spec.geometry=='engineered' and spec.strength==0 and prep=='vacuum':
                w,_ = engineered(spec.length)
                profile.update(passive_exact=crossing(.51,1,w,spec.length-1),first_95=crossing(.95,1,w,spec.length-1))
                profile['window_95'] = 2*(device.clock-profile['first_95'])
                profile['window_end'] = profile['first_95']+profile['window_95']
            lock = profile.get('passive_exact',profile['passive_lower'])
            t95 = profile['first_95']
            row = dict(tag,**profile,certificate_017=finite_or_none(original),
                certificate_018_or_perturbative=finite_or_none(structural),certified=finite_or_none(cert),
                R_cert=cert/t95 if t95 else None,R_pass=lock/t95 if t95 and lock is not None else None,
                R_pass_upper=(profile.get('passive_exact') or profile['passive_upper'])/t95
                    if t95 and profile['passive_upper'] is not None else None,
                certificate_scope='017 and independently covered 018 reference' if prep=='vacuum' else '017',
                observation_end=float(times[-1]),nominal_clock=float(times[i]),frozen_at_nominal=float(dec['guess'][i]),
                helstrom_at_nominal=float(optimal[i]),early_leakage=float(optimal[10]-.5),
                global_refocus_at_nominal=float(refocus[i]),onsite_action=float(norm_action),
                number_changing_onsite_action=float(charged_action),max_outside_initial_number=escaped,mode_preparations=device.L*device.spec.modes)
            out['nominal'].append(row)
            effects = calibrated(rhos[i],spec.modes)
            if spec in CANDIDATES and prep=='vacuum':
                schedules[spec.name] = (i,effects,row)
                out['readout'].append(dict(tag,clock=times[i],**local_readout(device,rhos[i],check,checks)))
            for k,t in enumerate(times):
                out['curves'].append(dict(tag,clock=t,frozen=float(dec['guess'][k]),conclusive=float(dec['conclusive'][k]),
                    unconditional_correct=float(dec['unconditional_correct'][k]),helstrom=optimal[k],
                    upper=.5+.5*upper[k],reference_refocus=refocus[k],**{name:float(score(E,rhos[k])) for name,E in effects.items()}))
            if spec in CANDIDATES or (spec.length==2 and spec.majoranas==4 and spec.name=='engineered' and prep=='vacuum'):
                threshold = profile.get('passive_exact') or profile['passive_upper']
                around = np.linspace(.72*threshold,1.25*threshold,17) if threshold else np.array([])
                probes = np.unique(np.r_[times[::8],cert,around])
                attack = active(device,device.initial(prep),probes,prep,tag,out['active'],check,checks)
                row.update(first_active_detected=attack[0] if attack else None,
                           active_method=attack[1] if attack else None,active_evidence='sampled finite instruments')
    return schedules


def heldout(out,schedules,checks):
    for spec in CANDIDATES:
        index,effects,_ = schedules[spec.name]
        upper_window = (PHASES>=.65-1e-12)&(PHASES<=1.35+1e-12)
        for seed in HELD_OUT:
            base = make_device(spec,seed)
            base_run = propagation(base,'vacuum',base.clock*PHASES,checks,True)
            for scenario,kind,level in PERTURBATIONS:
                if kind=='none':
                    device = base
                    _,rho,p,dec,opt,_ = base_run
                    if scenario=='preparation flip':
                        rho = (1-level)*rho+level*rho[:,::-1]
                        p = occupations(rho,spec.modes)
                        dec = honest_decoding(p,1)
                        opt = .5+.5*reduced_distance(rho)
                else:
                    device = make_device(spec,seed,kind,level)
                    _,rho,p,dec,opt,_ = propagation(device,'vacuum',device.clock*PHASES,checks,True)
                times = device.clock*PHASES
                _,_,cert = device.security_clock('vacuum',worst=True)
                ordinary = dec['guess']
                nominal_fixed = score(effects['frozen even observable'],rho)
                k = index
                if scenario=='clock uncertainty':
                    slots = np.clip(np.arange(index-2,index+3),0,len(times)-1)
                else:
                    slots = np.array([index])
                peak = max(ordinary[upper_window])
                out['robustness'].append(dict(common(spec,'vacuum',seed),scenario=scenario,level=level,
                    nominal_clock=times[k],frozen_guess=float(np.mean(ordinary[slots])),
                    frozen_worst_clock=float(np.min(ordinary[slots])),frozen_even=float(np.mean(nominal_fixed[slots])),
                    recalibrated=float(np.mean(opt[slots])),rescheduled=float(peak),
                    joint_recalibration_reschedule=float(max(opt[upper_window])),
                    reschedule_clock=float(times[np.flatnonzero(upper_window)[np.argmax(ordinary[upper_window])]]),
                    actual_max_link=float(max(device.edges)),declared_max_link=float(max(device.caps)),
                    worst_declared_shortcut_norm=device.shortcut_cap,certified=finite_or_none(cert),
                    **sampled_metrics(times,opt,ordinary)))
                if scenario=='independent local disorder':
                    for M in (1,10):
                        actual = float(likelihood(p[index],M))
                        if spec.family=='none':
                            check(checks,'budget_018_erasures',abs(actual-float(guessing(p[index][0,0],M))))
                        g,q,c = device.security_clock('vacuum',M,worst=True)
                        out['budget'].append(dict(common(spec,'vacuum',seed),copies=M,clock=times[index],
                            calibrated_count=actual,certified=finite_or_none(c),mode_preparations=M*device.L*spec.modes))
        print(f'{spec.name}: 20 held-out seeds complete',flush=True)


def negatives(out,checks):
    ref = Spec('engineered',3,8,'none','engineered',0.)
    nominal = make_device(ref)
    times = nominal.clock*PHASES
    g0,q0 = nominal.certificate(times,'vacuum')
    for name,opt,kind,level,sites in (
        ('expanded access',ref,'none',0.,(1,2)),('shortcut',ref,'shortcut',.025,(2,)),
        ('stronger last link',ref,'stronger link',0.,(2,)),
        ('cut middle link',Spec('cut',4,6,'none','cut',0.),'none',0.,(3,)),
        ('transport off',Spec('off',3,8,'SYK','off',.25),'none',0.,(2,))):
        device = make_device(opt,PILOT,kind,level)
        wave = evolve(device.H,device.initial('vacuum'),times)
        D,_ = holevo_parts(wave,device,sites)
        if opt.geometry in ('cut','off'):
            check(checks,'disconnected_hides',np.max(D))
        for t,x,b in zip(times,D,np.minimum(g0,q0)):
            out.append(dict(control=name,clock=t,passive=.5+.5*x,
                original_upper=.5+.5*b if opt==ref else None,
                exceeds_original=bool(x>b+TOL) if opt==ref else None,
                declared_original_model_applies=opt.geometry in ('cut','off'),max_link=float(max(device.edges))))


def archives(out,checks):
    with (ROOT/'results'/'experiment_018_timing.csv').open(encoding='utf-8',newline='') as f:
        for row in csv.DictReader(f):
            if row['length']=='64' and row['model']=='engineered PST' and row['copies'] in ('1','100000'):
                w,J = engineered(64)
                M = int(row['copies'])
                current = endpoint(J,M,True)/crossing(.95,M,w,63)
                check(checks,'archive_018_64',abs(current-float(row['R_cert'])))
                out.append(dict(archive='018 L64 certified ratio',copies=M,reference=float(row['R_cert']),reproduced=current))
    with (ROOT/'results'/'experiment_017_release.csv').open(encoding='utf-8',newline='') as f:
        r = next(x for x in csv.DictReader(f) if x['model']=='spin' and x['length']=='3')
    v = float(r['certified_active_endpoint'])
    current = endpoint_017(2,1)
    check(checks,'archive_017',abs(current-v))
    out.append(dict(archive='017 L3 general endpoint',copies=1,reference=v,reproduced=current))


def pareto(out,schedules):
    rows = []
    attacks = {m:[r for r in out['active'] if r['model']==m and r['length']==3 and r['preparation']=='vacuum'
                  and r['majoranas_per_cell']==8]
               for m in schedules}
    shared = set.intersection(*({round(r['clock'],10) for r in group} for group in attacks.values()))
    for model,(i,e,row) in schedules.items():
        held = [x for x in out['robustness'] if x['model']==model]
        frozen = sum(x['frozen_guess']>=.95 for x in held)/len(held)
        parasitic = min(x['certified'] for x in held if x['scenario']=='weak shortcut')
        crossing = min((r['clock'] for r in attacks[model] if round(r['clock'],10) in shared
                        and r['guess']>.51+1e-10),default=None)
        objectives = dict(certified=row['certified'],R_cert=row['R_cert'] or 0.,R_pass_lower=row['R_pass'] or 0.,
            first_active_detected_lower=crossing if crossing is not None else row['observation_end'],peak_frozen=row['peak_frozen'],
            dwell=row['window_95'] or 0.,heldout_frozen_success=frozen,
            worst_parasitic_retention=parasitic/row['certified'],mode_preparations=row['mode_preparations'],
            accessible_modes=row['majoranas_per_cell']//2)
        rows.append(dict(model=model,**objectives,parasitic_absolute=parasitic,active_right_censored=crossing is None,
                         common_active_clock_count=len(shared)))
    minimizers = ('mode_preparations','accessible_modes')
    descriptive = ('model','active_right_censored','parasitic_absolute','common_active_clock_count')
    vectors = np.array([[(1 if k not in minimizers else -1)*v for k,v in r.items() if k not in descriptive] for r in rows])
    for i,r in enumerate(rows):
        dominates = np.all(vectors>=vectors[i]-1e-10,axis=1)&np.any(vectors>vectors[i]+1e-10,axis=1)
        r.update(on_front=not any(dominates),dominated_by='; '.join(rows[j]['model'] for j in np.flatnonzero(dominates)))
    out['pareto'].extend(rows)


def run(output):
    import matplotlib

    started = perf_counter()
    output.mkdir(parents=True,exist_ok=True)
    data = {k:[] for k in TABLES}
    checks = {}
    bond_checks(data['sectors'],checks)
    archives(data['archive'],checks)
    schedules = nominal(data,checks)
    print('Validation and nominal sweep complete',flush=True)
    heldout(data,schedules,checks)
    negatives(data['negative'],checks)
    pareto(data,schedules)
    check_residuals(checks,TOL)
    for table,rows in data.items():
        cols = tuple(dict.fromkeys(k for r in rows for k in r))
        write_csv(output/f'experiment_019_{table}.csv',cols,rows)
    from experiments.experiment_019_outputs import publish
    figures = publish(output,data)
    meta = dict(revision=repository_commit(),runtime_s=perf_counter()-started,tolerance=TOL,validation=checks,
        pilot_seed=PILOT,heldout_seeds=HELD_OUT,lambda_grid=STRENGTHS,phases=[0.,2.,len(PHASES)],
        max_physical_link=1.,hbar=1.,largest_hilbert_dimension=4096,precision='float64/complex128',
        local_conventions='repository gamma^2=1/2, real J_ijkl variance 6/n^3; normalize each local centered RMS, or separately match norm',
        python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__,
        shortlist=[s.__dict__ for s in SHORTLIST],pilot_selected_followup=FOLLOWUP.__dict__,
        active_clocks='every eighth sample, certificate endpoint, 17 points from 0.72 to 1.25 times passive crossing estimate',
        heldout_perturbations=PERTURBATIONS,
        stopping='nominal and held-out through 2 PST times, first contiguous sampled 95% window, no active SDP at the full physical pad',
        clocks='seed-7 occupation maximum on [0.65,1.35] PST, frozen across all held-out seeds',
        table_rows={k:len(r) for k,r in data.items()},figures=figures)
    (output/'experiment_019_metadata.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(f'Experiment 019 completed in {perf_counter()-started:.1f}s',flush=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output-dir',type=Path,default=ROOT/'results')
    run(cli.parse_args().output_dir)


if __name__=='__main__':
    main()
