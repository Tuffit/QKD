"""Reproduce passive release and test access, controls and decoder shortcuts."""

import argparse
import csv
import json
from itertools import product
from pathlib import Path
from time import perf_counter

import numpy as np

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_004_static import MU, HamiltonianParts, Operator, build_parts, configuration
from experiments.experiment_008_states import ReleaseModel
from experiments.experiment_009_inference import HELD_OUT, conditionals
from experiments.experiment_009_physics import controlled_model, certified_prefix, prepare, Recipe
from experiments.experiment_009_robust_temporal_release import Study, grid as archive_grid, local_grid
from experiments.experiment_012_operators import adjoint, lift, propagator
from experiments.experiment_015_operator_growth import CliffordBasis, mask
from experiments.experiment_015b_dynamics import Components, SCHEMES, evaluate, centered_rms
from experiments.experiment_015b_interaction_sweep import PROFILES, archive_profiles, grid, reference, reproduce
from experiments.experiment_015b_statistics import paired_interval
from experiments.experiment_016_active import active_families, boundary_bound, evolve, process_bound, readout, split
from experiments.experiment_016_circuits import (
    apply_circuit, circuit_cost, commutator_sum, compile_rotation, generator, matched_generator,
    terms, trotter, validate_exterior,
)
from experiments.experiment_016_readout import (
    access_ladder, density, direct_readouts, native_word_scan, probabilities, restrict_pair, snapshot,
)
from mq_imbalanced import coupling_hamiltonian, joint_majorana_operators
from revival_dynamics import fermion_parity
from scipy.sparse import identity
from symmetry import build_sigma_bilinear, theta_operator, theta_parity
from syk_hamiltonian import generate_couplings, syk_hamiltonian


FAMILIES = ('quadratic','SYK')
CIRCUIT_SEEDS = (7,37,41)
STRENGTHS = (.1,1.,10.)
LATENCY = .01
TABLES = ('archive','paired_reference','baseline','passive','access','active','effects','approximations',
          'native_words','controls','flo','gates','shortcuts','process','robustness')


def archive_sweeps():
    path = ROOT/'results'/'experiment_015b_sweep.csv'
    with path.open(encoding='utf-8',newline='') as file:
        return {(r['profile'],int(r['seed']),r['normalization'],float(r['g'])):r for r in csv.DictReader(file)}


def validated(checks, name, err):
    checks[name] = max(checks.get(name,0.),float(err))


def baseline_row(model, encoding, profile, out, common, archive, checks):
    use_archive = common['profile']==PROFILES[0]
    t = np.unique(np.r_[archive_grid(),local_grid(profile)]) if use_archive else grid(7)
    _,signal,amp,_,stats,policy,curve = evaluate(model,encoding,t,common['copies'],checks,use_archive)
    for key in ('T_lock','T_unlock','T_end','R_lock','late_minimum'):
        validated(checks,'015b_replayed_windows',abs(stats[key]-float(archive['frozen_'+key])))
    knots = np.linspace(0.,stats['T_lock'],91)
    cert,_ = certified_prefix(model,encoding,'I',knots,common['copies'],.01,checks)
    validated(checks,'015b_replayed_certificate',abs(cert-float(archive['certified_T_lock'])))
    out['baseline'].append(dict(common,**stats,certified_T_lock=cert,certified_R=cert/stats['T_unlock']))
    out['passive'].extend(dict(common,clock=float(x),single_optimal=.5+.5*float(D),
        budget_count=float(adaptive),budget_upper=float(upper),frozen_count=float(frozen))
        for x,D,adaptive,upper,frozen in zip(t,signal['D'],amp['independent_P_guess'],amp['snapshot_P_guess_upper'],curve))
    return cert,stats['T_unlock'],policy


def write_access(out,common,model,wave,time,cache,exhaustive,scales):
    out['access'].extend(dict(common,clock=time,**row)
                         for row in access_ladder(model,wave,common['copies'],cache,exhaustive))
    if scales:
        for budget in (1,10,100):
            out['access'].extend(dict(common|{'copies':budget},clock=time,**row)
                                 for row in access_ladder(model,wave,budget,cache,False))


def controls(out,common,model,basis,wave,clock,T,policy,checks):
    radius = np.ptp(model.energies)/2
    F = lift(model.regions['I'],policy.effects[0])
    direct = probabilities(F,density(evolve(model,wave,T)))
    release = float(conditionals(direct[:,None],common['copies'],policy.rule).mean())
    for scale in (1.,2.,4.):
        elapsed = T/scale
        a = evolve(model,wave,scale*elapsed)
        validated(checks,'global_rescale_covariance',np.max(abs(a-evolve(model,wave,T))))
        out['controls'].append(dict(common,strategy='uniform global rescale',scale=scale,clock=elapsed,
           extra_centered_H_norm=(scale-1.)*radius,budget_success=release,nominal_clock=T,
           control_region='full register',relative_speed=T/elapsed))
    for amplitude in (.1,1.):
        scale = 1.+amplitude/radius
        out['controls'].append(dict(common,strategy='capped uniform global rescale',scale=scale,clock=T/scale,
          extra_centered_H_norm=amplitude,budget_success=release,nominal_clock=T,
          control_region='full register',relative_speed=scale))
    # Model B contains actual constant intra-pad perturbations with the same norms.
    for values in active_families(model,basis,wave,clock,common['copies']):
        if values['strategy'].startswith('bounded'):
            out['controls'].append(dict(common,strategy=values['strategy'],clock=clock,nominal_clock=T,
              extra_centered_H_norm=values['assumed_control_strength'],budget_success=values['budget_success'],
              control_region='Bob pad',disturbance=values['disturbance']))


def state_error(a,b):
    return float(np.sqrt(max(0.,1.-min(abs(np.sum(a.conj()*b,axis=0))**2))))


def assess_circuits(out,common,model,basis,initial,times,policy,checks):
    H = model.config.H.toarray()
    n = len(model.majoranas)
    F = lift(model.regions['I'],policy.effects[0]) if policy else None
    if common['family']=='quadratic':
        K = matched_generator(n//2,model.config.mu,common['intra_multiplier'])
        validated(checks,'FLO_declared_generator',np.max(abs(K-generator(basis,H))))
    else:
        hterms = terms(basis,H)
    copy_multiplicity = common['copies']
    valid_targets = sorted(set(times))
    for time in valid_targets:
        wanted = evolve(model,initial,time)
        if common['family']=='quadratic':
            since = perf_counter()
            R,gates,err = compile_rotation(K,time)
            preprocessing = perf_counter()-since
            validated(checks,'givens_matrix',err)
            U = propagator(model,time)
            exact = apply_circuit(basis,gates,np.eye(basis.d))
            phase = np.trace(adjoint(U)@exact)/basis.d
            validated(checks,'FLO_many_body',np.max(abs(exact-phase*U)))
            validated(checks,'FLO_wedge',validate_exterior(basis,R,U,[(0,),(0,1),(0,1,2,3)]))
            for step,(i,j,angle) in enumerate(gates):
                out['gates'].append(dict(common,target=time,step=step,i=i,j=j,angle=float(angle)))
            for target_error,strength in product((1e-2,1e-4),STRENGTHS):
                cost = circuit_cost(gates,target_error,strength,LATENCY)
                x = apply_circuit(basis,gates,initial,cost['angle_bits'])
                row = dict(common,target=time,requested_unitary_precision=target_error,control_strength=strength,
                    preprocessing_s=preprocessing,total_gates_all_copies=cost['gates']*copy_multiplicity,
                    parallel_lanes=copy_multiplicity,state_error=state_error(wanted,x),**cost)
                if F is not None:
                    p = probabilities(F,density(x))
                    row['budget_success'] = float(conditionals(p[:,None],copy_multiplicity,policy.rule).mean())
                out['flo'].append(row)
            if F is not None:
                # A detector after a circuit is a separate readout requirement.
                p = probabilities(F,density(wanted))
                out['shortcuts'].append(dict(common,target=time,strategy='exact FLO',steps=1,
                    gates=len(gates),full_error_bound=0.,state_error=0.,
                    budget_success=float(conditionals(p[:,None],copy_multiplicity,policy.rule).mean())))
            continue
        comm = commutator_sum(hterms)
        for method,k in product(('lie','symmetric'),(1,2,4,8,16)):
            if policy is None and time not in (2.,8.):
                continue
            since = perf_counter()
            x = trotter(basis,hterms,initial,time,k,method)
            elapsed = perf_counter()-since
            gates = k*len(hterms)*(2 if method=='symmetric' else 1)
            row = dict(common,target=time,strategy=method,steps=k,gates=gates,serial_depth_upper=gates,
                state_error=state_error(wanted,x),full_error_bound=min(2.,time*time*comm/k) if method=='lie' else None,
                timings_classical_s=elapsed, terms=len(hterms),total_gates_all_copies=gates*copy_multiplicity,
                assumed_control_strength=10.,serial_pulse_time=time*sum(abs(a) for _,a in hterms)/10.+gates*LATENCY)
            if F is not None:
                p = probabilities(F,density(x))
                row['budget_success'] = float(conditionals(p[:,None],copy_multiplicity,policy.rule).mean())
            out['shortcuts'].append(row)
        if F is not None:
            p = probabilities(F,density(wanted))
            out['shortcuts'].append(dict(common,target=time,strategy='exact diagonalization benchmark',steps=1,
                state_error=0.,budget_success=float(conditionals(p[:,None],copy_multiplicity,policy.rule).mean())))


def main_profiles(out,archive,checks):
    profiles = archive_profiles()
    reproduce(profiles[0],out,checks)
    per_size_cache = {}
    for label,profile in zip(PROFILES,profiles):
        reference_words = {}
        print(f'{label}: seed 7 and 20 held-out disorders',flush=True)
        for seed in (7,*HELD_OUT):
            base,enc,_ = reference(Study(),profile,seed)
            initial = base.basis
            basis = CliffordBasis(base.majoranas)
            out['native_words'].extend(dict(profile=label,seed=seed,copies=profile['copies'],**r)
                for r in native_word_scan(basis,initial,profile['copies'],reference_words))
            components = Components.from_model(base)
            for scheme,(family,g) in product(SCHEMES,zip(FAMILIES,(0.,1.))):
                H,scale = components.mix(g,scheme)
                model = controlled_model(base,H)
                common = dict(profile=label,seed=seed,family=family,normalization=scheme,
                              majoranas=basis.n,copies=profile['copies'],rms=centered_rms(H),intra_multiplier=scale)
                archived = archive[label,seed,scheme,g]
                if seed==7:
                    lock,T,policy = baseline_row(model,enc,profile,out,common,archived,checks)
                    fractions = np.array([0.,.2,.4,.6,.75,.9,.98])
                else:
                    *_,stats,_,_ = evaluate(model,enc,grid(seed),common['copies'],checks)
                    for key in ('T_lock','T_unlock','T_end','R_lock'):
                        expected = archived['frozen_'+key]
                        if expected:
                            validated(checks,'015b_heldout_replayed_windows',abs(stats[key]-float(expected)))
                        elif stats[key] is not None:
                            raise RuntimeError(f'Unexpected 015B window for {label} seed {seed}')
                    lock,T = stats['T_lock'],stats['T_unlock']
                    out['baseline'].append(dict(common,**stats))
                    fractions = np.array([0.,.75,.98])
                initial_D = 2*snapshot(*restrict_pair(model.regions['I'],initial),1)[0]-1.
                for fraction in fractions:
                    clock = float(fraction*lock)
                    wave = evolve(model,initial,clock)
                    if fraction in (0.,.75):
                        write_access(out,common,model,wave,clock,per_size_cache,seed==7 and not clock,seed==7)
                    b,cut = boundary_bound(model,basis,clock,common['copies'],initial_D)
                    for row in active_families(model,basis,initial,clock,common['copies']):
                        out['active'].append(dict(common,clock=clock,fraction_of_lock=float(fraction),passive_lock=lock,
                                  lock_continuously_certified=seed==7,active_upper=b,boundary_norm_upper=cut,**row))
                    if seed==7 and fraction in (0.,.75):
                        rows,signature = direct_readouts(model,basis,wave,clock,T,policy,common['copies'],checks)
                        out['approximations'].extend(dict(common,clock=clock,target=T,**r) for r in rows)
                        out['effects'].append(dict(common,clock=clock,target=T,**signature))
                if seed==7:
                    controls(out,common,model,basis,initial,.75*lock,T,policy,checks)
                    assess_circuits(out,common,model,basis,initial,(T,),policy,checks)
            if seed in (7,73,127):
                print(f'  completed seed {seed}',flush=True)


def four_per_side(seed):
    """The existing archive constructor expects a quartic Alice operator."""
    joint = joint_majorana_operators(2)
    theta = theta_operator(joint)
    couplings = generate_couplings(4,J=1.,seed=seed)
    operators = {}
    for side,name,indices in (('L','b01',(0,1)),('R','b23',(2,3))):
        A = build_sigma_bilinear(joint[side],indices)
        operators[name] = Operator(name,indices,A,theta_parity(A,theta))
    return HamiltonianParts(4,2,seed,joint,couplings,syk_hamiltonian(joint['L'],couplings),
       syk_hamiltonian(joint['R'],couplings),coupling_hamiltonian(joint),theta,fermion_parity(joint),
       identity(joint['dim'],dtype=complex,format='csr'),operators,{},{})


def toy_and_scaling(out,checks):
    for n,seed in product((4,6,8),CIRCUIT_SEEDS):
        a = 2 if n==4 else 4
        config = configuration(four_per_side(seed) if n==4 else build_parts(n,a,seed),eta=.9,mu=MU)
        names = ('b01','b01') if n==4 else ('q0123','b01')
        base = ReleaseModel(config,names)
        base,enc,_ = prepare(base,Recipe('III_opposite_A1',archive='III_opposite_A1'),checks)
        initial = base.basis
        basis = CliffordBasis(base.majoranas)
        components = Components.from_model(base)
        for norm,(family,g) in product(SCHEMES,zip(FAMILIES,(0.,1.))):
            H,scale = components.mix(g,norm)
            model = controlled_model(base,H)
            common = dict(profile='size-control: opposite b01',family=family,seed=seed,
                          normalization=norm,majoranas=2*n,copies=1000,rms=centered_rms(H),intra_multiplier=scale)
            assess_circuits(out,common,model,basis,initial,(.5,2.,8.,16.),None,checks)
            if n!=4 or seed!=7:
                continue
            pad = model.regions['I'].padded
            word = mask(pad.majorana_indices)
            for t in (.4,1.,2.):
                start = evolve(model,initial,t/2)
                permuted = start[pad.indices]*pad.signs[:,None]
                U = propagator(model,t/2)[np.ix_(pad.indices,pad.indices)]*pad.signs[:,None]*pad.signs
                estimate,upper,repair,residual = process_bound(U,permuted)
                validated(checks,'causal_process_normalization',residual)
                a,b = restrict_pair(model.regions['I'],evolve(model,initial,t))
                passive = snapshot(a,b,1)[0]
                evolved = [evolve(model,x,t/2) for x in split(basis,word,start)]
                attack = readout(model.regions['I'],[[x[:,h:h+1] for x in evolved] for h in (0,1)],1)[0]
                validated(checks,'causal_bounds_order',max(0.,attack-upper,passive-upper))
                out['process'].append(dict(common|{'copies':1},clock=t,intervention=t/2,
                    relaxed_sdp_primal=estimate,repaired_dual_upper=upper,dual_repair=repair,
                    parity_preserving_projective=attack,passive=passive, tester_dimension=8))


def robustness(out):
    accesses = [r for r in out['access'] if r['seed']!=7 and r['clock']==0.]
    active = [r for r in out['active'] if r['seed']!=7 and r['fraction_of_lock']==.75]
    for p,scheme,family in product(PROFILES,SCHEMES,FAMILIES):
        for source in ('access','active'):
            rows = [r for r in (accesses if source=='access' else active)
                    if (r['profile'],r['normalization'],r['family'])==(p,scheme,family)]
            fields = ('route','extra_majoranas','budget_achievable') if source=='access' else ('strategy',None,'budget_success')
            parts = {(r[fields[0]],r.get(fields[1])) for r in rows}
            for name,extra in sorted(parts):
                values = [r[fields[2]] for r in rows if (r[fields[0]],r.get(fields[1]))==(name,extra)]
                assert len(values)==20
                mean,lo,hi = paired_interval(values,1607)
                out['robustness'].append(dict(profile=p,normalization=scheme,family=family,comparison=source,
                    strategy=name,extra_majoranas=extra,n=len(values),mean=mean,lo=lo,hi=hi,
                    exceeds_51=sum(v>.51+1e-10 for v in values),
                    exceeds_51_before_endpoint=sum(r[fields[2]]>.51+1e-10 and
                        r['elapsed_with_hardware']<r['passive_lock'] for r in rows if source=='active'
                        and (r[fields[0]],r.get(fields[1]))==(name,extra)) if source=='active' else None))
    for p,scheme,metric in product(PROFILES,SCHEMES,('R_lock','T_lock','T_unlock')):
        subsets = [{r['seed']:r[metric] for r in out['baseline'] if r['seed']!=7
                    and (r['profile'],r['normalization'],r['family'])==(p,scheme,f)} for f in FAMILIES]
        a,b = subsets
        differences = [a[seed]-b[seed] for seed in HELD_OUT if a[seed] is not None and b[seed] is not None]
        mean,lo,hi = paired_interval(differences,1607)
        out['robustness'].append(dict(profile=p,normalization=scheme,family='quadratic minus SYK',
             comparison='paired passive replay',strategy=metric,n=len(differences),mean=mean,lo=lo,hi=hi))
    for p,degree,strategy in product(PROFILES,(2,4),('reselected native word','seed-7 native word and decision')):
        values = [r['success'] for r in out['native_words'] if r['seed']!=7 and
                 (r['profile'],r['word_degree'],r['strategy'])==(p,degree,strategy)]
        mean,lo,hi = paired_interval(values,1607)
        out['robustness'].append(dict(profile=p,normalization='preparation invariant',family='both',
            comparison='native direct recovery',strategy=strategy,word_degree=degree,n=len(values),
            mean=mean,lo=lo,hi=hi,exceeds_51=sum(x>.51+1e-10 for x in values)))


def run(output):
    output.mkdir(parents=True,exist_ok=True)
    out = {k:[] for k in TABLES}
    checks = {}
    started = perf_counter()
    main_profiles(out,archive_sweeps(),checks)
    print('Small causal tester and 8/12/16-Majorana circuit controls',flush=True)
    toy_and_scaling(out,checks)
    robustness(out)
    check_residuals(checks,1e-8)
    for key,rows in out.items():
        columns = tuple(dict.fromkeys(k for r in rows for k in r))
        write_csv(output/f'experiment_016_{key}.csv',columns,rows)
    metadata = dict(revision=repository_commit(),heldout=HELD_OUT,scaling_seeds=CIRCUIT_SEEDS,
        validation=checks,tables={k:len(v) for k,v in out.items()},runtime_s=perf_counter()-started,
        clock_units='Jt/hbar',baseline_seed=7,hardware_strengths=STRENGTHS,gate_latency=LATENCY,
        small_tester='8 Majoranas, one mode accessible, one intervention, parity-relaxed',
        accuracy='equal prior; independent IID preparations except explicitly marked collective bounds')
    from experiments.experiment_016_outputs import publish
    metadata['figures'] = publish(output,out)
    (output/'experiment_016_metadata.json').write_text(json.dumps(metadata,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(f'Experiment 016 completed in {perf_counter()-started:.1f} s',flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    run(parser.parse_args().output_dir)


if __name__=='__main__':
    main()
