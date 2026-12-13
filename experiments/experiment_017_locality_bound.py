"""Experiment 017. Continuous active locality bounds and numerical controls."""

import argparse
import csv
from dataclasses import replace
import json
from math import lgamma, log
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.sparse.linalg import expm_multiply

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_008_windows import amplification, intervals
from experiments.experiment_009_physics import trajectory
from experiments.experiment_009_robust_temporal_release import Study
from experiments.experiment_015_operator_growth import CliffordBasis
from experiments.experiment_015b_interaction_sweep import archive_profiles, reference
from experiments.experiment_016_active import active_families
from experiments.experiment_017_models import (
    direct_shortcut, distance, fermion_chain, parity_diagonal, path_transfer, spectral_norm, spin_chain,
    validate_chain, validate_fermion_marginal,
)
from experiments.experiment_017_strategies import (
    Evolution, finite_attacks, fixed_axes, one_slot, permute_boundary_first, two_registers,
)


G = 1.
TOL = 1e-8
BUDGETS = (1,10,100,1000,100000)
P_HIDE = .51
P_RELEASE = .95
HORIZON = 8.
THEOREM = 'experiment_017_theorem.md'
TABLES = ('archive','chains','passive','active','process','composition','certified','controls','release','driven')


def delta(t,links,copies=1,hbar=1.):
    t = np.asarray(t,dtype=float)
    if not len(links):
        return np.ones_like(t)
    if not all(links):
        return np.zeros_like(t)
    constant = log(copies)+sum(log(2*g/hbar) for g in links)-lgamma(len(links)+1)
    with np.errstate(divide='ignore'):
        return np.exp(np.minimum(0.,constant+len(links)*np.log(t)))


def endpoint(d,copies,g=G,hbar=1.):
    target = 2*P_HIDE-1
    return (hbar/(2*g))*np.exp((log(target)+lgamma(d+1)-log(copies))/d)


def perturbation_bound(t,ideal,interaction_upper,hbar=1.):
    return np.minimum(1.,ideal+2*t*interaction_upper/hbar)


def p_guess(distance):
    return .5+.5*distance


def record(checks,key,error):
    checks[key] = max(checks.get(key,0.),float(error),0.)


def replay_016(out,checks):
    path = ROOT/'results'/'experiment_016_active.csv'
    with path.open(encoding='utf-8',newline='') as f:
        target = next(r for r in csv.DictReader(f) if (r['profile'],r['seed'],r['family'],r['normalization'],
            r['fraction_of_lock'],r['strategy'])==('009_opposite_b01','7','SYK','native','0.9','single projective'))
    model,enc,_ = reference(Study(),archive_profiles()[0],7)
    clock = float(target['clock'])
    test = next(r for r in active_families(model,CliffordBasis(model.majoranas),model.basis,clock,100000)
                if r['strategy']=='single projective')
    _,signal = trajectory(model,enc,'I',np.array([clock]),checks)
    passive_upper = float(amplification(signal,100000)['snapshot_P_guess_upper'][0])
    archived = float(target['budget_success'])
    record(checks,'archive_replay',abs(archived-test['budget_success']))
    assert passive_upper<P_HIDE<test['budget_success']
    out['archive'].append(dict(profile='009_opposite_b01',family='SYK',seed=7,copies=100000,clock=clock,
        elapsed=test['elapsed_with_hardware'],old_certified_endpoint=float(target['passive_lock']),
        archived_active=archived,reproduced_active=test['budget_success'],passive_collective_upper=passive_upper))


def chain_grid(length):
    cert = endpoint(length-1,1)
    return np.unique(np.r_[0.,np.linspace(0.,HORIZON,161),cert*np.array([.2,.5,.8,1.])])


def evaluate_chain(chain,out,checks):
    H = chain.H
    engine = Evolution.build(H)
    errors = validate_chain(chain,G,TOL)
    if chain.majoranas:
        p = parity_diagonal(chain.dims[-1])
        errors['fermionic_instrument_parity'] = max(float(np.max(abs(A*(p[:,None]-p))))
                                                   for A in fixed_axes(chain.dims[-1]))
    for key,value in errors.items():
        record(checks,key,value)
    g = (G,)*(chain.length-1)
    common = dict(model=chain.name,length=chain.length,distance=chain.length-1,dimension=len(H))
    cert = endpoint(chain.length-1,1)
    out['chains'].append(dict(common,max_link_norm=max(spectral_norm(v) for v in chain.links),
        max_local_norm=max(spectral_norm(h) for h in chain.onsite),
        measured_initial_outside_A=errors['initial_outside_A'],**{k:v for k,v in errors.items()
        if k!='initial_outside_A'}))
    grid = chain_grid(chain.length)
    passive = []
    for clock in grid:
        wave = engine.at(clock)@chain.initial
        rhos = chain.marginals(wave)
        D = distance(rhos)
        bound = float(delta(clock,g))
        record(checks,'passive_vs_theorem',D-bound)
        for r in rhos:
            record(checks,'density_trace',abs(np.trace(r)-1.))
            record(checks,'density_negative',-np.linalg.eigvalsh(r)[0])
        record(checks,'state_normalization',np.max(abs(np.sum(abs(wave)**2,axis=0)-1.)))
        if chain.name in ('spin','fermion dual rail','static block'):
            analytic = path_transfer(chain.length,clock,G if chain.name=='spin' else G/2)
            record(checks,'uniform_path_formula',abs(D-analytic))
        if any(abs(clock-x)<1e-12 for x in (0.,.5,1.,2.,4.)):
            alternate = expm_multiply(-1j*clock*H,chain.initial)
            record(checks,'independent_evolution',np.max(abs(alternate-wave)))
            if chain.majoranas:
                for sites in (chain.boundary,tuple(range(1,chain.length))):
                    record(checks,'fermionic_reduction',validate_fermion_marginal(chain,wave,sites))
        passive.append(p_guess(D))
        out['passive'].append(dict(common,clock=clock,trace_distance=D,guess=p_guess(D),
                                  theorem_D=bound,theorem_guess=p_guess(bound)))
    times = np.unique(np.r_[0.,np.linspace(0.,HORIZON,21),cert*np.linspace(.1,1.5,14)])
    for clock in times:
        bound = float(delta(clock,g))
        attacks = finite_attacks(chain.dims,chain.initial,engine.at,clock)
        by_name = {r['strategy']:r['trace_distance'] for r in attacks}
        record(checks,'coherent_memory_order',by_name['single projective']-by_name['coherent parity probe'])
        record(checks,'classical_memory_order',by_name['single erased record']-by_name['single projective'])
        for row in attacks:
            record(checks,'finite_active_vs_theorem',row['trace_distance']-bound)
            record(checks,'instrument_trace',row['record_norm_residual'])
            out['active'].append(dict(common,clock=clock,theorem_D=bound,theorem_guess=p_guess(bound),
                                      guess=p_guess(row['trace_distance']),**row))
    if chain.name=='spin' and chain.length in (2,3,4):
        process_study(chain,engine,common,cert,g,out,checks)
    if chain.name=='spin' and chain.length in (2,3):
        for clock in np.unique(np.r_[np.linspace(0.,4.,17),endpoint(chain.length-1,2)]):
            b = float(delta(clock,g,2))
            for row in two_registers(chain,engine,clock):
                record(checks,'joint_memory_vs_theorem',row['trace_distance']-b)
                record(checks,'instrument_trace',row['record_norm_residual'])
                out['composition'].append(dict(common,copies=2,clock=clock,bound=b,
                    theorem_guess=p_guess(b),guess=p_guess(row['trace_distance']),**row))
    result = release_row(grid,np.asarray(passive),cert)
    above = result['first_sample_above_51']
    if above is not None:
        if chain.name in ('spin','fermion dual rail','static block') and chain.length in (2,3):
            rate = G if chain.name=='spin' else G/2
            level = 2*P_HIDE-1
            root = np.arcsin(np.sqrt(level))/rate if chain.length==2 else np.sqrt(2)*np.arcsin(level**.25)/rate
            result.update(passive_crossing=float(root),passive_crossing_method='exact first crossing')
        else:
            root = brentq(lambda t:p_guess(distance(chain.marginals(engine.at(t)@chain.initial)))-P_HIDE,
                          result['sampled_passive_endpoint'],above,xtol=1e-12)
            result.update(passive_crossing=root,passive_crossing_method='root of first sampled crossing bracket')
    out['release'].append(dict(common,**result))


def process_study(chain,engine,common,cert,links,out,checks):
    for clock in (0.,cert/2,cert,2*cert,.65,1.25,2.):
        mid = engine.at(clock/2)@chain.initial
        U,state = permute_boundary_first(engine.at(clock/2),mid,chain.dims)
        r = one_slot(U,state)
        bound = float(delta(clock,links))
        attacks = finite_attacks(chain.dims,chain.initial,engine.at,clock)
        lower = max(a['trace_distance'] for a in attacks if a['strategy'] in
                    ('passive','single projective','coherent parity probe','midpoint unitary'))
        record(checks,'SDP_primal_PSD',-r['primal_min_slack'])
        record(checks,'SDP_dual_PSD',-r['dual_min_slack'])
        record(checks,'SDP_duality_order',-r['duality_gap'])
        record(checks,'SDP_causal_normalization',max(r['primal_normalization'],r['process_normalization']))
        record(checks,'SDP_optimum_vs_theorem',r['primal_lower']-bound)
        record(checks,'SDP_tested_vs_upper',lower-r['dual_upper'])
        out['process'].append(dict(common,clock=clock,intervention_clock=clock/2.,finite_lower=lower,
            theorems_upper=bound,intersection_upper=min(bound,r['dual_upper']),**r))


def release_row(grid,values,cert):
    crossed = np.flatnonzero(values>P_HIDE+1e-12)
    last_hidden = int(crossed[0])-1 if len(crossed) else len(grid)-1
    windows = intervals(values>=P_RELEASE-1e-12)
    first,end = windows[0] if windows else (None,None)
    return dict(certified_active_endpoint=cert,sampled_passive_endpoint=float(grid[last_hidden]),
        first_sample_above_51=float(grid[crossed[0]]) if len(crossed) else None,
        first_sample_95=float(grid[first]) if windows else None,
        first_window_end=float(grid[end]) if windows else None,
        first_window_duration=float(grid[end]-grid[first]) if windows else None,
        windows_95=len(windows),peak=float(values.max()),
        conservative_ratio=float(cert/grid[first]) if windows and grid[first]>0 else None,
        complete_windows=' '.join(f'{grid[a]:.6g}:{grid[b]:.6g}' for a,b in windows))


def negative_controls(out,checks):
    chain = spin_chain(4)
    H = chain.H
    boundary = chain.boundary
    g = (G,)*3
    paths = [('protected chain',H,boundary,None),('full access',H,tuple(range(4)),None),
             ('expanded access',H,(2,3),None),('shortcut 0.4 J',H+direct_shortcut(chain,.4),boundary,None),
             ('global acceleration ×3',3*H,boundary,None),
             ('strengthened terminal link ×5',H+4*chain.links[-1],boundary,None),
             ('decoupled middle link',H-chain.links[1],boundary,0.)]
    paths.extend((f'weak nonlocal {strength:g} J',H+direct_shortcut(chain,strength),boundary,
                  spectral_norm(direct_shortcut(chain,strength))) for strength in (.001,.01,.05,.2))
    grid = np.unique(np.r_[np.linspace(0.,HORIZON,161),np.linspace(0.,.55,56),endpoint(3,1)])
    protected = Evolution.build(H)
    for name,Hx,sites,k in paths:
        engine = Evolution.build(Hx)
        for clock in grid:
            wave = engine.at(clock)@chain.initial
            D = distance(chain.marginals(wave,sites))
            ideal = float(delta(clock,g))
            correction = float(perturbation_bound(clock,ideal,k)) if k is not None else None
            if name=='decoupled middle link':
                correction = 0.
            active = None
            if len(sites)<=2 and clock<=1.+TOL:
                active = next(r['trace_distance'] for r in finite_attacks(chain.dims,chain.initial,engine.at,clock,sites)
                              if r['strategy']=='single projective')
            if correction is not None:
                record(checks,'perturbed_certificate',max(D,active or 0.)-correction)
                if k and active is not None:
                    match = next(r['trace_distance'] for r in finite_attacks(chain.dims,chain.initial,protected.at,clock)
                                 if r['strategy']=='single projective')
                    record(checks,'same_policy_Duhamel',abs(active-match)-2*k*clock)
            out['controls'].append(dict(control=name,clock=clock,accessible_sites=' '.join(str(i+1) for i in sites),
                 passive_D=D,guess=p_guess(D),single_projective_D=active,original_theorem_D=ideal,
                 perturbation_norm=k,corrected_theorem_D=correction,violates_original_certificate=D>ideal+TOL))


def driven_check(out,checks):
    """Time-dependent coupling with an independently known area clock."""
    chain = spin_chain(3)
    H = chain.H
    engine = Evolution.build(H)
    clock_transform = lambda t: .65*t+.35*(1-np.cos(t))
    # at(s) in finite_attacks assumes stationarity. For a driven model use
    # separate propagators over the actual absolute-time intervals.
    from experiments.experiment_017_models import embed,Z
    from experiments.experiment_017_strategies import project,record_distance
    M = embed(Z,chain.dims,chain.boundary)
    for t in np.linspace(0.,4.,25):
        s = t/2.
        left = engine.at(clock_transform(s))
        right = engine.at(clock_transform(t)-clock_transform(s))
        w = engine.at(clock_transform(t))@chain.initial
        active,norm = record_distance(tuple(right@v for v in project(left@chain.initial,M)),chain.dims,chain.boundary)
        D = distance(chain.marginals(w))
        analytic = path_transfer(3,clock_transform(t),G)
        bound = float(delta(clock_transform(t),(G,G)))
        record(checks,'driven_analytic',abs(D-analytic))
        record(checks,'driven_active_area_certificate',active-bound)
        record(checks,'instrument_trace',norm)
        out['driven'].append(dict(clock=t,effective_clock=clock_transform(t),passive_D=D,active_D=active,
                            ordered_envelope_D=bound,uniform_D=float(delta(t,(G,G)))))


def run(output):
    import clarabel
    import cvxpy
    import matplotlib

    output.mkdir(parents=True,exist_ok=True)
    began = perf_counter()
    out = {k:[] for k in TABLES}
    checks = {}
    replay_016(out,checks)
    for length in range(2,7):
        evaluate_chain(spin_chain(length),out,checks)
        print(f'Spin chain L={length} complete',flush=True)
    for length in (2,3,4):
        evaluate_chain(fermion_chain(length),out,checks)
        print(f'Fermionic chain L={length} complete',flush=True)
    for length in (3,4):
        block = spin_chain(length,internal=True)
        evaluate_chain(replace(block,name='static block',onsite=tuple(np.zeros_like(h) for h in block.onsite)),out,checks)
        evaluate_chain(block,out,checks)
        print(f'Matched internal block L={length} complete',flush=True)
    negative_controls(out,checks)
    driven_check(out,checks)
    for d in range(1,25):
        for copies in BUDGETS:
            cert = endpoint(d,copies)
            record(checks,'endpoint_inversion',abs(float(delta(cert,(G,)*d,copies))-(2*P_HIDE-1)))
            out['certified'].append(dict(length=d+1,distance=d,copies=copies,g=G,time=cert,
                                        guess_upper=P_HIDE,evidence='analytic, joint boundary hybrid'))
    check_residuals(checks,TOL)
    for name,rows in out.items():
        columns = tuple(dict.fromkeys(k for r in rows for k in r))
        write_csv(output/f'experiment_017_{name}.csv',columns,rows)
    source = ROOT/'results'/THEOREM
    if source.resolve()!=(output/THEOREM).resolve():
        (output/THEOREM).write_text(source.read_text(encoding='utf-8'),encoding='utf-8')
    from experiments.experiment_017_outputs import publish
    figures = publish(output,out)
    metadata = dict(revision=repository_commit(),validation=checks,tolerance=TOL,seed=None,deterministic=True,
        runtime_s=perf_counter()-began,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
        matplotlib=matplotlib.__version__,cvxpy=cvxpy.__version__,solver='CLARABEL',
        clarabel=clarabel.__version__,archived_replay_seed=7,hbar=1.,link_bound=G,
        horizon=HORIZON,thresholds={'guess_hide':P_HIDE,'guess_release':P_RELEASE},
        table_rows={k:len(v) for k,v in out.items()},figures=figures)
    (output/'experiment_017_metadata.json').write_text(json.dumps(metadata,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(f'Experiment 017 completed in {perf_counter()-began:.1f} s',flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    run(parser.parse_args().output_dir)


if __name__=='__main__':
    main()
