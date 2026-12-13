"""Engineered dual-rail perfect transfer and active locality certificates."""

import argparse
import csv
import json
import platform
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy
from scipy.sparse.linalg import expm_multiply

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_017_locality_bound import (
    delta, endpoint as endpoint_017, perturbation_bound, replay_016,
)
from experiments.experiment_017_models import distance, parity_diagonal, spectral_norm, validate_fermion_marginal
from experiments.experiment_017_strategies import Evolution, finite_attacks
from experiments.experiment_018_active import spin_sdp, tested
from experiments.experiment_018_physics import (
    BUDGETS, HIDE, LENGTHS, RELEASE, Path, car_error, clean_channel, crossing, cut_transfer_area,
    endpoint, engineered, guessing, honest_decoding, occupation, physical_chain, rail_bound, threshold, transfer,
)
from experiments.experiment_018_robustness import (
    LINK_LEVELS, ONSITE_LEVELS, PARASITIC_LEVELS, ROBUST_LENGTHS, SEEDS, WINDOW, capture, disorder,
    first_crossing, noise_and_clock,
)


TOL = 1e-8
SMALL = (2,3,4)
TABLES = ('timing','links','curves','many_body','active','joint','sdp','disorder','noise','clock','negative','archive')
DERIVATION = 'experiment_018_analytic_derivation.md'
CERTIFICATE_CHECKS = {
    'target_active_bound','joint_active_bound','interacting_active_vs_certificate',
    'interacting_passive_vs_certificate','robust_actual_certificate','robust_worst_certificate',
    'negative_corrected_certificate',
}


def record(checks,key,x):
    if key in CERTIFICATE_CHECKS and x>TOL:
        raise RuntimeError(f'{key}: numerical result exceeded the analytic bound by {x:.6g}')
    checks[key] = max(checks.get(key,0.),float(x),0.)


def resource_row(model,length,copies,edges):
    return dict(model=model,length=length,distance=length-1,copies=copies,
        physical_modes=None if model=='uniform spin' else 2*length,
        majoranas=None if model=='uniform spin' else 4*length,
        mode_preparations=None if model=='uniform spin' else 2*length*copies,
        spin_preparations=length*copies if model=='uniform spin' else None,
        output_modes_read=1 if model=='uniform spin' else 2,maximum_output_measurements=copies,
        max_link=float(max(edges)),total_link=float(sum(edges)))


def exact_rows(length,omega,J,out,checks):
    d = length-1
    edges = 2*J
    target = np.pi/(2*omega)
    path = Path(J)
    for j,g in enumerate(edges,1):
        out['links'].append(dict(length=length,edge=j,hopping=J[j-1],full_norm=g,omega=omega))
    expected_log = d*np.log(2*omega)+scipy.special.gammaln(d+1)
    record(checks,'link_product_log',abs(np.log(edges).sum()-expected_log))
    record(checks,'PST_single_particle',abs(path.probability(target)-1.))
    for copies in BUDGETS:
        lock,t95 = (crossing(q,copies,omega,d) for q in (HIDE,RELEASE))
        cert = endpoint(J,copies,True)
        generic = endpoint(edges,copies)
        uniform = endpoint_017(d,copies)
        for q,t in ((HIDE,lock),(RELEASE,t95)):
            record(checks,'analytic_crossing',abs(guessing(transfer(t,omega,d),copies)-q))
            record(checks,'numerical_crossing',abs(path.probability(t)-threshold(q,copies)))
        record(checks,'edge_certificate',abs(float(delta(generic,edges,copies))-.02))
        record(checks,'refined_certificate',abs(float(rail_bound(cert,J,copies))-.02))
        record(checks,'uniform_max_certificate',abs(float(delta(uniform,np.ones(d),copies))-.02))
        record(checks,'closed_form_edge',abs(generic-(.02/copies)**(1/d)/(4*omega)))
        record(checks,'closed_form_refined',abs(cert-(.01/copies)**(1/d)/omega))
        out['timing'].append(dict(resource_row('engineered PST',length,copies,edges),
            passive_endpoint=lock,first_95=t95,perfect_time=target,window_95=2*(target-t95),
            certified_uniform=uniform,certified_edge=generic,certified_quadratic=cert,certified_active=cert,
            R_pass=lock/t95,R_cert=cert/t95,R_edge=generic/t95,R_uniform=uniform/t95,
            R_pass_perfect=lock/target,R_cert_perfect=cert/target,R_edge_perfect=generic/target,
            R_uniform_perfect=uniform/target,peak_guess=1.,peak_conclusive=1.,
            evidence='exact path and analytic bounds',observation_end=target,
            active_evidence='not simulated' if length not in SMALL else 'no tested intervention crossed'))
    t = np.linspace(0.,2*target,321)
    p = path.probability(t)
    record(checks,'independent_path',np.max(abs(p-transfer(t,omega,d))))
    for x,y in zip(t,p):
        out['curves'].append(dict(model='engineered PST',length=length,copies=1,clock=x,relative_clock=x/target,
            numerical_guess=float(guessing(y,1)),analytic_guess=float(guessing(transfer(x,omega,d),1)),
            edge_upper=.5+.5*float(delta(x,edges)),quadratic_upper=.5+.5*float(rail_bound(x,J))))


def baseline_rows(length,omega,pst,out,checks):
    d = length-1
    target = np.pi/(2*omega)
    times = np.linspace(0.,3*target,1201)
    for model,J in (('uniform spin',np.ones(d)),('uniform fermion',.5*np.ones(d)),
                    ('decoupled',np.where(np.arange(d)==d//2,0.,pst))):
        edges = J if model=='uniform spin' else 2*J
        path = Path(J)
        p = path.probability(times)
        for m in BUDGETS:
            t95,duration = first_crossing(times,guessing(p,m),RELEASE,lambda t:float(guessing(path.probability(t),m)))
            lock,_ = first_crossing(times,guessing(p,m),HIDE,lambda t:float(guessing(path.probability(t),m)))
            cert_u = endpoint_017(d,m)
            cert_e = endpoint(edges,m)
            cert_q = endpoint(J,m,True) if model=='uniform fermion' else None
            cert = cert_q or cert_e
            perfect = np.pi*np.sqrt(d)/(2*J[0]) if length in (2,3) and model!='decoupled' else None
            infinite = not np.isfinite(cert)
            out['timing'].append(dict(resource_row(model,length,m,edges),passive_endpoint=lock,
                first_95=t95,window_95=duration,perfect_time=perfect,certified_uniform=cert_u,
                certified_edge=cert_e if np.isfinite(cert_e) else None,
                certified_quadratic=cert_q,certified_active=cert if not infinite else None,
                R_pass=lock/t95 if lock and t95 else None,R_cert=cert/t95 if t95 else None,
                R_edge=cert_e/t95 if t95 else None,R_uniform=cert_u/t95 if t95 else None,
                R_pass_perfect=lock/perfect if lock and perfect else None,R_cert_perfect=cert/perfect if perfect else None,
                R_edge_perfect=cert_e/perfect if perfect else None,R_uniform_perfect=cert_u/perfect if perfect else None,
                peak_guess=float(guessing(p.max(),m)),peak_conclusive=None,
                evidence='all times hidden if decoupled' if infinite else 'path with numerical crossing brackets',
                observation_end=times[-1],active_evidence='not simulated on this configuration'))
        if model=='decoupled':
            record(checks,'decoupled_transfer',p.max())
        if length in (3,4,8,24):
            for x,y in zip(times[::4],p[::4]):
                out['curves'].append(dict(model=model,length=length,copies=1,clock=x,relative_clock=x/target,
                    numerical_guess=float(guessing(y,1)),analytic_guess=None))


def validate_physical(chain,J,checks):
    dims = chain.dims
    phase = parity_diagonal(len(chain.H))
    from experiments.experiment_017_models import embed
    for j,V in enumerate(chain.links):
        expected = embed(2*J[j]*chain.site_link,dims,(j,j+1))
        record(checks,'full_link_locality',np.max(abs(V-expected)))
        record(checks,'full_link_norm',abs(spectral_norm(V)-2*abs(J[j])))
    terms = (*chain.links,*chain.onsite)
    record(checks,'hermiticity',max(np.max(abs(v-v.conj().T)) for v in terms))
    record(checks,'fermion_parity',max(np.max(abs(v*(phase[:,None]-phase))) for v in terms))
    record(checks,'same_odd_parity',np.max(abs(chain.initial*(phase[:,None]+1.))))
    record(checks,'initial_complement',distance(chain.marginals(chain.initial,tuple(range(1,chain.length)))))


def small_system(length,omega,J,out,checks):
    chain = physical_chain(J)
    validate_physical(chain,J,checks)
    record(checks,'CAR',car_error(2*length))
    T = np.pi/(2*omega)
    engine = Evolution.build(chain.H)
    for t in np.linspace(0.,2*T,49):
        wave = engine.at(t)@chain.initial
        rhos = chain.marginals(wave)
        probs = occupation(rhos)
        d = distance(rhos)
        p = float(transfer(t,omega,length-1))
        record(checks,'many_body_transfer',max(abs(p-d),np.max(abs(probs-clean_channel(p,p)))))
        record(checks,'physical_reduction',validate_fermion_marginal(chain,wave,chain.boundary))
        record(checks,'state_normalization',np.max(abs(np.sum(abs(wave)**2,axis=0)-1.)))
        record(checks,'marginal_positivity',max(-np.linalg.eigvalsh(r)[0] for r in rhos))
        if t in (0.,T) or abs(t-T)<1e-12:
            record(checks,'independent_many_body',np.max(abs(expm_multiply(-1j*t*chain.H,chain.initial)-wave)))
        for copies in BUDGETS:
            stats = honest_decoding(probs,copies)
            record(checks,'multi_copy_erasures',abs(stats['guess']-guessing(p,copies)))
            out['many_body'].append(dict(length=length,copies=copies,clock=t,transfer=p,trace_distance=d,
                **{k:float(v) if np.isfinite(v) else None for k,v in stats.items()}))
    for t in (endpoint(J,1,True),crossing(HIDE,1,omega,length-1),T/2):
        area_D = min(1.,2*cut_transfer_area(J,t))
        power_D = float(rail_bound(t,J))
        record(checks,'cut_area_vs_product',area_D-power_D)
        out['curves'].append(dict(model='cut amplitude diagnostic',length=length,copies=1,clock=t,
            relative_clock=t/T,numerical_guess=.5+.5*area_D,quadratic_upper=.5+.5*power_D))
    results = tested(chain,J,omega,out['active'],out['joint'],checks,record)
    for row in out['timing']:
        if row['model']=='engineered PST' and row['length']==length:
            a = results[row['copies']]
            if a:
                row.update(first_active_demonstrated=a[0],first_active_policy=a[1],
                           first_active_guess=a[2],active_evidence='sampled intervention with repeated binary vote')
    internal = physical_chain(J,interacting=True)
    validate_physical(internal,J,checks)
    evo = Evolution.build(internal.H)
    times = np.linspace(0.,3*T,601)
    estimates = lambda t:np.array(internal.marginals(evo.at(t)@internal.initial))
    rhos = np.stack([estimates(t) for t in times])
    frozen = honest_decoding(occupation(rhos),1)['guess']
    passive = np.array([.5+.5*distance(r) for r in rhos])
    record(checks,'interacting_passive_vs_certificate',np.max(2*passive-1-delta(times,2*J)))
    t95,window = first_crossing(times,frozen,RELEASE,lambda t:float(honest_decoding(occupation(estimates(t)),1)['guess']))
    lock,_ = first_crossing(times,passive,HIDE,lambda t:.5+.5*distance(estimates(t)))
    cert = endpoint(2*J,1)
    earliest = None
    for clock in np.unique(np.r_[np.linspace(0.,T,31),cert]):
        bound = float(delta(clock,2*J))
        for row in finite_attacks(internal.dims,internal.initial,evo.at,clock):
            if row['strategy']=='passive':
                continue
            optimal = .5+.5*row['trace_distance']
            record(checks,'interacting_active_vs_certificate',row['trace_distance']-bound)
            if earliest is None and optimal>HIDE+1e-10:
                earliest = (clock,row['strategy'],optimal)
            out['active'].append(dict(model='interacting cells',length=length,clock=clock,copies=1,
                strategy=row['strategy'],guess=optimal,edge_upper=.5+.5*bound,
                uniform_upper=.5+.5*float(delta(clock,np.ones(length-1)))))
    summary = dict(resource_row('interacting cells',length,1,2*J),passive_endpoint=lock,
        first_95=t95,window_95=window,perfect_time=None,certified_uniform=endpoint_017(length-1,1),
        certified_edge=cert,certified_active=cert,R_pass=lock/t95 if lock and t95 else None,
        R_cert=cert/t95 if t95 else None,peak_guess=float(max(frozen)),optimal_peak=float(max(passive)),
        evidence='full Fock space, nominal occupation decoder with bracketed crossings',observation_end=times[-1])
    if earliest:
        summary.update(first_active_demonstrated=earliest[0],first_active_policy=earliest[1],
                       first_active_guess=earliest[2],active_evidence='sampled intervention, exact one-copy trace distance')
    out['timing'].append(summary)
    for t,g,opt in zip(times,frozen,passive):
        out['curves'].append(dict(model='interacting cells',length=length,copies=1,clock=t,relative_clock=t/T,
            numerical_guess=g,optimal_accessible=opt,analytic_guess=None))


def negative(out,checks):
    length = 4
    omega,J = engineered(length)
    T = np.pi/(2*omega)
    paths = (('protected PST',Path(J),(-1,),0.),
             ('expanded access',Path(J),(-1,-2),None),('shortcut',Path(J,shortcut=.15),(-1,),.3),
             ('accelerated ×3',Path(3*J),(-1,),None),
             ('modified last link ×4',Path(J*np.array([1.,1.,4.])),(-1,),None))
    for t in np.linspace(0.,T,361):
        ideal = float(rail_bound(t,J))
        out.append(dict(control='full access',clock=t,passive_guess=1.,protected_upper=.5+.5*ideal,
                        corrected_upper=None,assumption='input access'))
        for name,path,modes,k in paths:
            p = min(1.,sum(path.probability(t,i) for i in modes))
            bound = float(perturbation_bound(t,ideal,k)) if k is not None else None
            if bound is not None:
                record(checks,'negative_corrected_certificate',p-bound)
            out.append(dict(control=name,clock=t,passive_guess=float(guessing(p,1)),protected_upper=.5+.5*ideal,
                corrected_upper=.5+.5*bound if bound is not None else None,
                assumption={'protected PST':'unchanged','expanded access':'interior access','shortcut':'off-graph generator',
                            'accelerated ×3':'global control','modified last link ×4':'edge norm limit'}[name]))


def regress_archives(out,checks):
    replay_016({'archive':out},checks)
    with (ROOT/'results'/'experiment_017_release.csv').open(encoding='utf-8',newline='') as f:
        row = next(r for r in csv.DictReader(f) if r['model']=='spin' and r['length']=='3')
    old = float(row['certified_active_endpoint'])
    new = endpoint_017(2,1)
    onset = float(row['first_sample_95'])
    record(checks,'archive_017_certificate',abs(new-old))
    record(checks,'archive_017_reproduction',max(0.,.95-float(guessing(Path(np.ones(2)).probability(onset),1)),
                                               float(guessing(Path(np.ones(2)).probability(onset-.05),1))-.95))
    out.append(dict(profile='017 uniform spin L=3',old_certified_endpoint=old,new_certified_endpoint=new,
                    archived_release_sample=onset))


def run(output):
    import clarabel
    import cvxpy
    import matplotlib

    output.mkdir(parents=True,exist_ok=True)
    began = perf_counter()
    out = {k:[] for k in TABLES}
    checks = {}
    for length in LENGTHS:
        omega,J = engineered(length)
        exact_rows(length,omega,J,out,checks)
        baseline_rows(length,omega,J,out,checks)
        if length in SMALL:
            small_system(length,omega,J,out,checks)
        if length in (4,16,64):
            print(f'Chain L={length} complete',flush=True)
    spin_sdp(out['sdp'],checks,record)
    regress_archives(out['archive'],checks)
    negative(out['negative'],checks)
    capture(8,out['clock'],checks,record)
    print('Held-out protocol and noise evaluation',flush=True)
    disorder(out['disorder'],checks,record)
    noise_and_clock(out['noise'],out['clock'])
    check_residuals(checks,TOL)
    for name,rows in out.items():
        cols = tuple(dict.fromkeys(k for r in rows for k in r))
        write_csv(output/f'experiment_018_{name}.csv',cols,rows)
    path = ROOT/'results'/DERIVATION
    if path.resolve()!=(output/DERIVATION).resolve():
        (output/DERIVATION).write_text(path.read_text(encoding='utf-8'),encoding='utf-8')
    from experiments.experiment_018_outputs import publish
    files = publish(output,out)
    metadata = dict(revision=repository_commit(),validation=checks,tolerance=TOL,precision='complex128 and float64',
        runtime_s=perf_counter()-began,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
        matplotlib=matplotlib.__version__,cvxpy=cvxpy.__version__,clarabel=clarabel.__version__,
        max_link=1.,hbar=1.,lengths=LENGTHS,copies=BUDGETS,many_body_lengths=SMALL,
        heldout_seeds=SEEDS,robust_lengths=ROBUST_LENGTHS,link_levels=LINK_LEVELS,onsite_levels=ONSITE_LEVELS,
        parasitic_levels=PARASITIC_LEVELS,reschedule_fraction_of_nominal=WINDOW,
        theorem_threshold=HIDE,release_threshold=RELEASE,
        archive_seed=7,sample_grids={'ideal_curves':321,'baseline_search':1201,'interacting_search':601,
            'ideal_many_body':49,'active_nominal':57,'active_threshold_samples_per_budget':17,
            'disorder_search':501,'noise_search':301,'clock_jitter':41,'post_capture':181},
        dephasing_solver_tolerances={'rtol':1e-10,'atol':1e-12},
        timing_limits='baseline 3 nominal PST times; disorder 1.25 nominal; noise 1.5 nominal',
        table_rows={k:len(v) for k,v in out.items()},figures=files)
    (output/'experiment_018_metadata.json').write_text(json.dumps(metadata,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(f'Experiment 018 completed in {perf_counter()-began:.1f} s',flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    run(parser.parse_args().output_dir)


if __name__=='__main__':
    main()
