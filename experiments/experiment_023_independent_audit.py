"""Independent audit of the archived timed escrow, pinned to the 022 release."""
import argparse
from collections import defaultdict
import csv
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha1, sha256
from itertools import product
import json
from math import asin, comb, factorial, fsum, isfinite, pi
from pathlib import Path
import platform
import subprocess
from time import perf_counter

import matplotlib
import numpy as np
import scipy
from scipy.optimize import brentq

from experiments.experiment_023_probes import boundary_search, noise_search, physical_checks, quantum_admission
from experiments.experiment_023_reference import (
    archive_draws, audit_bounds, block_reference, corrected_time, ideal_success, path_probability,
    payload, profile, sizes, times,
)


ROOT = Path(__file__).resolve().parents[1]
REVISION = 'b05c00f4a541cbec8b2d031fd4b969307b3c65d4'
SEED = 23023
TOL = 5e-10
CODES = ('uncoded','hamming4')
INPUTS = set()


def read(name):
    path = ROOT/'results'/f'experiment_{name}.csv'
    INPUTS.add(path)
    with path.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))


def provenance():
    """Check actual inputs against committed Git blobs without invoking LFS checkout filters."""
    tree = subprocess.check_output(['git','ls-tree','-r','-z',REVISION,'--','experiments','results'],
                                   cwd=ROOT).decode().split('\0')
    expected = {}
    for entry in filter(None,tree):
        meta,name = entry.split('\t',1)
        expected[name] = meta.split()[-1]
    paths = INPUTS | {ROOT/p for p in expected if p.startswith('experiments/') and p.endswith('.py')}
    changed = []
    for path in sorted(paths):
        name = path.relative_to(ROOT).as_posix()
        if path.is_file():
            raw = path.read_bytes()
            variants = (raw,raw.replace(b'\r\n',b'\n'))
            if any(sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==expected.get(name) for b in variants):
                continue
        changed.append(name)
    return len(paths),changed


def record_file(output,name,rows):
    with (output/f'experiment_023_{name}.csv').open('w',encoding='utf-8',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=tuple(dict.fromkeys(k for row in rows for k in row)),
                                lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def comparison(data,source,key,row,**values):
    for metric,value in values.items():
        original = float(row[metric])
        error = abs(value-original)
        data['independent_reproduction'].append(dict(source=source,case=key,metric=metric,
            archived=original,reference=value,absolute_error=error,
            relative_error=None if not value else error/abs(value),
            absolute_pass=bool(error<TOL),tail_review=bool(0<abs(value)<1e-8 and error>.0001*abs(value))))


def controls(data,check):
    for row in read('017_certified'):
        d,M = int(row['distance']),int(row['copies'])
        t = (.02*factorial(d)/M)**(1/d)/(2*float(row['g']))
        comparison(data,'017_certified',f'd{d} M{M}',row,time=t)
    for row in read('018_timing'):
        if row['model']!='engineered PST':
            continue
        L,M = int(row['length']),int(row['copies'])
        w,J = profile(L)
        d = L-1
        quad = (.01*factorial(d)/(M*np.prod(J)))**(1/d)
        edge = (.02*factorial(d)/(M*np.prod(4*J)))**(1/d)
        first = asin((-np.expm1(np.log(.1)/M))**(1/(2*d)))/w
        comparison(data,'018_timing',f'L{L} M{M}',row,certified_quadratic=quad,certified_edge=edge,
                   perfect_time=pi/(2*w),first_95=first,physical_modes=2*L,majoranas=4*L,
                   mode_preparations=2*L*M,output_modes_read=2,maximum_output_measurements=M)
    for L in (2,3,4,8,16,32,64,128):
        w,J = profile(L)
        for ratio in (0.,.25,.7,.975,1.,1.3):
            t = pi*ratio/(2*w)
            check('dense_transfer',abs(path_probability(J,t)-np.sin(pi*ratio/2)**(2*L-2)))
    for row in read('020_ideal'):
        if float(row['q'])!=.95 or float(row['epsilon_pair'])!=.02:
            continue
        code,L,k = row['code'],int(row['length']),int(row['k'])
        n,h = sizes(code,k)
        t = times(L,code,k=k)
        comparison(data,'020_ideal',f'{code} L{L} k{k}',row,n=n,diameter=h,physical_cells=L*n,
                   complex_modes=2*L*n,majoranas=4*L*n,output_modes=2*n,occupation_events=2*n,
                   capture_memory_modes=2*n,state_preparations=n,Tcert=t['T_hide'],
                   Tcomplete95=t['T_complete95'],nominal_clock=t['T_release'],R_cert=t['ratio95'])
    for row in read('020_curves'):
        if row['code'] not in CODES or int(row['k'])!=257 or row['length']!='64':
            continue
        code,t = row['code'],float(row['clock'])
        p = np.sin(t/64)**126
        n,h = sizes(code)
        vals = dict(p=p,complete=ideal_success(code,p),passive_D=p*fsum((1-p)**j for j in range(h)),
                    active_D=min(1.,2*h*(t/64)**63))
        if code=='uncoded':
            vals.update(passive_cq_uniform=p/2*fsum((1-p/2)**j for j in range(257)),
                        wrong_guess_complete=((1+p)/2)**257)
        comparison(data,'020_curves',f'{code} t={t}',row,**vals)
    # A small commuting output alphabet validates the pair, cq and guessing
    # claims without invoking the hybrid formula as the reference truth.
    alphabet = list(product((0,1),repeat=3))
    observations = list(product((0,1,-1),repeat=3))
    for p in (.01,.32,.76,1.):
        law = np.array([[np.prod([1-p if sym<0 else p*int(sym==bit) for sym,bit in zip(out,w)])
                         for out in observations] for w in alphabet])
        D = .5*np.abs(law[:,None,:]-law[None,:,:]).sum(axis=2)
        for i,j in product(range(8),repeat=2):
            check('passive_pair',abs(D[i,j]-1+(1-p)**(i^j).bit_count()))
        for prior in (np.full(8,.125),np.array([8,3,2,1,0,0,1,1])/16):
            cq = .5*np.sum(prior[:,None]*abs(law-prior@law))
            guessing = np.max(prior[:,None]*law,axis=0).sum()
            check('cq_hybrid',max(0.,cq-prior@D@prior,guessing-prior.max()-cq))
            if prior[0]==.125:
                check('uniform_cq',abs(cq-1+(1-p/2)**3))
                check('full_guess',abs(guessing-((1+p)/2)**3))
            data['cq'].append(dict(p=p,prior='uniform' if prior[0]==.125 else 'skewed',
                cq=cq,pair_average=prior@D@prior,best_guess=guessing,max_prior=max(prior)))


def fault_reproduction(data,check):
    # Match archival conditions, separately recomputing each draw. Estimate
    # decoder tails from explicit wrong and erased events, without subtracting
    # an almost-one probability from unity.
    readout = read('022_noisy_release')
    def index(row):
        return int(row['length']),row['scenario'],float(row['level'])
    channel_groups = defaultdict(list)
    scenarios = defaultdict(dict)
    for row in read('020_channel_draws'):
        channel_groups[index(row)].append(row)
    for row in read('020_robust'):
        key = int(row['k']),row['code'],row['correlation']
        scenarios[index(row)][key] = row
    if channel_groups.keys()!=scenarios.keys():
        raise ValueError('Inconsistent archive scenarios')
    matched = 0
    for (L,scenario,level),cases in scenarios.items():
        draws = archive_draws(scenario,level,L)
        key = f'L{L} {scenario} {level}'
        reference = channel_groups[L,scenario,level]
        for (weight,law),row in zip(draws,reference,strict=True):
            comparison(data,'020_channel_draws',f'{key} draw {row["draw"]}',row,
                       weight=weight,P0_given_0=law[0],P1_given_0=law[1],erasure=law[2],
                       P0_given_1=law[1],P1_given_1=law[0])
        avg_channel = tuple(fsum(weight*c[i] for weight,c in draws) for i in range(3))
        for k,code in sorted({(k,c) for k,c,_ in cases}):
            laws = [(weight,payload(code,c,k)) for weight,c in draws]
            for weight,law in laws:
                check('channel_total',abs(sum(law)-1))
            average = [fsum(weight*law[j] for weight,law in laws) for j in range(3)]
            for corr,triple in (('independent',payload(code,avg_channel,k)),('shared',average)):
                row = cases[k,code,corr]
                good,wrong,fail = triple
                comparison(data,'020_robust',f'{key} k{k} {code} {corr}',row,complete=good,undetected=wrong,failure=fail)
                data['channels'].append(dict(length=L,k=k,code=code,scenario=scenario,level=level,correlation=corr,
                    correct=good,wrong=wrong,declared_failure=fail,branches=len(draws)))
                if scenario=='dephasing':
                    law = draws[0][1]
                    grid = [g for g in data['dephasing_grid'] if g['rate']==level]
                    peak = max(grid,key=lambda g:g['dense'])
                    peak_complete = ideal_success(code,peak['dense'],k)
                    check('dephasing_decoder_crosscheck',abs(ideal_success(code,law[0],k)-good))
                    data['dephasing_corrections'].append(dict(rate=level,k=k,code=code,correlation=corr,
                        archived_correct=row['complete'],corrected_correct=good,corrected_failure=fail,
                        corrected_wrong=wrong,archived_peak=row['rescheduled_frozen_decoder'],
                        corrected_peak=peak_complete,corrected_peak_factor=peak['mirror_fraction'],
                        corrected_recalibrated=good,corrected_worst_draw=good,
                        corrected_block_union=max(0.,1.-sum_block_losses(code,k,law)),
                        corrected_symbol_union=max(0.,1.-sizes(code,k)[0]*law[2])))
            if (L,k)!=(64,257):
                continue
            for row in readout:
                if row['scenario']!=scenario or float(row['level'])!=level or row['code']!=code:
                    continue
                matched += 1
                missed = fsum(w*(bad+erase)**3 for w,(_,bad,erase) in laws)
                wrong = fsum(w*bad*(1+erase+erase**2) for w,(_,bad,erase) in laws)
                comparison(data,'022_noisy_release',f'{key} {code}',row,
                    single_exact=average[0],single_declared_fail=average[2],single_undetected=average[1],
                    first_decoder_only_undetected=wrong,ideal_validated_exact=1-missed,
                    ideal_declared_fail=missed,ideal_undetected=0.)
    check('integrated_channel_coverage',abs(matched-len(readout)))
    for width in range(1,5):
        words,lookup,_,stats = block_reference(width)
        check('hamming_min_distance',abs(stats['minimum']-4))
        check('all_codewords',sum(lookup[word]!=i for i,word in enumerate(words)))
        data['coding'].append(stats)


def resources(data,check):
    inventory = {}
    for source in ('020_ideal','020_robust'):
        for row in read(source):
            code,L,k = row['code'],int(row['length']),int(row['k'])
            n,h = sizes(code,k)
            counts = dict(n=n,diameter=h,physical_cells=n*L,complex_modes=2*n*L,majoranas=4*n*L,
                          state_preparations=n,output_modes=2*n,occupation_events=2*n,
                          parallel_measurement_rounds=1,serial_two_mode_measurement_rounds=n,
                          capture_memory_modes=2*n)
            item = inventory.setdefault((L,k,code),dict(length=L,k=k,code=code,**counts,
                                        rows_checked=0,discrepant_fields=0))
            item['rows_checked'] += 1
            for field,num in counts.items():
                if int(row[field])!=num:
                    item['discrepant_fields'] += 1
                    comparison(data,source,f'L{L} k{k} {code} resource conflict',row,**{field:num})
    data['inventory'] = list(inventory.values())
    check('physical_inventory',sum(x['discrepant_fields'] for x in data['inventory']))
    for row in read('022_resources'):
        K,a,r = int(row['K']),int(row['a']),int(row['K'])-int(row['a'])
        code,name = row['code'],row['config']
        n,h = sizes(code)
        T = times(64,code,r)
        R = dict(chains=K*n,r=r,cells=K*n*64,complex_modes=K*n*128,majoranas=K*n*256,
                 protected_loading_links=K*n*63,retained_protected_links=r*n*63,
                 bob_complex_modes=2*r*n,bob_majoranas=4*r*n,protected_complex_modes=126*r*n,
                 source_audit_mode_reads=2*a*n,ideal_joint=1/comb(K,a))
        comparison(data,'022_resources',name,row,**T,**R)
        data['resource_review'].append(dict(config=name,code=code,K=K,a=a,diameter=h,**R,**T,
            retained_chains=r*n,output_ports=r*n,terminal_occupation_reads=2*r*n,
            all_occupation_reads=2*K*n,optional_capture_memory_modes=2*r*n,
            with_capture_modes=K*n*128+2*r*n,charged_chains_100_attempts=100*K*n))
        if name not in ('A','B'):
            continue
        # The global allowance applies to a sum of all parasitic terms, with
        # per-chain values only when a decomposition justifies that allocation.
        for frac in (.25,.5,.75,.9):
            t = frac*T['T_hide']
            allowance = .02*(1-frac**63)/(2*t)
            data['isolation'].append(dict(config=name,fraction=frac,t=t,device_norm=allowance,
                 per_loaded_chain=allowance/(K*n),per_retained_chain=allowance/(r*n),
                 per_changed_chain_if_local=allowance/(r*h),per_loaded_bond_if_allocated=allowance/(K*n*63)))
    for row in read('021_budgets')+read('021_targets'):
        K,a,code = int(row['K']),int(row['a']),row['code']
        n,h = sizes(code)
        t = times(64,code,K-a)
        comparison(data,'021_targets' if 'target' in row else '021_budgets',f'{K}/{a} {code}',row,
              n=n,diameter=h,chains=K*n,retained_chains=(K-a)*n,sacrificial_chains=a*n,
              complex_modes=128*K*n,majoranas=256*K*n,source_occupation_readouts=2*a*n,
              release_occupation_readouts=2*(K-a)*n,ideal=1/comb(K,a),T95=t['T_complete95'],
              certified_post=t['T_hide'],certified_pre_conservative=64*(.01/(K*h))**(1/63))
    for row in read('020_parasites'):
        if row['length']=='64' and row['k']=='257' and row['code'] in CODES:
            n,h = sizes(row['code'])
            delta,eps = float(row['per_chain_norm']),float(row['epsilon_pair'])
            comparison(data,'020_parasites',f'{row["code"]} cap {delta} eps {eps}',row,
                Tcert_global=corrected_time(64,h,n*delta,eps),Tcert_hybrid=corrected_time(64,h,h*delta,eps))
    for row in read('022_hardware'):
        config = next(r for r in data['resource_review'] if r['config']==row['config'])
        r,h = config['r'],config['diameter']*config['r']
        par = float(row['parameter'])
        code = config['code']
        T = config['T_hide']
        model = row['model']
        if model=='device-wide parasitic norm':
            values = dict(T_hide=corrected_time(64,h,config['chains']*par))
        elif model=='certified link norm inflation':
            values = dict(T_hide=T/(1+par),T_hide_general_locality=16*(.02/h)**(1/63)/(1+par))
        elif model=='active transport during loading':
            t = par*config['T_release']
            log_pass = 126*config['source_audit_mode_reads']/2*np.log(np.cos(par*pi/2))
            values = dict(elapsed_prestart=t,remaining_hide=max(0.,T-t),honest_audit_pass=np.exp(log_pass))
            data['clock_tails'].append(dict(config=config['config'],fraction=par,log10_pass=log_pass/np.log(10),
                                            archived_pass=row['honest_audit_pass']))
        elif model=='bounded shared readout clock':
            p = np.cos(par*pi/2)**126
            _,_,eta = payload(code,(p,0.,1-p))
            values = dict(single_good_failure=eta,whole_honest_recovery=1-eta**r,
                          joint_upper=audit_bounds(config['K'],config['a'],1e-4,eta)['proven'])
        else:
            raise ValueError(model)
        comparison(data,'022_hardware',f'{config["config"]} {model} {par}',row,**values)


def calibrated(data,check):
    for file in ('021_noise','022_calibration'):
        for row in read(file):
            K,a,alpha,eta = int(row['K']),int(row['a']),float(row['alpha']),float(row['eta'])
            ref = audit_bounds(K,a,alpha,eta)
            key = 'with_independent_common_fault' if file=='021_noise' else 'common_fault_1pct'
            ref[key] = .01+.99*ref['proven']
            if file=='022_calibration':
                target = float(row['target'])
                u = ref['proven']
                # Infeasible even with no flagged branch. The archived zero
                # is a sentinel and must be read with the local feasibility flag.
                if u<=target:
                    ref['shared_fault_max_at_local_values'] = (target-u)/(1-u)
                if alpha==0. and eta==0.:
                    ref['equal_error_threshold'] = brentq(
                        lambda z:audit_bounds(K,a,z,z)['proven']-target,0,.5)
            comparison(data,file,f'{K}/{a} alpha={alpha} eta={eta}',row,**ref)
            check('ideal_majorant_floor',max(0.,ref['ideal']-ref['proven']))
    # Shared flag common to all registers, with perfectly inverted readout
    # on the bad branch. Separate audit-only and correlated fault examples.
    for label,audit_flip,release_flip,physical_flip in (
            ('honest, shared detector inversion',0,1,0),('inverted deposit, audit-only inversion',1,0,1),
            ('inverted deposit, both detectors inverted',1,1,1),('shared preparation inversion',0,0,1)):
        passes = audit_flip==physical_flip
        recovers = release_flip==physical_flip
        data['common_faults'].append(dict(case=label,accept=passes,correct_if_read=recovers,
            joint_bad_on_flag=passes and not recovers,model='one common flag with fixed inversion pattern'))


def retries(data,check):
    for row in read('022_repeated'):
        resource = next(x for x in data['resource_review'] if x['config']==row['config'])
        N = int(row['attempts'])
        c = comb(resource['K'],resource['a'])
        with localcontext() as ctx:
            ctx.prec = 80
            exact = 1-(Decimal(c-1)/Decimal(c))**N
        comparison(data,'022_repeated',f'{row["config"]} N={N}',row,
                   union=min(1.,N/c),independent_saturator=float(exact))
        if row['config']=='A':
            data['risk'].append(dict(attempts=N,union=min(1.,N/c),independent=float(exact),
                                     archived=float(row['independent_saturator'])))
    for target in (Fraction(1,100),Fraction(1,1000),Fraction(1,10**6),Fraction(1,2**32),Fraction(1,2**128)):
        for N in (1,10,100,1000):
            per = target/N
            with localcontext() as ctx:
                ctx.prec = 100
                independent = 1-(1-Decimal(1)/Decimal(target.denominator))**(Decimal(1)/N)
            K = 2
            while Fraction(1,comb(K,K//2))>per:
                K += 1
            a = K//2
            data['attempt_budgets'].append(dict(global_target=str(target),sessions=N,
                union_per_batch=str(per),independent_per_batch=str(independent),minimum_K_union=K,a=a,
                achieved_per_batch=f'1/{comb(K,a)}',chains_per_batch_A=K*257,chains_per_batch_B=K*517,
                max_prepared_chains_A=N*K*257,max_prepared_chains_B=N*K*517,
                worst_case_cells_A=N*K*257*64,worst_case_cells_B=N*K*517*64))
    check('exact_N100',abs(data['risk'][6]['independent']-float(1-Fraction(55,56)**100)))


def sum_block_losses(code,k,law):
    width = {'hamming4':4,'parity8':8}.get(code,1)
    q,r = divmod(k,width)
    return q*payload(code,law,width)[2]+(payload(code,law,r)[2] if r else 0.)


def run(output,strict_archive=False):
    started = perf_counter()
    output.mkdir(exist_ok=True,parents=True)
    data = defaultdict(list)
    checks = defaultdict(float)
    def check(label,error):
        if not isfinite(error) or error<0:
            raise ValueError(f'Unusable residual for {label}')
        checks[label] = max(float(error),checks[label])
    rng = np.random.default_rng(SEED)
    physical_checks(data,check)
    boundary_search(data,rng,check)
    quantum_admission(data,rng,check)
    noise_search(data,rng,check)
    controls(data,check)
    from experiments.experiment_023_interfaces import protocol_checks, replay_dephasing
    replay_dephasing(data,check)
    fault_reproduction(data,check)
    resources(data,check)
    calibrated(data,check)
    retries(data,check)
    protocol_checks(data,check)
    for key,rows in data.items():
        record_file(output,key,rows)
    mismatches = [r for r in data['independent_reproduction'] if not r['absolute_pass']]
    unexpected = [r for r in mismatches if not (r['case'].startswith('L8 dephasing ')
                  and r['source'] in ('020_channel_draws','020_robust'))]
    source_files = list((ROOT/'experiments').glob('experiment_023*.py'))
    current = subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
    count,dirty = provenance()
    from experiments.experiment_023_figures import figures
    figures(output,data)
    meta = dict(audited_commit=REVISION,checkout_at_run=current,
        archive_blobs_checked=count,tracked_non_audit_differences=dirty,
        archive_check_scope='Archived experiment Python and input CSV Git blob identities, allowing LF checkout',
        python=platform.python_version(),platform=platform.platform(),numpy=np.__version__,
        scipy=scipy.__version__,matplotlib=matplotlib.__version__,
        precision='complex128 and float64, integer binomials, Fraction, Decimal precision 80 and 100',
        residual_tolerance=TOL,relative_tail_review='relative error > 1e-4 on nonzero reference below 1e-8',
        independent_rng=SEED,interface_rng=81023,archived_draw_inputs='PCG64 SeedSequence([2001..2024,20020]) for specified comparisons only',
        rows={k:len(v) for k,v in data.items()},validation_maxima=dict(checks),
        failures=[k for k,v in checks.items() if v>TOL],absolute_mismatches=len(mismatches),
        discrepancy_scope='020 L8 dephasing. See dephasing_grid and dephasing_corrections. No archived values replaced.',
        other_mismatches=len(unexpected),max_absolute_error=max(r['absolute_error'] for r in data['independent_reproduction']),
        incomplete='Finite-dimensional heuristic searches have no global optimality certificate. See effects table for stop flags.',
        tail_flags=sum(r['tail_review'] for r in data['independent_reproduction']),
        original_regressions='Separate archived run, unittest discover -q, 154 OK in 28.454 seconds',
        source_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in sorted(source_files)},
        runtime_seconds=perf_counter()-started)
    (output/'experiment_023_metadata.json').write_text(json.dumps(meta,indent=2)+'\n',encoding='utf-8')
    print('Archive comparisons',len(data['independent_reproduction']),'outside absolute tolerance',len(mismatches))
    print('Check failures',meta['failures'],'unrelated tracked differences',meta['tracked_non_audit_differences'])
    print('Documented L8 dephasing discrepancies',len(mismatches)-len(unexpected),'others',len(unexpected))
    if meta['failures'] or unexpected or (strict_archive and mismatches) or meta['tracked_non_audit_differences']:
        raise RuntimeError('Review discrepancies in the 023 audit tables')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'results')
    parser.add_argument('--strict-archive',action='store_true',help='Exit nonzero also for documented archive discrepancies')
    args = parser.parse_args()
    run(args.output,args.strict_archive)
