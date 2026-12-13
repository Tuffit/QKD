"""Composable multi-bit physical delayed release for independent PST chains."""

import argparse
import hashlib
import json
from math import lgamma
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.sparse.linalg import expm_multiply

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_003_fermionic_access import Access, norm_distance
from experiments.experiment_017_locality_bound import delta, endpoint as original_endpoint
from experiments.experiment_017_models import distance, spectral_norm
from experiments.experiment_017_strategies import Evolution, two_registers
from experiments.experiment_018_physics import Path as ParticlePath, engineered, physical_chain, rail_bound, transfer
from experiments.experiment_018_robustness import verify_fock_capture
from experiments.experiment_020_channels import (
    GRID, LINK_LEVELS, NOMINAL_INDEX, ROBUST_K, ROBUST_LENGTHS, SCENARIOS, SEEDS, aggregate, conditional,
)
from experiments.experiment_020_codes import (
    CODES, blocks, book, channel_of, decode, distance_parameters, encode, generator, gf2_rank,
    parameters, reliability, required_transfer,
)


PAYLOADS = (1,8,32,64,128,256,257,512)
LENGTHS = (4,8,16,24,32,48,64,96,128)
EPSILONS = (.1,.02,.01,.001,.000001)
TARGETS = (.95,.99,.999,.9999)
PARASITES = (0.,1e-9,1e-8,1e-7,1e-6,1e-5,1e-4,1e-3,.005,.01)
TOL = 1e-8
DEMO_SEED = 20020
THEOREM = 'experiment_020_theorem.md'
TABLES = ('ideal','curves','robust','channel_draws','parasites','pareto','joint','archive','demo')


def record(checks,name,value):
    checks[name] = max(checks.get(name,0.),float(value))


def pair_active(t,links,h):
    if h==0:
        return np.zeros_like(t,dtype=float)
    return rail_bound(t,links,h)


def passive_pair(p,h):
    with np.errstate(divide='ignore',invalid='ignore'):
        return np.zeros_like(p,dtype=float) if h==0 else -np.expm1(h*np.log1p(-np.clip(p,0.,1.)))


def cq_upper(t,links,n,h,k):
    """Distribution-independent expected-Hamming cap and a uniform collision refinement."""
    unit = pair_active(t,links,1)
    by_pair = pair_active(t,links,h)
    universal = np.minimum(by_pair,.5*n*unit)
    uniform = np.minimum(universal,(-np.expm1(-k*np.log(2.)))*by_pair)
    return universal,uniform


def endpoint(links,h,epsilon,quadratic=True):
    edges = np.asarray(links)
    d = len(edges)
    power_log = np.log(2.) if quadratic else d*np.log(4.)
    return float(np.exp((np.log(epsilon)-np.log(h)-power_log+lgamma(d+1)-np.log(edges).sum())/d))


def corrected_endpoint(links,h,epsilon,device_norm):
    ref = endpoint(links,h,epsilon)
    if device_norm==0.:
        return ref
    return float(brentq(lambda t:float(pair_active(t,links,h))+2*t*device_norm-epsilon,0.,ref,xtol=1e-15))


def clock_need(p,omega,d):
    half_window = np.arcsin(np.sqrt(-np.expm1(np.log(p)/d)))/omega if p else np.pi/(2*omega)
    return float(np.pi/(2*omega)-half_window),float(half_window)


def physical_resources(k,code,L):
    info = parameters(k,code)
    n = info['n']
    return dict(info,length=L,physical_cells=L*n,complex_modes=2*L*n,majoranas=4*L*n,
                state_preparations=n,output_modes=2*n,occupation_events=2*n,
                parallel_measurement_rounds=1,serial_two_mode_measurement_rounds=n,
                capture_memory_modes=2*n,decoder_complexity='linear in number of fixed-size blocks',
                max_guaranteed_erasures_per_block=info['min_distance']-1,
                max_guaranteed_errors_per_block=(info['min_distance']-1)//2)


def coded_sweep(out,checks):
    for L in LENGTHS:
        w,J = engineered(L)
        d = L-1
        T = np.pi/(2*w)
        path = ParticlePath(J)
        tc = np.linspace(0.,2*T,153)
        record(checks,'all_sizes_PST',np.max(abs(transfer(tc,w,d)-path.probability(tc))))
        record(checks,'full_link_cap',abs(2*J.max()-1.))
        for k in PAYLOADS:
            for code in CODES:
                common = physical_resources(k,code,L)
                h,n = common['diameter'],common['n']
                at95 = clock_need(required_transfer(k,code,.95),w,d)[0]
                at99 = clock_need(required_transfer(k,code,.99),w,d)[0]
                for q in TARGETS:
                    need = required_transfer(k,code,q)
                    onset,half = clock_need(need,w,d)
                    verify = reliability(channel_of(path.probability(onset)),k,code)
                    photon = transfer(onset,w,d)
                    record(checks,'complete_crossing',abs(float(reliability(channel_of(photon),k,code)['complete'])-q))
                    # The independent eigenphase calculation is sensitive near large-k perfect transfer.
                    record(checks,'independent_complete_crossing',abs(float(verify['complete'])-q))
                    if code=='uncoded':
                        literal = np.arcsin(np.exp(np.log(q)/(2*d*k)))/w
                        record(checks,'analytic_uncoded_clock',abs(literal-onset))
                    for epsilon in EPSILONS:
                        cert = endpoint(J,h,epsilon)
                        conservative = endpoint(J,n,epsilon)
                        cap = endpoint(J,h,epsilon,False)
                        p = transfer(cert,w,d)
                        p_threshold = -np.expm1(np.log1p(-epsilon)/h)
                        passive,_ = clock_need(p_threshold,w,d)
                        record(checks,'certified_endpoint',abs(float(pair_active(cert,J,h))-epsilon))
                        record(checks,'017_general_endpoint',abs(float(delta(cap,2*J,h))-epsilon))
                        cq,uniform = cq_upper(cert,J,n,h,k)
                        out['ideal'].append(dict(common,omega=w,physical_max_link=float(2*max(J)),nominal_clock=T,
                            q=q,epsilon_pair=epsilon,distinguishing_advantage=epsilon/2,
                            Tcert=cert,Tcert_017=cap,Tcert_chaincount=conservative,Tpassive_pair=passive,
                            cq_upper_any_at_cert=float(cq),cq_upper_uniform_at_cert=float(uniform),
                            R_cert=cert/at95,Tcomplete95=at95,Tcomplete99=at99,Tq=onset,
                            first_window=2*half,clock_tolerance=half,
                            required_single_transfer=need,passive_pair_at_cert=float(passive_pair(p,h)),
                            nominal_complete=1.))
                if (L,k) in ((32,32),(64,257),(128,257)) and code in ('uncoded','repeat3','parity8','hamming4'):
                    # Resolve the very narrow uncoded window at large payloads.
                    near = T*np.linspace(.93,1.07,241)
                    boundary = [clock_need(required_transfer(k,code,q),w,d)[0] for q in TARGETS]
                    grid = np.unique(np.r_[tc,near,boundary,2*T-np.asarray(boundary)])
                    for clock,p in zip(grid,transfer(grid,w,d)):
                        cq,_ = cq_upper(clock,J,n,h,k)
                        res = reliability(channel_of(p),k,code)
                        out['curves'].append(dict(k=k,length=L,code=code,clock=clock,p=float(p),
                            complete=float(res['complete']),wrong_guess_complete=float(np.exp(k*np.log(.5+.5*p)))
                                if code=='uncoded' else None,passive_D=float(passive_pair(p,h)),
                            active_D=float(pair_active(clock,J,h)),cq_upper=float(cq),
                            passive_cq_uniform=float(-np.expm1(k*np.log1p(-p/2))) if code=='uncoded' else None))


def coupling_scope(links,bounds,h,epsilon,name,level):
    # For local number-conserving onsite fields the 018 creator proof still applies.
    if name in ('particle loss','dephasing'):
        return None,'honest noise model only'
    if name=='parasitic':
        return corrected_endpoint(links,h,epsilon,h*level),'hybrid of changed chains and per-chain shortcut correction'
    return endpoint(bounds/2,h,epsilon),'quadratic protection, worst declared links'


def robustness(out,checks):
    for L in ROBUST_LENGTHS:
        _,J = engineered(L)
        for name,levels in SCENARIOS:
            if name=='dephasing' and L!=8:
                continue
            for level in levels:
                ch,weights,T,bounds,actual,residual = conditional(L,name,level)
                record(checks,'channel_or_cap_residual',residual)
                record(checks,'channel_normalization',np.max(abs(ch.sum(axis=-1)-1.)))
                for j,(p,w) in enumerate(zip(ch[:,NOMINAL_INDEX],weights)):
                    out['channel_draws'].append(dict(length=L,scenario=name,level=level,
                        draw=SEEDS[j] if len(ch)==len(SEEDS) else j,weight=float(w),clock=T,
                        P0_given_0=p[0],P1_given_0=p[1],P0_given_1=p[1],P1_given_1=p[0],erasure=p[2],
                        actual_link_max=actual,maximum_declared_link=float(max(bounds))))
                for k in ROBUST_K:
                    for code in CODES:
                        info = physical_resources(k,code,L)
                        cert,scope = coupling_scope(J,bounds,info['diameter'],.02,name,level)
                        for corr in ('shared','independent'):
                            row = aggregate(ch,weights,k,code,corr,name)
                            record(checks,'reliability_normalization',abs(row['complete']+row['failure']+row['undetected']-1.))
                            record(checks,'block_union_bound',row['union_lower']-row['complete'])
                            record(checks,'symbol_union_bound',row['symbol_union_lower']-row['complete'])
                            out['robust'].append(dict(info,scenario=name,level=level,correlation=corr,
                                nominal_clock=T,epsilon_pair=.02,certified=cert,security_scope=scope,
                                **row))
        print(f'Held-out length {L} complete',flush=True)


def parasitic_sweep(out,checks):
    for L in (32,64,128):
        w,J = engineered(L)
        T = np.pi/(2*w)
        for kapa in PARASITES:
            honest = float(ParticlePath(J,shortcut=kapa/2).probability(T))
            for k in (128,256,257,512):
                for code in ('uncoded','parity8','hamming4'):
                    info = physical_resources(k,code,L)
                    n,h = info['n'],info['diameter']
                    for epsilon in (.02,1e-6):
                        ideal = endpoint(J,h,epsilon)
                        half = .5*ideal
                        allowance = (epsilon-float(pair_active(half,J,h)))/(2*half)
                        global_cert = corrected_endpoint(J,h,epsilon,n*kapa)
                        hybrid_cert = corrected_endpoint(J,h,epsilon,h*kapa)
                        record(checks,'parasite_full_device',abs(float(pair_active(global_cert,J,h))+2*n*kapa*global_cert-epsilon))
                        record(checks,'parasite_hybrid',abs(float(pair_active(hybrid_cert,J,h))+2*h*kapa*hybrid_cert-epsilon))
                        out['parasites'].append(dict(info,epsilon_pair=epsilon,nominal_clock=T,
                            per_chain_norm=kapa,total_device_norm=n*kapa,changed_chains_norm=h*kapa,
                            Tcert_ideal=ideal,Tcert_global=global_cert,Tcert_hybrid=hybrid_cert,
                            max_per_chain_norm_for_half_ideal_global=allowance/n,
                            max_per_chain_norm_for_half_ideal_hybrid=allowance/h,
                            fixed_release_complete=float(reliability(channel_of(honest),k,code)['complete'])))


def joint_physics(out,checks):
    _,bonds = engineered(2)
    chain = physical_chain(bonds)
    H = chain.H
    record(checks,'full_Fock_link_norm',abs(spectral_norm(chain.links[0])-2*max(bonds)))
    record(checks,'complement_equality',distance(chain.marginals(chain.initial,(1,))))
    record(checks,'preparation_odd',sum(int(i).bit_count()%2!=1 for i in np.argmax(abs(chain.initial),axis=0)))
    T = np.pi
    sign = Access.build('joint Bob',(2,3,6,7),8)
    B = (0,0),(0,1),(1,0),(1,1)
    for cloth in np.linspace(0.,T,17):
        propagated = expm_multiply(-1j*cloth*H,chain.initial)
        # One chain plus one chain. No dense joint Hamiltonian is allocated.
        states = np.column_stack([np.kron(propagated[:,x],propagated[:,y]) for x,y in B])
        gram = states.conj().T@states
        record(checks,'joint_product_norm',np.max(abs(gram-np.eye(4))))
        dens = [sign.ensemble(states[None,:,i:i+1])[0][0] for i in range(4)]
        target = transfer(cloth,.5,1)
        avg = np.mean(dens,axis=0)
        cq = np.mean([float(norm_distance(r-avg)) for r in dens])
        record(checks,'joint_exact_cq',abs(cq-(1-(1-target/2)**2)))
        for i in range(4):
            for j in range(i+1,4):
                h = sum(x!=y for x,y in zip(B[i],B[j]))
                observed = float(norm_distance(dens[i]-dens[j]))
                ideal = float(passive_pair(target,h))
                record(checks,'joint_exact_pair',abs(observed-ideal))
                record(checks,'joint_passive_below_active',observed-float(pair_active(cloth,bonds,h)))
                out['joint'].append(dict(kind='exact Fock snapshots',clock=cloth,first=''.join(map(str,B[i])),
                    second=''.join(map(str,B[j])),h=h,observed_D=observed,active_upper=float(pair_active(cloth,bonds,h)),cq=cq))
    engine = Evolution.build(H)
    for t in (0.,.0025,.005,.02,.1,.4):
        bound = float(pair_active(t,bonds,2))
        for row in two_registers(chain,engine,t):
            record(checks,'joint_active_below_proof',row['trace_distance']-bound)
            record(checks,'joint_instrument_normalization',row['record_norm_residual'])
            out['joint'].append(dict(kind=row['strategy'],clock=t,first='00',second='11',h=2,
                observed_D=row['trace_distance'],active_upper=bound))
    verify_fock_capture(checks,record)
    for L in (4,8):
        w,J = engineered(L)
        links = physical_chain(J).links if L==4 else ()
        for j,V in enumerate(links):
            record(checks,'full_Fock_link_norm',abs(spectral_norm(V)-2*J[j]))
        record(checks,'unconditional_vs_guesses',abs(.5**2-(.5+.5*transfer(0.,w,L-1))**2))


def codec_validation(checks):
    for code in CODES:
        for width in set(blocks(257,code)):
            G = generator(code,width)
            d,diameter = distance_parameters(code,width)
            record(checks,'systematic_rank',abs(gf2_rank(G)-width))
            words = book(code,width)[1]
            tests = words[:,None,:]!=words[None,:,:]
            record(checks,'diameter_exact',abs(int(tests.sum(axis=-1).max())-diameter))
            for count in range(d):
                from itertools import combinations
                for locations in combinations(range(G.shape[1]),count):
                    remain = np.ones(G.shape[1],bool)
                    remain[list(locations)] = False
                    record(checks,'erasure_rank',abs(gf2_rank(G[:,remain])-width))
            for c in (np.array([.83,.04,.13]),np.array([.99,0.,.01])):
                q = reliability(c,width,code)
                record(checks,'decoder_outcome_partition',abs(float(q['complete']+q['failure']+q['undetected'])-1.))


def pack_payload(bits):
    s = np.asarray(bits)
    if s.ndim!=1 or not len(s) or np.any((s!=0)&(s!=1)):
        raise ValueError('Payload must be a nonempty binary vector')
    return b'PST020\x01'+len(s).to_bytes(8,'big')+np.packbits(s.astype(np.uint8),bitorder='big').tobytes()


def unpack_payload(data):
    if len(data)<16 or not data.startswith(b'PST020\x01'):
        raise ValueError('Unknown payload serialization')
    k = int.from_bytes(data[7:15],'big')
    if k==0 or len(data)!=15+(k+7)//8:
        raise ValueError('Malformed payload length')
    bits = np.unpackbits(np.frombuffer(data[15:],dtype=np.uint8),bitorder='big')
    if np.any(bits[k:]):
        raise ValueError('Noncanonical padding')
    return bits[:k]


def release_demo(payload,code,L,seed,clock=None,diagnostic=False):
    w,J = engineered(L)
    T = np.pi/(2*w)
    clock = T if clock is None else clock
    if not np.isfinite(clock) or clock<0:
        raise ValueError('Release clock must be finite and nonnegative')
    serialized = pack_payload(payload)
    codeword = encode(unpack_payload(serialized),code)
    p = transfer(clock,w,L-1)
    # The channel simulator accesses the encoded state. The decoder receives only ternary measurements.
    rng = np.random.default_rng(seed)
    readout = np.where(rng.random(len(codeword))<p,codeword,-1)
    decoded = decode(readout,len(payload),code)
    candidate = pack_payload(decoded) if decoded is not None else None
    result = dict(k=len(payload),code=code,length=L,seed=seed,physical_clock=clock,physical_chains=len(codeword),
        output=''.join(map(str,decoded)) if decoded is not None else None,declared_failure=decoded is None,
        exact=serialized==candidate,erasures=int(np.sum(readout<0)))
    if diagnostic:
        result.update(input_sha256=hashlib.sha256(serialized).hexdigest(),
            recovered_sha256=hashlib.sha256(candidate).hexdigest() if candidate else None)
    return result


def demos(out,checks):
    for bit in (0,1):
        payload = np.r_[bit,np.random.default_rng(DEMO_SEED+bit).integers(0,2,256)]
        for code in ('uncoded','parity8','hamming4'):
            T = np.pi/(2*engineered(64)[0])
            for offset in (0.,.01):
                row = release_demo(payload,code,64,DEMO_SEED+bit,clock=(1-offset)*T,diagnostic=True)
                row.update(message_bit=bit,offset_fraction=offset)
                if offset==0. and not row['exact']:
                    raise RuntimeError('Ideal preimage release did not reconstruct')
                out['demo'].append(row)
        record(checks,'canonical_roundtrip',np.max(abs(unpack_payload(pack_payload(payload))-payload)))


def archives(out,checks):
    import csv
    with (ROOT/'results'/'experiment_018_timing.csv').open(encoding='utf-8',newline='') as f:
        old = next(r for r in csv.DictReader(f) if (r['model'],r['length'],r['copies'])==('engineered PST','64','1'))
    _,J = engineered(64)
    a = float(old['certified_quadratic'])
    b = endpoint(J,1,.02)
    out['archive'].append(dict(archive='018 single-chain quadratic certificate',expected=a,reproduced=b))
    record(checks,'018_archive',abs(a-b))
    with (ROOT/'results'/'experiment_017_release.csv').open(encoding='utf-8',newline='') as f:
        v = next(r for r in csv.DictReader(f) if (r['model'],r['length'])==('spin','3'))
    a,b = float(v['certified_active_endpoint']),original_endpoint(2,1)
    out['archive'].append(dict(archive='017 uniform two-edge certificate',expected=a,reproduced=b))
    record(checks,'017_archive',abs(a-b))


def pareto(out):
    shared = {(r['k'],r['code'],r['length'],r['scenario'],r['level']):r['complete'] for r in out['robust']
              if r['correlation']=='shared'}
    for k in (128,256,257):
        for epsilon in (.02,1e-6):
            for target in (.95,.99,.999,.9999):
                rows = [r for r in out['ideal'] if (r['k'],r['epsilon_pair'],r['q'])==(k,epsilon,target)
                        and r['length'] in ROBUST_LENGTHS]
                values = []
                for r in rows:
                    # Declared physical stress applied at the frozen ideal clock.
                    stress = float(reliability(channel_of(.999,.001),k,r['code'])['complete'])
                    _,J = engineered(r['length'])
                    half = .5*r['Tcert']
                    cap = (epsilon-float(pair_active(half,J,r['diameter'])))/(2*half*r['n'])
                    lk,clk = (shared[k,r['code'],r['length'],name,level]
                              for name,level in (('links',.01),('clock',.005)))
                    values.append(dict(r,stress_complete=stress,reference_conclusive=.999,reference_flip=.001,
                        heldout_shared_link_1pct=lk,heldout_shared_clock_half_pct=clk,
                        max_parasite_per_chain_for_half_hiding=cap))
                names = ('Tcert','R_cert','clock_tolerance','stress_complete','max_parasite_per_chain_for_half_hiding',
                         'heldout_shared_link_1pct','heldout_shared_clock_half_pct')
                V = np.asarray([[v[x] for x in names]+[-v['complex_modes'],-v['decode_work_proxy']] for v in values])
                for i,r in enumerate(values):
                    dominated = np.any(np.all(V>=V[i]-1e-12,axis=1)&np.any(V>V[i]+1e-12,axis=1))
                    out['pareto'].append(dict(r,on_front=not bool(dominated)))


def run(output):
    import matplotlib
    started = perf_counter()
    output.mkdir(parents=True,exist_ok=True)
    data = {k:[] for k in TABLES}
    checks = {}
    archives(data,checks)
    codec_validation(checks)
    joint_physics(data,checks)
    demos(data,checks)
    coded_sweep(data,checks)
    print('Analytic grids, coding validation and small Fock checks complete',flush=True)
    parasitic_sweep(data,checks)
    robustness(data,checks)
    pareto(data)
    check_residuals(checks,TOL)
    for name,rows in data.items():
        columns = tuple(dict.fromkeys(k for r in rows for k in r))
        write_csv(output/f'experiment_020_{name}.csv',columns,rows)
    if (output/THEOREM).resolve()!=(ROOT/'results'/THEOREM).resolve():
        (output/THEOREM).write_text((ROOT/'results'/THEOREM).read_text(encoding='utf-8'),encoding='utf-8')
    from experiments.experiment_020_outputs import publish
    figures = publish(output,data)
    meta = dict(revision=repository_commit(),validation=checks,tolerance=TOL,runtime_s=perf_counter()-started,
        precision='float64 and complex128',python=platform.python_version(),numpy=np.__version__,
        scipy=scipy.__version__,matplotlib=matplotlib.__version__,gmax=1.,hbar=1.,
        payloads=PAYLOADS,lengths=LENGTHS,targets=TARGETS,eps_pair=EPSILONS,codes=CODES,
        physical_hopping='two identical rails, full link norm 2*|J|',
        heldout_seeds=SEEDS,robust_lengths=ROBUST_LENGTHS,robust_payloads=ROBUST_K,scenarios=SCENARIOS,
        link_levels=LINK_LEVELS,reschedule_grid=[float(GRID[0]),float(GRID[-1]),len(GRID)],
        ideal_plot_grid='153 full-period samples, 241 samples near first perfect transfer, exact recovery-window endpoints',
        joint_scope='two L=2 chains, product Fock snapshots and selected joint boundary instruments',
        demo_seeds=[DEMO_SEED,DEMO_SEED+1],parasitic_per_chain_norm=PARASITES,
        stress='independent ternary probability (.998001,.000999,.001) at frozen clock',
        table_rows={k:len(v) for k,v in data.items()},figures=figures)
    (output/'experiment_020_metadata.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(f'Experiment 020 completed in {perf_counter()-started:.1f}s',flush=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output-dir',type=Path,default=ROOT/'results')
    cli.add_argument('--payload',help='Binary payload for the end-to-end demonstration')
    cli.add_argument('--cells',type=int,choices=LENGTHS,default=64)
    cli.add_argument('--code',choices=CODES,default='uncoded')
    cli.add_argument('--seed',type=int,default=DEMO_SEED)
    cli.add_argument('--clock',type=float)
    cli.add_argument('--diagnostic-hash',action='store_true')
    args = cli.parse_args()
    if args.payload is not None:
        if not args.payload or any(b not in '01' for b in args.payload):
            cli.error('--payload must contain only bits')
        print(json.dumps(release_demo(np.array(list(map(int,args.payload))),args.code,args.cells,
                                     args.seed,args.clock,args.diagnostic_hash),indent=2))
    else:
        run(args.output_dir)


if __name__=='__main__':
    main()
