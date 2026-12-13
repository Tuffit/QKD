"""Execute the end-to-end timed escrow prototype and its security controls."""

import argparse
import json
from math import comb
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy
from scipy.optimize import brentq

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_017_models import embed
from experiments.experiment_017_strategies import (
    Evolution, coherent_pair, distance, fixed_axes, project, two_registers,
)
from experiments.experiment_018_physics import Path as ParticlePath, engineered, physical_chain, transfer
from experiments.experiment_020_channels import NOMINAL_INDEX, conditional
from experiments.experiment_020_codes import channel_of, encode, reliability, required_transfer
from experiments.experiment_020_multibit_timelock import (
    clock_need, corrected_endpoint, endpoint, pack_payload, pair_active, passive_pair, record, unpack_payload,
)
from experiments.experiment_021_operators import (
    averaged, binomial_soundness, conditional_bound, fock_study, ket, noisy_bounds, projector,
)
from experiments.experiment_021_physical_admission import archive_rows, budget
from experiments.experiment_021_protocol import PolicyError, tag, transcript_check
from experiments.experiment_022_protocol import SessionRegistry


SEED = 22022
K_BITS,LENGTH,EPSILON = 257,64,.02
CONFIGS = (('A','uncoded',8,5,.025),('B','hamming4',8,5,.025),
           ('C-uncoded','uncoded',8,4,.025),('C-Hamming','hamming4',8,4,.025))
CONFIGS += tuple((f'D{target:g}-{code}',code,K,a,target)
                for target,K,a in ((.01,9,5),(.001,13,8),(1e-6,23,13))
                for code in ('uncoded','hamming4'))
TABLES = ('resources','timeline','demonstrations','attacks','quantum','hiding','noisy_release',
          'calibration','hardware','repeated','classical')


def repeated_risk(epsilon,attempts):
    """Union bound and exact probability for independent retry of one saturator."""
    independent = 0. if attempts==0 else 1. if epsilon==1. else -np.expm1(attempts*np.log1p(-epsilon))
    return min(1.,attempts*epsilon),float(independent)


def any_success(probability,count):
    p = np.clip(probability,0.,1.)
    with np.errstate(divide='ignore'):
        return -np.expm1(count*np.log1p(-p))


def resource_study(data,checks):
    omega,J = engineered(LENGTH)
    for name,code,K,a,target in CONFIGS:
        b = budget(K,a,code)
        r,n,h = b['r'],b['n'],b['r']*b['diameter']
        T = b['perfect_clock']
        t_hide = b['certified_post']
        tolerated_target = -np.expm1(np.log(.05)/r)
        t95,timing = clock_need(required_transfer(K_BITS,code,tolerated_target),omega,LENGTH-1)
        record(checks,'same_021_resources',abs(t95-b['T95']))
        record(checks,'active_hidden_endpoint',abs(float(pair_active(t_hide,J,h))-EPSILON))
        record(checks,'T_release_PST',max(abs(float(ParticlePath(J).probability(T))-1.),t_hide-T))
        noisy = noisy_bounds(K,a,1e-4,1e-4)['proven']
        front = dict(config=name,target=target,code=code,K=K,a=a,r=r,chains=b['chains'],
            cells=b['chains']*LENGTH,complex_modes=b['complex_modes'],majoranas=b['majoranas'],
            bob_complex_modes=2*r*n,bob_majoranas=4*r*n,protected_complex_modes=2*(LENGTH-1)*r*n,
            protected_loading_links=b['chains']*(LENGTH-1),retained_protected_links=r*n*(LENGTH-1),
            source_audit_mode_reads=b['source_occupation_readouts'],T_hide=t_hide,T_release=T,T_complete95=t95,
            nominal_ratio=t_hide/T,ratio95=t_hide/t95,uncertified_interval=T-t_hide,
            erasure_clock_tolerance_for_95=timing,ideal_joint=b['ideal'],ideal_recovery=1.,
            noisy_example_joint_upper=noisy,arbitrary_shared_fault_upper=1.,
            explicit_1pct_common_flag_upper=.01+.99*noisy,analytic_only=name.startswith('D'),
            classical_role_checks=K,protected_interfaces='authenticated sacrificial source and retained boundaries',
            classical_layer='fixed labels, selective opens, authenticity, common relation and candidate validation')
        data['resources'].append(front)
        for tolerance in (0.,.001,.005,.01,.02):
            p = transfer(T*(1-tolerance),omega,LENGTH-1)
            m = reliability(channel_of(p),K_BITS,code)
            eta = 1.-float(m['complete'])
            upper = noisy_bounds(K,a,1e-4,eta)['proven']
            data['hardware'].append(dict(config=name,model='bounded shared readout clock',parameter=tolerance,
                single_good_failure=eta,whole_honest_recovery=float(any_success(1-eta,r)),
                joint_upper=upper,scope='uniform on good preparations at every supported fixed offset'))
        for level in (0.,1e-9,1e-8,1e-7,1e-6,1e-5):
            # Device-wide norm allowance covers all loaded registers, including
            # any parasitic path into equipment later removed by the audit.
            total = b['chains']*level
            corrected = corrected_endpoint(J,h,EPSILON,total)
            data['hardware'].append(dict(config=name,model='device-wide parasitic norm',parameter=level,
                total_norm=total,T_hide=corrected,scope='uniform Duhamel correction; no release calibration'))
            record(checks,'parasite_bound',abs(float(pair_active(corrected,J,h))+2*corrected*total-EPSILON))
        for level in (0.,.001,.01,.05,.10):
            elapsed = level*T
            p_stay = np.cos(omega*elapsed)**(2*(LENGTH-1))
            data['hardware'].append(dict(config=name,model='active transport during loading',parameter=level,
                elapsed_prestart=elapsed,remaining_hide=max(0.,t_hide-elapsed),
                passive_diameter_upper=float(passive_pair(transfer(elapsed,omega,LENGTH-1),h)),
                active_distance_upper=float(pair_active(elapsed,J,h)),
                honest_audit_pass=float(p_stay**(a*n)),scope='uniform scalar residual transport; audit completeness changes'))
        for level in (0.,.01,.05,.1):
            effective = J*(1+level)
            t = endpoint(effective,h,EPSILON)
            t_general = endpoint(effective,h,EPSILON,False)
            record(checks,'rescaled_link_certificate',abs(float(pair_active(t,effective,h))-EPSILON))
            data['hardware'].append(dict(config=name,model='certified link norm inflation',parameter=level,
                T_hide=t,T_hide_general_locality=t_general,
                scope='quadratic creator bound requires protected quadratic bulk; general locality fallback shown'))
        max_local = brentq(lambda e:noisy_bounds(K,a,e,e)['proven']-target,0.,.5,xtol=1e-13)
        for alpha,eta in ((0.,0.),(1e-6,1e-6),(1e-4,1e-4),(.001,.001),(.01,.01),(.05,.1),
                           (max_local,max_local)):
            noisy = noisy_bounds(K,a,alpha,eta)
            gm = max(0.,(target-noisy['proven'])/(1-noisy['proven'])) if noisy['proven']<1 else 0.
            data['calibration'].append(dict(config=name,K=K,a=a,target=target,alpha=alpha,eta=eta,**noisy,
                common_fault_1pct=.01+.99*noisy['proven'],shared_fault_max_at_local_values=gm,
                local_target_feasible=noisy['proven']<=target+1e-13,
                equal_error_threshold=max_local,conditional_if_accept_095=conditional_bound(noisy['proven'],.95)))
        for t in np.unique(np.r_[np.linspace(0,T,161),t_hide,t95]):
            p = float(transfer(t,omega,LENGTH-1))
            single = float(reliability(channel_of(p),K_BITS,code)['complete'])
            data['hiding'].append(dict(config=name,t=t,active_ideal=float(pair_active(t,J,h)),
                known_digest_tv=1.,passive_diameter=float(passive_pair(p,h)),
                honest_early_exact_recovery=float(any_success(single,r)),
                T_hide=t_hide,T_release=T,T95=t95))
        for N in (1,2,5,10,20,50,100,500,1000,10000,1000000):
            union,independent = repeated_risk(b['ideal'],N)
            data['repeated'].append(dict(config=name,attempts=N,per_batch=b['ideal'],union=union,
                independent_saturator=independent,fail_given_eventual_accept_saturator=1.))


def setup_batch(name,code='uncoded',variant='ideal',change=None,channel=None,registry=None,audit_inversion=False):
    registry = SessionRegistry() if registry is None else registry
    session,alice,router,bob = registry.setup(name,code=code,variant=variant,channel=channel,
        rng=np.random.default_rng(SEED+1),audit_inversion=audit_inversion)
    rng = np.random.default_rng(SEED)
    w = np.r_[1,rng.integers(0,2,K_BITS-1)].astype(np.uint8)
    expected = pack_payload(w)
    words = session.prepare(name,alice,expected,rng)
    if change is not None:
        change(words,w)
    session.deposit(name,alice,words)
    session.commit(name,alice)
    return session,alice,router,bob,expected


def audit_default(session,alice,router,omit=None,events=None,randbelow=None):
    name = session.session
    if randbelow is None:
        randbelow = np.random.default_rng(SEED+37).integers
    audited = session.challenge(name,router,randbelow)
    if events is not None:
        events('challenge',session)
    for identifier in session.identifiers:
        if identifier==omit:
            continue
        sacrificed = identifier in audited
        session.disclose(name,alice,identifier,'masked' if sacrificed else 'mask')
        if sacrificed and not session.audit_source(name,router,identifier):
            break
    if events is not None:
        events('audit',session)
    return session.finalize(name,router)


def demo_study(data,checks):
    def attack_row(actor,name,allowed,outcome,guarantee,limitation='',**numbers):
        data['attacks'].append(dict(actor=actor,attack=name,allowed=allowed,outcome=outcome,
            guarantee=guarantee,limitation=limitation,**numbers))

    def mutate(code,kind):
        def change(words,w):
            for j,i in enumerate(words):
                if kind=='invert every codeword':
                    words[i] = words[i]^1
                elif kind=='multiple inconsistent payloads' and j<5:
                    continue
                else:
                    bit = -1 if kind=='incorrect opening witness' or (kind=='multiple inconsistent payloads' and j%2) else 0
                    different = w.copy()
                    different[bit] ^= 1
                    # Linearity gives the encoded change without reading the private mask.
                    words[i] ^= encode(different^w,code)
        return change

    for code,variant in ((c,v) for c in ('uncoded','hamming4') for v in ('ideal','hash')):
        for case in ('A voluntary','B forced with Alice absent','C both paths'):
            name = f'{code}-{variant}-{case}'
            s,alice,router,bob,w = setup_batch(name,code,variant)
            timeline = data['timeline'] if code=='uncoded' and variant=='ideal' and case=='C both paths' else None
            def event(label,session):
                if timeline is not None:
                    timeline.append(dict(event=label,phase=session.phase.name,elapsed=session.elapsed))
            event('custody and commitment',s)
            s.advance_clock(name,router,13.)
            accepted = audit_default(s,alice,router,events=event)
            event('accept',s)
            s.start_clock(name,router)
            event('clock starts',s)
            record(checks,'paused_clock_origin',abs(s.elapsed))
            vv = None
            if case!='B forced with Alice absent':
                elapsed = .2*budget(8,5,code)['certified_post']
                s.advance_clock(name,router,13.+elapsed)
                vv = s.voluntary_open(name,alice,w)
                record(checks,'voluntary_delivery',s.voluntary_result(name,bob)!=vv)
                event('voluntary',s)
            else:
                s.disconnect(name,alice)
            ff = None
            if case!='A voluntary':
                s.advance_clock(name,router,s.scheduled_at)
                event('automatic capture',s)
                ff = s.forced_result(name,bob)
                s.terminate(name,router)
                event('terminate',s)
            record(checks,'end_to_end',not accepted or (vv is not None and vv.preimage!=w)
                   or (ff is not None and ff.preimage!=w))
            data['demonstrations'].append(dict(scenario=case,variant=variant,code=code,accepted=accepted,
                voluntary=None if vv is None else vv.decision,forced=None if ff is None else ff.decision,
                exact_complete_preimage=(ff or vv).preimage==w,message=(ff or vv).message,
                alice_after_admission=case!='B forced with Alice absent',agree=None if vv is None or ff is None else vv.preimage==ff.preimage))
    for code in ('uncoded','hamming4'):
        for kind in ('opposite message','incorrect opening witness','invert every codeword','multiple inconsistent payloads'):
            s,alice,router,bob,w = setup_batch(f'{code}-{kind}',code,'ideal',mutate(code,kind))
            ok = audit_default(s,alice,router,randbelow=(lambda n:0) if kind=='multiple inconsistent payloads' else None)
            status = 'audit aborted'
            if ok:
                s.start_clock(s.session,router)
                s.advance_clock(s.session,router,s.scheduled_at)
                status = s.forced_result(s.session,bob).decision
            record(checks,'mismatched_deposits',status!=('failed' if kind=='multiple inconsistent payloads' else 'audit aborted'))
            data['demonstrations'].append(dict(scenario=f'D {kind}',variant='ideal',code=code,accepted=ok,forced=status,
                exact_complete_preimage=False,alice_after_admission=False))
            attack_row('Alice',kind,True,status,'ideal joint 1/binomial(K,a)',
                'fixed subset replay' if ok else 'exact expected physical codeword check',code=code)
        s,alice,router,bob,_ = setup_batch(f'{code}-inverted-auditor',code,change=mutate(code,'invert every codeword'),
                                           audit_inversion=True)
        ok = audit_default(s,alice,router)
        s.start_clock(s.session,router)
        s.advance_clock(s.session,router,s.scheduled_at)
        read = s.forced_result(s.session,bob)
        record(checks,'common_audit_fault_conditional_attack',not ok or read.decision!='failed')
        attack_row('Alice','exploit shared audit inversion',True,'accepts and forced validation fails',
            'conditional attack succeeds on the fault branch',
            'violates ideal detector assumption and requires a separate common fault budget',code=code)
    attack_row('Alice','disappear after acceptance',True,'forced opening recovers the full preimage',
               'one good retained register suffices','honest deposits replayed for both architectures')
    for variant in ('ideal','hash'):
        name = f'{variant}-voluntary-validation'
        s,alice,router,bob,w = setup_batch(name,variant=variant)
        audit_default(s,alice,router)
        s.start_clock(name,router)
        wrong = unpack_payload(w).copy()
        wrong[0] ^= 1
        before = s.public_record(name)
        answer = s.voluntary_open(name,alice,pack_payload(wrong))
        record(checks,'bad_voluntary_before_capture',answer.decision!='rejected' or s.public_record(name)!=before)
        t_hide = budget(8,5,'uncoded')['certified_post']
        for when,t in (('admission',0.),('inside hiding',t_hide/2),('between deadlines',(t_hide+s.release_time)/2),
                       ('scheduled release',s.release_time)):
            s.advance_clock(name,router,t)
            answer = s.voluntary_open(name,alice,w)
            record(checks,'voluntary_scheduled_times',answer.preimage!=w)
            data['demonstrations'].append(dict(scenario='voluntary timing control',when=when,t=t,variant=variant,
                code=s.code,accepted=True,voluntary=answer.decision,exact_complete_preimage=answer.preimage==w))
        for kind,index in (('wrong voluntary message',0),('wrong voluntary randomness',-1),('modified payload length',None)):
            v = unpack_payload(w).copy()
            if index is not None:
                v[index] ^= 1
            trial = pack_payload(v if index is not None else v[:-1])
            answer = s.voluntary_open(name,alice,trial)
            record(checks,'wrong_voluntary',answer.preimage is not None)
            attack_row('Alice',kind,True,answer.decision,'same commitment in both paths',variant=variant)
        record(checks,'forced_unchanged_by_bad_voluntary_openings',s.forced_result(name,bob).preimage!=w)
        attack_row('Alice','multiple voluntary attempts',True,'correct repeats validate and incorrect repeats fail',
                   'all requests refer to the same commitment',variant=variant)

    gates = ('modify committed mask','refuse admission information','substitute a physical identifier',
             'voluntary with swapped session','inspect a retained source','request both opening roles',
             'rechallenge the batch','manipulate register identity','early ideal validation',
             'reset protected clock','impersonate Alice')
    for idx,attack in enumerate(gates):
        name = f'gate-{idx}'
        s,alice,router,bob,w = setup_batch(name)
        i = s.identifiers[-1]
        known = s.identifiers[0]
        result = 'rejected by policy'
        try:
            if idx==1:
                result = 'aborted on incomplete audit' if not audit_default(s,alice,router,omit=i) else 'unexpected'
            elif idx==2:
                s.deposit(name,alice,{known:np.zeros(s.n)})
            elif idx in (3,8,9,10):
                audit_default(s,alice,router)
                s.advance_clock(name,router,19.)
                s.start_clock(name,router)
                if idx==3:
                    s.voluntary_open('different-session',alice,w)
                elif idx==8:
                    s.forced_result(name,bob)
                elif idx==9:
                    s.advance_clock(name,router,0.)
                else:
                    s.voluntary_open(name,bob,w)
            else:
                s.challenge(name,router,lambda n:0)
                if idx==0:
                    s.disclose(name,alice,i,'mask',w)
                elif idx==4:
                    s.audit_source(name,router,i)
                elif idx==5:
                    s.disclose(name,alice,known,'masked')
                    s.disclose(name,alice,known,'mask')
                elif idx==6:
                    s.challenge(name,router,lambda n:0)
                else:
                    s.disclose(name,alice,'other-session/source','mask')
        except PolicyError:
            pass
        else:
            if idx!=1:
                result = 'unexpected'
        record(checks,'attack_policy',result=='unexpected')
        actor = 'Alice' if idx<4 else 'Bob'
        attack_row(actor,attack,idx==1,result,'transcript or clock policy in trusted model',
                   'physical enforcement is assumed' if idx in (2,4,7,8,9) else 'authenticated software interfaces')
    attack_row('Bob','exploit transport during loading',True,'effective time advanced in leakage control',
               'certificate uses actual elapsed time','paused audit completeness requires separate calibration')

    # Inject a deliberately nonbinding validator to exercise the conflict
    # report even when exactly one forced candidate passes that validator.
    from unittest.mock import patch
    s,alice,router,bob,w = setup_batch('nonbinding-control',change=mutate('uncoded','multiple inconsistent payloads'))
    audit_default(s,alice,router,randbelow=lambda n:0)
    s.start_clock(s.session,router)
    s.voluntary_open(s.session,alice,w)
    other = unpack_payload(w).copy()
    other[0] ^= 1
    with patch.object(s,'_matches',side_effect=lambda check:np.array_equal(check,other)):
        s.advance_clock(s.session,router,s.scheduled_at)
    conflict = s.forced_result(s.session,bob)
    record(checks,'cross_path_binding_conflict',conflict.decision!='binding failure' or conflict.preimage is not None)
    data['demonstrations'].append(dict(scenario='intentionally nonbinding validator control',variant='injected',
        code='uncoded',accepted=True,voluntary='validated',forced=conflict.decision,exact_complete_preimage=False))


def quantum_study(data,checks):
    out = data['quantum']
    P = np.diag([1.,0.])
    Q = np.eye(2)-P
    for K,a in ((2,1),(3,1),(4,2),(5,2),(6,3)):
        A = averaged(K,a,P,Q)
        eps = binomial_soundness(K,a)
        record(checks,'ideal_quantum_binomial',abs(np.linalg.eigvalsh(A)[-1]-eps))
        record(checks,'ideal_pattern_orthogonality',np.linalg.norm(A@A-eps*A,ord=2))
    K,a = 4,2
    A = averaged(K,a,P,Q)
    audit = averaged(K,a,P,np.eye(2))
    good,split,other = ket((0,0,0,0)),ket((0,0,1,1)),ket((1,1,0,0))
    entangled = (split+1j*other)/np.sqrt(2)
    mixture = (projector(good)+projector(split))/2
    cases = (('correlated mixture',mixture),('entangled saturator',projector(entangled)),
             ('selective abort',projector(split)/2))
    for name,rho in cases:
        yes = float(np.trace(rho@audit).real)
        joint = float(np.trace(rho@A).real)
        # For selective abort the private mixture flag identifies the good
        # branch. Refusing to open on that branch leaves a subnormalized depot.
        record(checks,'quantum_witness_bound',joint-binomial_soundness(K,a))
        if 'saturator' in name:
            record(checks,'quantum_saturation',abs(joint-1/comb(K,a)))
        if 'abort' in name:
            record(checks,'selective_abort_joint',abs(joint-float(np.trace(mixture@A).real)))
        row = dict(attack=name,accept=yes,joint_fail=joint,fail_given_accept=joint/yes,
                   proven=binomial_soundness(K,a),K=K,a=a)
        out.append(dict(study='audit quantum witness',**row))
        data['attacks'].append(dict(actor='Alice',allowed=True,outcome='exact quantum witness',
            guarantee='per-batch joint bound only',limitation='logical good/bad span with exact PST bad-word witness',**row))
    data['demonstrations'].append(dict(scenario='E entangled saturator',variant='ideal',code='local good/bad basis',
        accepted=1/6,forced='joint fail 1/6 and conditional fail 1'))
    controls,spectra = [],[]
    fock_study(controls,spectra,record,checks)
    omega,J = engineered(2)
    chain = physical_chain(J)
    evolution = Evolution.build(chain.H)
    dims,sites = chain.dims*2,(1,3)
    clock = .08*np.pi/(2*omega)
    boundary = two_registers(chain,evolution,clock)
    for row in boundary:
        record(checks,'admissible_boundary_model',row['trace_distance']-float(pair_active(clock,J,2)))
        record(checks,'admissible_boundary_normalization',row['record_norm_residual'])
        out.append(dict(study='early two-boundary attacks',t=clock,proven=float(pair_active(clock,J,2)),**row))
    U = np.kron(evolution.at(clock/3),evolution.at(clock/3))
    initial = np.column_stack([np.kron(v,v) for v in chain.initial.T])
    z,x = fixed_axes(dims[sites[0]])
    first = embed(z,dims,(sites[0],))@embed(z,dims,(sites[1],))
    probes = (embed(x,dims,(sites[1],)),embed(z,dims,(sites[1],)))
    pairs = [coherent_pair(tuple(U@b for b in project(U@q,O)),dims,sites)
             for q,O in zip(project(U@initial,first),probes)]
    adaptive_memory = sum(distance(pair) for pair in pairs)
    record(checks,'adaptive_memory',adaptive_memory-float(pair_active(clock,J,2)))
    out.append(dict(study='early two-boundary attacks',strategy='adaptive controls and retained coherent probe',
        trace_distance=adaptive_memory,t=clock,proven=float(pair_active(clock,J,2))))
    joint = next(row['trace_distance'] for row in boundary if row['strategy']=='single projective')
    for name,value in (('early joint boundary measurement',joint),
                       ('adaptive controls with quantum memory',adaptive_memory)):
        data['attacks'].append(dict(actor='Bob',attack=name,allowed=True,outcome='finite physical control simulated',
            guarantee='continuous bound for all admissible even strategies',trace_distance=value,
            limitation='two-cell, two-register numerical example'))


def noisy_study(data,checks):
    scenarios = (('links',.01),('clock',.01),('detector',.001),('shared detector fault',.01),
                 ('parasitic',.001),('calibration',.005))
    archive = archive_rows('experiment_020_robust.csv')
    for name,level in scenarios:
        chans,weights,*_ = conditional(LENGTH,name,level)
        at_release = chans[:,NOMINAL_INDEX,:]
        for code in ('uncoded','hamming4'):
            model = reliability(at_release,K_BITS,code)
            c,f,u = (model[i] for i in ('complete','failure','undetected'))
            record(checks,'noise_decoder_accounting',np.max(abs(c+f+u-1.)))
            reference = next(row for row in archive if row['scenario']==name and float(row['level'])==level
                and row['code']==code and row['k']=='257' and row['length']=='64'
                and (len(weights)==1 or row['correlation']=='shared'))
            record(checks,'archive_020_nominal_channels',abs(float(reference['complete'])-float(weights@c)))
            # Conditional on a static draw or common flag, the retained channels
            # act independently. Selecting the first decoder result omits the
            # commitment and is reported as a separate unsafe diagnostic.
            accepted = any_success(1.-f,3)
            wrong = np.divide(u,1.-f,out=np.zeros_like(u),where=f<1.)*accepted
            complete = float(weights@any_success(c,3))
            record(checks,'noisy_decoder_selection',max(float(weights@wrong)-1.,-complete))
            data['noisy_release'].append(dict(scenario=name,level=level,code=code,branches=len(weights),
                single_exact=float(weights@c),single_declared_fail=float(weights@f),single_undetected=float(weights@u),
                first_decoder_only_undetected=float(weights@wrong),ideal_validated_exact=complete,
                ideal_declared_fail=float(weights@(1.-c)**3),ideal_undetected=0.,
                worst_condition_single_exact=float(c.min()),scope='archived modeled channels and exact conditional decoding'))
        s,alice,router,bob,w = setup_batch(f'noisy-{name}',code='hamming4',channel=at_release[np.argmin(
            reliability(at_release,K_BITS,'hamming4')['complete'])])
        audit_default(s,alice,router)
        s.start_clock(s.session,router)
        s.disconnect(s.session,alice)
        s.advance_clock(s.session,router,s.scheduled_at)
        ff = s.forced_result(s.session,bob)
        record(checks,'validated_noise_output',ff.preimage is not None and ff.preimage!=w)
        data['demonstrations'].append(dict(scenario=f'F {name}',variant='ideal',code='hamming4',accepted=True,
            forced=ff.decision,exact_complete_preimage=ff.preimage==w,alice_after_admission=False))
    data['attacks'].append(dict(actor='Hardware',attack='common detector inversion',allowed='fault branch only',
        outcome='decoder accepts an opposite preimage and ideal validator rejects it',
        guarantee='unrestricted common faults make recoverability bound vacuous',
        limitation='1% frequency is an illustrative input, not calibrated hardware'))


def classical_study(data,checks):
    tv,_ = transcript_check(4,2)
    name = 'known-pair'
    s,alice,router,bob,encoded = setup_batch(name,variant='hash')
    w = unpack_payload(encoded)
    other = w.copy()
    other[0] ^= 1
    public = s.public_record(name)['commitment']
    distinguishes = float(public==tag('preimage',name,'',w) and public!=tag('preimage',name,'',other))
    record(checks,'known_preimage_distinguishing',abs(distinguishes-1.)+abs(tv))
    data['classical'].extend([
        dict(variant='ideal',case='complete authorized clear openings',known_preimage_TV=tv,
             oracle_gate='authenticated voluntary or protected scheduled candidate capture',scope='exact XOR enumeration and theorem'),
        dict(variant='hash',case='public preimage digest before the challenge',known_preimage_TV=distinguishes,
             oracle_gate='public offline candidate checking',scope='two known complete inputs; no message-level random-witness claim'),
    ])
    data['demonstrations'].append(dict(scenario='G public digest distinguishes known candidates',variant='hash',
        t=0.,known_preimage_TV=distinguishes))
    data['attacks'].append(dict(actor='Bob',attack='test known candidates against public digest',allowed=True,
        outcome='perfect early discrimination',guarantee='physical-only theorem remains separate',
        limitation='breaks full known-preimage hiding for the hash transcript',trace_distance=distinguishes))


def run(output,figures=True):
    started = perf_counter()
    output.mkdir(parents=True,exist_ok=True)
    data,checks = {k:[] for k in TABLES},{}
    resource_study(data,checks)
    demo_study(data,checks)
    quantum_study(data,checks)
    noisy_study(data,checks)
    classical_study(data,checks)
    check_residuals(checks,1e-8)
    for table,rows in data.items():
        write_csv(output/f'experiment_022_{table}.csv',tuple(dict.fromkeys(key for row in rows for key in row)),rows)
    from experiments.experiment_022_outputs import publish
    artifacts = publish(output,data,figures)
    meta = dict(revision=repository_commit(),seed=SEED,bits=K_BITS,L=LENGTH,epsilon_pair=EPSILON,
        clock_unit='inverse maximum supported inter-cell bond norm with hbar=1',
        rows={k:len(v) for k,v in data.items()},validations=checks,figures=artifacts,
        runtime_seconds=perf_counter()-started,numpy=np.__version__,scipy=scipy.__version__,
        scope='conditional mathematical prototype with isolated software capabilities and a public SHA-256 control')
    (output/'experiment_022_metadata.json').write_text(json.dumps(meta,indent=2)+'\n',encoding='utf-8')
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'results')
    parser.add_argument('--no-figures',action='store_true')
    args = parser.parse_args()
    data = run(args.output,not args.no_figures)
    print('Experiment 022 completed.',sum(map(len,data.values())),'table rows')


if __name__=='__main__':
    main()
