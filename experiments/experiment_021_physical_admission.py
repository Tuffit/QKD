"""Reproduce Experiment 021 with exact small operators and analytic large budgets."""

import argparse
import csv
from itertools import combinations
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_018_physics import Path as ParticlePath, engineered, transfer
from experiments.experiment_020_codes import channel_of, decode, encode, reliability, required_transfer
from experiments.experiment_020_multibit_timelock import (
    clock_need, endpoint, pair_active, passive_pair, physical_resources, record,
)
from experiments.experiment_021_operators import (
    binomial_soundness, conditional_bound, fock_study, log_choose, noisy_bounds, small_attacks,
)
from experiments.experiment_021_protocol import (
    LockedAudit, PolicyError, Receipt, expected_codeword, fixture_relation, force_candidates,
    masks, tag, transcript_check,
)


K_GRID = (2,4,6,8,10,12,16,20,24,32)
TARGETS = (.025,.01,.001,1e-6,2.**-32,2.**-128)
CODES = ('uncoded','hamming4')
K_BITS,LENGTH,SEED,EPSILON = 257,64,21021,.02
TABLES = ('budgets','targets','spectra','attacks','fock','protocol','detectors','transcript',
          'noise','comparisons','archive')


def budget(K,a,code):
    r = K-a
    resources = physical_resources(K_BITS,code,LENGTH)
    n = resources['n']
    omega,J = engineered(LENGTH)
    T = np.pi/(2*omega)
    tc = endpoint(J,r*resources['diameter'],EPSILON)
    pre = endpoint(J,K*resources['diameter'],EPSILON)
    per_register = -np.expm1(np.log(.05)/r)
    t95,_ = clock_need(required_transfer(K_BITS,code,per_register),omega,LENGTH-1)
    calibration = noisy_bounds(K,a,1e-4,1e-4)
    return dict(K=K,a=a,r=r,code=code,n=n,diameter=resources['diameter'],
        chains=K*n,complex_modes=K*resources['complex_modes'],majoranas=K*resources['majoranas'],
        sacrificial_chains=a*n,retained_chains=r*n,source_occupation_readouts=2*a*n,
        release_occupation_readouts=2*r*n,ideal=binomial_soundness(K,a),
        security_bits=log_choose(K,a)/np.log(2.),certified_post=tc,certified_pre_conservative=pre,
        perfect_clock=T,T95=t95,lock_ratio=tc/t95,strict_clock_ratio=tc/T,ideal_honest_accept=1.,
        ideal_honest_recovery=1.,example_independent_honest_accept=(1.-1e-4)**a,
        example_independent_honest_recovery=1.-(1e-4)**r,
        example_calibrated_joint_upper=calibration['proven'])


def budget_sweep(data):
    for K in K_GRID:
        sizes = sorted({1,K-1,K//2,max(1,K//3),min(K-1,2*K//3)})
        for a in sizes:
            data['budgets'].extend(budget(K,a,code) for code in CODES)
        a = K//2
        for alpha in (0.,1e-6,1e-4,1e-3,.01,.05):
            for eta in (0.,1e-8,1e-6,1e-4,1e-3,.01,.10):
                b = noisy_bounds(K,a,alpha,eta)
                data['noise'].append(dict(K=K,a=a,alpha=alpha,eta=eta,**b,
                    with_independent_common_fault=.99*b['proven']+.01,
                    conditional_at_accept_095=conditional_bound(b['proven'],.95)))
    for row in data['budgets']:
        row['pareto'] = not any(
            x['code']==row['code'] and x['chains']<=row['chains'] and x['ideal']<=row['ideal']
            and x['certified_post']>=row['certified_post'] and (
                x['chains']<row['chains'] or x['ideal']<row['ideal'] or
                x['certified_post']>row['certified_post'])
            for x in data['budgets'])
    for target in TARGETS:
        K = next(k for k in range(2,512) if log_choose(k,k//2)>=-np.log(target))
        a = next(a for a in range(K-1,0,-1) if log_choose(K,a)>=-np.log(target))
        for code in CODES:
            data['targets'].append(dict(target=target,analytic_extrapolation=K>max(K_GRID),**budget(K,a,code)))


def protocol_study(out,detectors,checks):
    rng = np.random.default_rng(SEED)
    w = np.r_[1,rng.integers(0,2,size=K_BITS-1)].astype(np.int8)
    batch = 'fixture'
    K,a = 4,2
    y,d = masks(w,rng,K)
    C = tag('preimage',batch,'',w)
    ids = tuple(f'register-{i}' for i in range(K))
    receipts = [Receipt(i,tag('masked',batch,i,v),tag('mask',batch,i,u)) for i,v,u in zip(ids,y,d)]
    relation = fixture_relation(C,batch,zip(y,d))
    validate = lambda candidate: tag('preimage',batch,'',candidate)==C
    record(checks,'fixture_relation',not relation)
    bad = y.copy()
    bad[-1] ^= 1
    record(checks,'all_label_relation_rejects',fixture_relation(C,batch,zip(bad,d)))
    for code in CODES:
        good = [encode(v,code) for v in y]
        inverted = [encode(v^1,code) for v in y]
        erased = [v.copy() for v in good]
        erased[0][0] = -1
        all_erased = [v.copy() for v in good]
        for v in all_erased:
            v[0] = -1
        cases = (
            ('honest',good,False,False),
            ('valid alternate codewords',inverted,False,False),
            ('one valid alternate codeword',[inverted[0],*good[1:]],False,False),
            ('wrong or erased symbol',erased,False,False),
            ('erasure on every source',all_erased,False,False),
            ('all outputs inverted',good,False,True),
            ('honest audit detector inversion',good,True,False),
            ('inverted physical symbols with inverted audit detector',[v^1 for v in good],True,False),
        )
        for name,observations,flip_audit,flip_release in cases:
            gate = LockedAudit(batch,receipts,a,relation)
            selected = gate.challenge(np.random.default_rng(SEED).integers)
            membership = []
            for j,i in enumerate(ids):
                if gate.aborted:
                    break
                if i in selected:
                    gate.open(i,'masked',y[j])
                    seen = observations[j]^1 if flip_audit else observations[j]
                    decoded = decode(seen,K_BITS,code)
                    membership.append(decoded is not None and np.array_equal(seen,encode(decoded,code)))
                    gate.sacrificial_verdict(i,expected_codeword(seen,y[j],code))
                else:
                    gate.open(i,'mask',d[j])
            remain = [j for j,i in enumerate(ids) if i not in selected]
            observations_at_release = [observations[j]^int(flip_release) for j in remain]
            result = force_candidates(observations_at_release,d[remain],K_BITS,code,validate)
            recovered = result.pop('preimage')
            if recovered is not None:
                record(checks,'actual_recovered_preimage',not np.array_equal(recovered,w))
            out.append(dict(code=code,test=name,audit_accepts=gate.accepted(),
                membership_on_inspected=all(membership),retained_attempted=len(remain),
                scope='release counterfactual if audit aborts',**result))
            if name in ('all outputs inverted','honest audit detector inversion',
                        'inverted physical symbols with inverted audit detector'):
                detectors.append(dict(code=code,scenario=name,audit_accepts=gate.accepted(),**result))
            if name=='honest':
                record(checks,'honest_batch',not gate.accepted() or result['decision']!='recovered')
            if name=='valid alternate codewords':
                record(checks,'membership_is_weaker',gate.accepted() or not all(membership))
            if name=='erasure on every source':
                record(checks,'erased_source_aborts',gate.accepted())
            if name=='inverted physical symbols with inverted audit detector':
                record(checks,'shared_inversion_counterexample',not gate.accepted() or result['decision']=='recovered')
        # A permissive validator supplies an explicit binding-failure control.
        result = force_candidates([good[0],inverted[1]],d[:2],K_BITS,code,lambda candidate: True)
        result.pop('preimage')
        record(checks,'distinct_valid_candidates',result['decision']!='binding failure')
        out.append(dict(code=code,test='intentionally nonbinding validator',audit_accepts=None,
            scope='forced-decoder unit control',**result))

    for attack in ('second challenge','cross-opening','false mask','identifier swap','duplicate identifier',
                   'retained source inspection','refusal','postchallenge substitution'):
        gate = LockedAudit(batch,receipts,a,True)
        gate.challenge(lambda n:0)
        protected = ids[a]
        try:
            if attack=='second challenge':
                gate.challenge(lambda n:0)
            elif attack=='cross-opening':
                gate.open(ids[0],'masked',y[0])
                gate.open(ids[0],'mask',d[0])
            elif attack=='false mask':
                gate.open(protected,'mask',d[a]^1)
            elif attack=='identifier swap':
                gate.open(protected,'mask',d[a+1])
            elif attack=='duplicate identifier':
                LockedAudit(batch,[receipts[0],receipts[0],*receipts[2:]],a,True)
            elif attack=='retained source inspection':
                gate.open(protected,'mask',d[a])
                gate.sacrificial_verdict(protected,True)
            elif attack=='refusal':
                for j in range(a):
                    gate.open(ids[j],'masked',y[j])
                    gate.sacrificial_verdict(ids[j],True)
                gate.open(protected,'mask',d[a])
                if gate.accepted():
                    raise AssertionError('Missing opening must not pass')
            else:
                out.append(dict(code='both',test=attack,scope='authenticated physical custody assumption',
                    decision='excluded by the ideal router model'))
                continue
        except PolicyError:
            decision = 'blocked by transcript guard'
        else:
            decision = 'incomplete and not accepted' if attack=='refusal' else 'unexpected'
        record(checks,'transcript_guard',decision=='unexpected')
        out.append(dict(code='both',test=attack,scope='software transcript guard',decision=decision))


def hiding_study(out,checks):
    masked,unmasked = transcript_check(4,2)
    record(checks,'masked_transcript',max(abs(masked),abs(unmasked-1.)))
    w0,w1 = np.zeros(K_BITS,dtype=int),np.ones(K_BITS,dtype=int)
    digest_tv = float(tag('preimage','fixture','',w0)!=tag('preimage','fixture','',w1))
    omega,J = engineered(LENGTH)
    T = np.pi/(2*omega)
    for code in CODES:
        b = budget(4,2,code)
        times = np.unique(np.r_[np.linspace(0.,T,201),b['certified_post'],b['certified_pre_conservative']])
        for t in times:
            factor = 2*b['diameter']
            p = transfer(t,omega,LENGTH-1)
            out.append(dict(code=code,kind='running clock',clock_fraction=t/T,effective_time=t,
                masked_classical_TV=masked,unmasked_classical_TV=unmasked,hash_demo_classical_TV=digest_tv,
                active_complete_upper=float(pair_active(t,J,factor)),
                conservative_before_challenge_upper=float(pair_active(t,J,2*factor)),
                passive_diameter_upper=float(passive_pair(p,factor))))
        for frac in (0.,.01,.05,.1,.2,.25,.4,.6,.8,1.):
            t = frac*T
            stay = np.cos(omega*t)**(2*(LENGTH-1))
            out.append(dict(code=code,kind='active during loading',clock_fraction=frac,effective_time=t,
                masked_classical_TV=masked,unmasked_classical_TV=unmasked,hash_demo_classical_TV=digest_tv,
                active_complete_upper=float(pair_active(t,J,2*b['diameter'])),
                conservative_before_challenge_upper=float(pair_active(t,J,4*b['diameter'])),
                passive_diameter_upper=float(passive_pair(transfer(t,omega,LENGTH-1),2*b['diameter'])),
                exact_honest_full_audit_accept=float(stay**(2*b['n'])),
                remaining_certified_interval=max(0.,min(b['certified_post']-t,
                    b['certified_post'] if t<=b['certified_pre_conservative'] else 0.))))
        record(checks,'certificate_endpoint',abs(float(pair_active(b['certified_post'],J,2*b['diameter']))-EPSILON))


def archive_rows(name):
    with (ROOT/'results'/name).open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))


def archive_study(out,checks):
    from experiments.experiment_010_hybrid_escrow import pad_model
    from experiments.experiment_012_operators import lift

    postselection = archive_rows('experiment_014_postselection.csv')
    old = next(row for row in postselection if row['type']=='full-deposit GHZ, every subset')
    (model,_,_),_ = pad_model(7)
    with np.load(ROOT/'results'/'experiment_014_certificates.npz') as archive:
        prefix = 'SYK_reference_0'
        U,W = archive['SYK_reference_U'],archive[f'{prefix}_intersection']
        Q,P = archive['SYK_reference_Q'],archive['SYK_reference_P']
        v = archive[f'{prefix}_q_ket']
        q = np.vdot(v,Q@v).real
        claimed = q*P+(1.-q)*(np.eye(len(P))-P)
        V = U@W
        E = V.conj().T@lift(model.regions['I'],archive[f'{prefix}_E_compact'])@V
        O = W.conj().T@(np.eye(len(P))-claimed)@W
        parity = archive['parity_span_effect']
    record(checks,'exp014_reference_basis',np.max(abs(W.conj().T@W-np.eye(2))))
    state = np.zeros(16)
    state[[0,-1]] = 1/np.sqrt(2)
    subset_results = []
    for selected in combinations(range(4),2):
        effect = np.ones((1,1))
        for j in range(4):
            effect = np.kron(effect,E if j in selected else O)
        subset_results.append(float(np.vdot(state,effect@state).real))
    ghz = float(min(subset_results))
    archive_ghz = float(old['joint_forced_opposite'])
    record(checks,'exp014_GHZ_reference_regression',max(abs(p-archive_ghz) for p in subset_results))
    out.append(dict(reference='014 projective GHZ reference',observable='accept and force opposite',archived=archive_ghz,
        replay=ghz,method='minimum over six subsets using archived effects compressed to the two-dimensional witness'))
    parity_state = np.zeros(8)
    parity_state[[0,-1]] = 1/np.sqrt(2)
    parity_accept = float(np.vdot(parity_state,np.kron(parity,np.eye(2))@parity_state).real)
    archived_parity = float(next(row for row in postselection if row['type']=='parity_cat')['admit'])
    record(checks,'exp014_parity_cat_replay',abs(parity_accept-archived_parity))
    out.append(dict(reference='014 parity-cat audit',observable='admit',archived=archived_parity,replay=parity_accept,
        method='archived parity effect on the audited pair of a three-register cat witness'))
    old_budget = next(row for row in archive_rows('experiment_014_budget.csv') if row['candidate']=='A'
                      and row['regime']=='equal retained reference' and row['retained']=='1000' and row['audit']=='100')
    out.append(dict(reference='014 collective bound',observable='all snapshot verifiers gap lower',
        archived=float(old_budget['all_snapshot_verifiers_gap_lower']),method='historical value only'))
    old_012 = next(row for row in archive_rows('experiment_012_transcript_attacks.csv')
                   if row['dynamics']=='SYK' and row['candidate']=='D' and row['copies']=='1000'
                   and row['clock']=='0.575' and row['access']=='all_accessible'
                   and row['announcements']=='keep genuine m')
    old_013 = next(row for row in archive_rows('experiment_013_frontier.csv')
                   if row['dynamics']=='SYK' and row['suite']=='local_keys' and row['copies']=='1000'
                   and row['clock']=='0.575' and row['alpha']=='0.95')
    for number,row,key in (('012',old_012,'consistency_epsilon_lower'),('013',old_013,'epsilon_lower')):
        out.append(dict(reference=f'{number} collective bound',observable='consistency gap lower',
            archived=float(row[key]),method='historical value only'))
    ideal = archive_rows('experiment_020_ideal.csv')
    robust = archive_rows('experiment_020_robust.csv')
    omega,J = engineered(LENGTH)
    mirror = float(ParticlePath(J).probability(np.pi/(2*omega)))
    record(checks,'L64_one_particle_mirror',abs(mirror-1.))
    for code in CODES:
        def matches(row):
            return row['k']==str(K_BITS) and row['code']==code and row['length']==str(LENGTH)
        archived = next(row for row in ideal if matches(row) and row['epsilon_pair']=='0.02' and row['q']=='0.95')
        b = budget(2,1,code)
        for key,result in (('Tcert',b['certified_post']),('Tcomplete95',b['T95']),('nominal_complete',1.)):
            val = float(archived[key])
            record(checks,'exp020_ideal_regression',abs(result-val))
            out.append(dict(reference=f'020 {code} ideal',observable=key,archived=val,replay=result,
                method='same chain, encoding and decoder'))
        old_fault = next(row for row in robust if matches(row) and row['scenario']=='shared detector fault'
                         and row['level']=='0.01')
        no_fault = reliability(channel_of(1.),K_BITS,code)
        flip = reliability(channel_of(1.,1.),K_BITS,code)
        for key in ('complete','undetected'):
            value = .99*no_fault[key]+.01*flip[key]
            old_value = float(old_fault[key])
            record(checks,'exp020_inversion_regression',abs(value-old_value))
            out.append(dict(reference=f'020 {code} shared inversion',observable=key,archived=old_value,replay=value,
                method='condition on the common fault, then decode'))


def comparison_rows():
    return [
        dict(architecture='Masked exact PST, uncoded or Hamming',ideal_K4_joint_upper=1/6,early_classical_TV=0.,
             trust='fixed ideal labels, authenticated router, initialized bulk, clock, isolation and ideal detectors'),
        dict(architecture='Unmasked exact PST',ideal_K4_joint_upper=1/6,early_classical_TV=1.,
             trust='same physical assumptions with preimage disclosure at audit'),
        dict(architecture='014 projective GHZ witness',demonstrated_witness_joint=1.,early_classical_TV=0.,
             trust='archival parity control invariant under global inversion, with TV for clear audit messages alone'),
        dict(architecture='No physical admission',demonstrated_witness_joint=1.,early_classical_TV=0.,
             trust='ideal fixed labels alone, no link to physical state'),
        dict(architecture='Trusted full preparation',ideal_K4_joint_upper=0.,early_classical_TV=0.,
             trust='trusted plaintext preparation and ideal functionality, isolated PST transfer'),
        dict(architecture='012 operator controls',trust='protected custody with a verification effect that can pass an inconsistent preparation'),
        dict(architecture='013 preparation-key controls',trust='voluntary preparation key can disagree with the unverified physical deposit'),
    ]


def run(output,plots=True):
    started = perf_counter()
    output.mkdir(parents=True,exist_ok=True)
    data = {table:[] for table in TABLES}
    checks = {}
    budget_sweep(data)
    small_attacks(data['attacks'],data['spectra'],record,checks)
    fock_study(data['fock'],data['spectra'],record,checks)
    protocol_study(data['protocol'],data['detectors'],checks)
    hiding_study(data['transcript'],checks)
    archive_study(data['archive'],checks)
    data['comparisons'] = comparison_rows()
    check_residuals(checks,1e-8)
    for table,rows in data.items():
        fields = tuple(dict.fromkeys(key for row in rows for key in row))
        write_csv(output/f'experiment_021_{table}.csv',fields,rows)
    from experiments.experiment_021_outputs import publish
    figures = publish(output,data,plots)
    meta = dict(revision=repository_commit(),seed=SEED,payload_bits=K_BITS,length=LENGTH,epsilon_pair=EPSILON,
        clock_unit='inverse maximum inter-cell bond norm, hbar=1',codes=CODES,rows={k:len(v) for k,v in data.items()},
        validations=checks,figures=figures,elapsed_seconds=perf_counter()-started,
        large_budget_scope='analytic conditional resource projections',
        classical_scope='ideal selectively openable fixed labels with a deterministic SHA-256 fixture for the simulations',
        noisy_scope='uniform calibrated product effects or explicit independent common flag',
        dependencies=dict(numpy=np.__version__,scipy=scipy.__version__))
    (output/'experiment_021_metadata.json').write_text(json.dumps(meta,indent=2)+'\n',encoding='utf-8')
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'results')
    parser.add_argument('--no-figures',action='store_true')
    args = parser.parse_args()
    data = run(args.output,not args.no_figures)
    print('Experiment 021 completed.',sum(map(len,data.values())),'table rows')


if __name__=='__main__':
    main()
