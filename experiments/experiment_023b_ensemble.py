"""Replay the paired 015B endpoints without changing its inputs or fit policy."""
import csv
import json
from pathlib import Path
import numpy as np
from experiments.experiment_009_inference import conditionals, effect_probs
from experiments.experiment_015b_interaction_sweep import (
    PROFILES, Study, archive_profiles, reference, grid, archive_grid, local_grid)
from experiments.experiment_015b_dynamics import (
    Components, Probe, evaluate, controlled_model, centered_rms, PILOT, SCHEMES)

ROOT = Path(__file__).resolve().parents[1]


def windows(t,early,late):
    """Independent scan of the original sampled thresholds, retaining every eligible run."""
    stop = next((i for i,v in enumerate(early) if v>.51+1e-12),len(t))
    spans = []
    i = stop
    while i<len(t):
        if late[i]<.95-1e-12:
            i += 1
            continue
        j = i
        while j+1<len(t) and late[j+1]>=.95-1e-12:
            j += 1
        if t[j]-t[i]>=.5-1e-12:
            spans.append((i,j))
        i = j+1
    return stop-1,spans


def replay():
    meta = json.loads((ROOT/'results/experiment_015b_metadata.json').read_text())
    with (ROOT/'results/experiment_015b_sweep.csv').open(newline='') as f:
        original = {(r['profile'],int(r['seed']),r['normalization'],float(r['g'])):r
                    for r in csv.DictReader(f)}
    rows,checks = [],{}
    for name,config in zip(PROFILES,archive_profiles(),strict=True):
        trained = {}
        for seed in [7,*meta['heldout_seeds']]:
            base,enc,desc = reference(Study(),config,seed)
            c = Components.from_model(base)
            probe = Probe(base,enc,desc,checks)
            full = seed==7 and name==PROFILES[0]
            t = np.unique(np.r_[archive_grid(),local_grid(config)]) if full else grid(seed)
            copies = config['copies']
            for scheme in SCHEMES:
                for g in (meta['preliminary_strengths'] if seed==7 else meta['heldout_strengths']):
                    H,scale = c.mix(g,scheme)
                    model = controlled_model(base,H)
                    if not np.array_equal(base.basis,model.basis):
                        raise AssertionError('Preparation changed')
                    state,signal,amp,adaptive,frozen,policy,accuracy = evaluate(model,enc,t,copies,checks,full)
                    if seed==7:
                        trained[scheme,g] = policy
                    old = original[name,seed,scheme,g]
                    seed7 = trained[scheme,g]
                    pilot = int(np.searchsorted(t,PILOT))
                    budget,_ = probe.spectral_budget(model,enc)
                    features = probe.state_row(state,pilot,budget,seed7.effects if seed7 else None)
                    ops = probe.operator_rows(model,PILOT)
                    i,intervals = windows(t,amp['snapshot_P_guess_upper'],accuracy)
                    _,dynamic = windows(t,amp['snapshot_P_guess_upper'],amp['independent_P_guess'])
                    raw = conditionals(effect_probs(state,policy.effects),copies,policy.rule).mean(axis=0) if policy else None
                    ungated = windows(t,amp['snapshot_P_guess_upper'],raw)[1] if policy else []
                    j,k = intervals[0] if intervals else (None,None)
                    e = model.energies
                    gaps = np.diff(e)
                    first = enc.states(model.coefficients)
                    power = sum(np.sum(abs(v)**2,axis=1) for bit in first for v in bit)/2
                    occupied = e[power>1e-10]
                    relevant = np.diff(occupied)
                    ret = np.mean([abs(np.exp(-1j*t[:,None]*e)@np.sum(abs(v)**2,axis=1))**2
                                   for bit in first for v in bit],axis=0)
                    row = dict(profile=name,seed=seed,normalization=scheme,g=g,copies=copies,
                        mu=base.config.mu,eta=base.config.eta,intra_multiplier=scale,
                        rms_energy=centered_rms(H),rms_link=centered_rms(c.link),
                        rms_intra=centered_rms(H-c.link),bandwidth=np.ptp(e),
                        gap_E1_E0=gaps[0],first_distinct_gap=e[e>e[0]+1e-10][0]-e[0],
                        min_populated_spacing=min(relevant[relevant>1e-10],default=None),
                        max_return_after_5=max(ret[t>=5]),pilot=PILOT,
                        **{'pilot_'+key:v for key,v in features.items()},
                        **{'pilot_'+key:np.mean([op[key] for op in ops]) for key in
                           ('mean_degree','weight_touching_Bob','weight_inside_Bob')},
                        frozen_T_lock=t[i],frozen_T_unlock=t[j] if intervals else None,
                        frozen_T_end=t[k] if intervals else None,frozen_R_lock=t[i]/t[j] if intervals else None,
                        frozen_width=t[k]-t[j] if intervals else None,frozen_peak_late=max(accuracy),
                        eligible_windows=len(intervals),calibrated_windows=len(dynamic),
                        calibrated_T_unlock=t[dynamic[0][0]] if dynamic else None,
                        policy_enabled_from=policy.enabled_from if policy else None,
                        fixed_without_gate_at_calibrated=raw[dynamic[0][0]] if dynamic and policy else None,
                        fixed_without_gate_first=t[ungated[0][0]] if ungated else None,
                        calibrated_ratio=t[i]/t[dynamic[0][0]] if dynamic else None,
                        calibrated_peak=max(amp['independent_P_guess']),peak_D=max(signal['D']),
                        peak_time=t[np.argmax(signal['D'])],archived_ratio=old['frozen_R_lock'])
                    for label,idx in [('lock',i),('release',j),('calibrated',dynamic[0][0] if dynamic else None)]:
                        diag = {} if idx is None else probe.state_row(state,idx,budget,policy.effects if policy else None)
                        for key in ('pad_trace_distance','accessible_state_weight','decoder_alignment','spectral_coherence'):
                            row[label+'_'+key] = diag.get(key)
                    delta = {}
                    for key in row:
                        target = {'calibrated_ratio':'optimal_local_then_count_R_lock',
                                  'calibrated_T_unlock':'optimal_local_then_count_T_unlock'}.get(key,key)
                        if target not in old or target in ('profile','normalization'):
                            continue
                        if (row[key] is None)!=(old[target]==''):
                            raise ValueError(f'Missingness mismatch {name} {seed} {key}')
                        if row[key] is not None:
                            delta[key] = abs(float(old[target])-float(row[key]))
                    row['max_replay_delta'] = max(delta.values())
                    row['fields_verified'] = len(delta)
                    rows.append(row)
            if seed in (7,73,127):
                print('Replayed',name,seed,flush=True)
    pairs = []
    for q in rows:
        if q['g'] or q['seed']==7:
            continue
        s = next(x for x in rows if x['g']==1 and all(x[k]==q[k] for k in ('profile','normalization','seed')))
        reported = (float(q['archived_ratio'])<float(s['archived_ratio'])
                    if q['archived_ratio'] and s['archived_ratio'] else None)
        defined = all(x['frozen_R_lock'] is not None for x in (q,s))
        exception = q['frozen_R_lock']<s['frozen_R_lock'] if defined else None
        if exception!=reported:
            raise ValueError('Archive and replay classify a seed differently')
        pairs.append(dict(profile=q['profile'],normalization=q['normalization'],seed=q['seed'],
            archive_exception=reported,replay_exception=exception,
            lock_Q=q['frozen_T_lock'],lock_SYK=s['frozen_T_lock'],
            release_Q=q['frozen_T_unlock'],release_SYK=s['frozen_T_unlock'],
            ratio_Q=q['frozen_R_lock'],ratio_SYK=s['frozen_R_lock'],
            ratio_difference=q['frozen_R_lock']-s['frozen_R_lock'] if defined else None,
            lock_factor=q['frozen_T_lock']/s['frozen_T_lock'],
            release_factor=q['frozen_T_unlock']/s['frozen_T_unlock'] if defined else None,
            calibrated_Q=q['calibrated_ratio'],calibrated_SYK=s['calibrated_ratio']))
    summaries = []
    for p in PROFILES:
        for scheme in SCHEMES:
            for g in (0.,1.):
                part = [r for r in rows if r['profile']==p and r['seed']!=7 and r['normalization']==scheme and r['g']==g]
                for metric in ('frozen_T_lock','frozen_T_unlock','frozen_width','frozen_R_lock','frozen_peak_late',
                        'gap_E1_E0','min_populated_spacing','rms_energy','pilot_spectral_coherence',
                        'pilot_accessible_state_weight','pilot_weight_touching_Bob','pilot_weight_inside_Bob',
                        'pilot_mean_degree','release_decoder_alignment','calibrated_ratio','eligible_windows',
                        'max_return_after_5','calibrated_T_unlock','peak_D'):
                    x = [r[metric] for r in part if r[metric] is not None]
                    summaries.append(dict(profile=p,normalization=scheme,g=g,metric=metric,n=len(x),
                        minimum=min(x),median=np.median(x),mean=np.mean(x),maximum=max(x)))
    return dict(ensemble=rows,exception_pairs=pairs,ensemble_summary=summaries),checks
