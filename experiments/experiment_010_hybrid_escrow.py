"""Test a QET opening and an autonomous opening of the same masked secret."""

import argparse
import json
from pathlib import Path
from platform import python_version
from time import perf_counter

import numpy as np
import scipy
from scipy.sparse.linalg import eigsh

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_003_fermionic_access import Access, norm_distance
from experiments.experiment_004_access import Algebra
from experiments.experiment_004_dynamics import merge
from experiments.experiment_004_static import BASELINE, MU, build_parts, configuration
from experiments.experiment_007_protocol import TOL, violation
from experiments.experiment_008_decoders import attack_probabilities
from experiments.experiment_008_states import ReleaseModel, bures_contribution, observable_projection
from experiments.experiment_008_windows import amplification, independent_guess, intervals
from experiments.experiment_009_inference import quality
from experiments.experiment_009_physics import Recipe, controlled_model, matched_hamiltonians, pack, prepare
from mq_imbalanced import h_eta_register_pairing, joint_majorana_operators
from qet_protocol import compute_xi_kappa, optimal_theta_closed_form
from syk_hamiltonian import generate_couplings, ground_state_gap
from symmetry import build_sigma_quartic


DEMO=(6,4,0.,.3,('q0123','b01','b45','b45'))
REFERENCE=(8,4,1.,MU,BASELINE)
BUDGETS=(1,10,100,1000)
ALPHA=.05
EPSILON=.01
MIN_WINDOW=.5
DATASETS=('parameters','curves','windows','voluntary_verification','delayed_choice','early_access','paired_pad')


def projectors(unit,A):
    return ((unit+A)/2,(unit-A)/2)


def message_secret(mask,outcome,pad=0):
    return mask ^ outcome ^ pad


def likelihood_effect(honest,opposite,min_accept=1-ALPHA):
    """Randomized Neyman–Pearson effect on the available spectral record."""
    ratio=np.zeros_like(honest)
    mask=opposite>0.
    ratio[mask]=honest[mask]/opposite[mask]
    ratio[(~mask)&(honest>0.)]=np.inf
    remaining=min_accept
    weights=np.zeros_like(honest)
    for k in np.argsort(-ratio,kind='stable'):
        if remaining<=0. or honest[k]==0.:
            break
        if honest[k]>=remaining:
            weights[k]=remaining/honest[k]
            break
        weights[k]=1.
        remaining-=honest[k]
    return weights


def optimal_outcome(first,second):
    """The two density matrices include their original Born weights."""
    return .5+norm_distance(first-second)


def branch_matrices(algebra,wave):
    return [algebra.ensemble(wave[:,:,m:m+1]) for m in (0,1)]


def commute_snapshot(n,eta,mu,seed):
    """Sparse snapshot for the second interpretation of a Majorana count."""
    j=joint_majorana_operators(n//2)
    disorder=generate_couplings(n,seed=seed)
    H=h_eta_register_pairing(j,disorder,disorder,eta,mu)
    if n>=12:
        initial=np.random.default_rng(seed).normal(size=H.shape[0])
        values,kets=eigsh(H,k=2,which='SA',v0=initial,tol=1e-12)
        order=np.argsort(values)
        g=kets[:,order[0]]
        if values[order[1]]-values[order[0]]<TOL or np.linalg.norm(H@g-values[order[0]]*g)>TOL:
            raise RuntimeError('Unresolved sparse ground state in the size comparison')
    else:
        g=ground_state_gap(H,k=2)['ground_state']
    A=build_sigma_quartic(j['L'],(0,1,2,3))
    full=Access.build('full_right',tuple(range(n//2,n)),n)
    pair=[]
    for sign in (1.,-1.):
        factor=((g+sign*(A@g))/2)[None,:,None]
        pair.append(full.ensemble(factor)[0][0])
    prior=np.array([np.trace(x).real for x in pair])
    weighted=float(optimal_outcome(*pair))
    balanced=.5+.5*float(norm_distance(pair[0]/prior[0]-pair[1]/prior[1]))
    return {'case':'size_snapshot','N_total':2*n,'N_side':n,'eta':eta,'mu':mu,'seed':seed,'Alice':'q0123',
            'P_guess_weighted':weighted,'P_guess_equalized':balanced,'P_guess_prior_only':float(prior.max())}


def qet_model(spec,operator=None,seed=7):
    n,a,eta,mu,names=spec
    config=configuration(build_parts(n,a,seed),eta,mu)
    graph=ReleaseModel(config,names)
    number=n*2
    Aname=operator or names[0]
    A=config.parts.operators[Aname].matrix
    B=config.parts.operators[names[2]].matrix
    P=projectors(config.parts.unit,A)
    initial=tuple(((p@config.ground)[:,None],) for p in P)
    active,enc=pack(graph,Aname,initial)
    support=config.energy_support
    active.regions={**active.regions,'energy_support':Algebra.build('energy_support',support,n)}
    corr=compute_xi_kappa(config.ground,config.H,config.H_B,A,B)
    theta=float(optimal_theta_closed_form(corr['xi'],corr['kappa'])['theta'])
    return active,enc,P,B,theta,{'N_total':number,'N_side':n,'eta':eta,'mu':mu,'seed':seed,
                               'Alice':Aname,'Bob':names[2],'theta_qet':theta,
                               'kappa':float(corr['kappa']),'xi':float(corr['xi']),
                               'energy_support':list(support)}


def mask_metrics(algebra,wave,ground,checks):
    first,second=branch_matrices(algebra,wave)
    combined=first+second
    independent=algebra.ensemble(ground[None,:,None])[0]
    merge(checks,no_signalling_at_preparation=np.max(abs(combined[0]-independent)),
          branch_normalization=np.max(abs(np.trace(combined,axis1=-2,axis2=-1)-1)))
    gap=np.clip(2*bures_contribution(first,second,checks),0.,1.)
    d=np.clip(2*norm_distance(first-second),0.,1.)
    p=.5+.5*d
    return {'D':d,'F':(1.-gap)**2,'fidelity_root_gap':gap,'p0':p,'p1':1-p},(first,second)


def outcome_effect(first,second):
    vals,U=np.linalg.eigh(first-second)
    kept=U[:,vals>1e-13]
    return kept@kept.conj().T


def correct_from_effect(pair,E):
    first,second=pair
    return np.clip(np.trace(second,axis1=-2,axis2=-1).real+np.einsum('tij,ji->t',first-second,E).real,0.,1.)


def fixed_mask_p(pair,index):
    return correct_from_effect(pair,outcome_effect(pair[0][index],pair[1][index]))


def release_window(times,signal,budget):
    amp=amplification(signal,budget)
    late=amp['independent_P_guess']
    possible=[(i,j) for i,j in intervals(late>=.95-1e-12) if times[j]-times[i]>=MIN_WINDOW-1e-12]
    coarse=quality(times,amp['snapshot_P_guess_upper'],late,EPSILON,ALPHA,MIN_WINDOW,0.)
    return amp,coarse,(possible[0] if possible else None)


def force_digest(times,signal,pair,budget,frozen=None,upper=None):
    amp,coarse,first=release_window(times,signal,budget)
    bounds=amp['snapshot_P_guess_upper'] if upper is None else upper
    late=amp['independent_P_guess']
    best_index=int(np.argmax(late))
    anchor=first[0] if first is not None else best_index
    if frozen is None:
        frozen=fixed_mask_p(pair,anchor)
    fixed=independent_guess(frozen,1-frozen,budget)
    if budget==1:
        fixed=frozen
    joint=quality(times,bounds,fixed,EPSILON,ALPHA,MIN_WINDOW,0.)
    summary={**joint,'P_early_optimal_0':float(amp['independent_P_guess'][0]),
             'P_early_upper_0':float(bounds[0]),'P_fixed_peak':float(fixed.max()),'P_time_calibrated_peak':float(late.max()),
             'time_calibrated_earliest_window':float(times[first[0]]) if first else None,
             'time_calibrated_window_end':float(times[first[1]]) if first else None,'fixed_calibration_Jt':float(times[anchor]),
             'time_calibrated_joint_feasible':coarse['feasible']}
    return summary,fixed,bounds,late


def pad_model(seed):
    meta=json.loads((ROOT/'results'/'experiment_009_metadata.json').read_text(encoding='utf-8'))
    ref=next(r for r in meta['selected_schedules'] if r['config']=='A' and r['copies']==1000)
    cfg=configuration(build_parts(8,4,seed),ref['eta'],ref['mu'])
    storage=ReleaseModel(cfg,BASELINE)
    return prepare(storage,Recipe(ref['recipe'],archive=ref['recipe']),{}),ref


def pad_metrics(model,encoding,times,checks):
    algebra=model.regions['I']
    signals=encoding.states(model.evolve(times))
    states=tuple(algebra.ensemble(bit[0]) for bit in signals)
    pair=tuple(rho/2 for rho in states)
    gap=bures_contribution(*states,checks)
    d=np.clip(norm_distance(states[0]-states[1]),0.,1.)
    merge(checks,pad_hiding_at_preparation=d[0])
    d[0]=0.
    gap[0]=0.
    p=.5+.5*d
    return {'D':d,'F':(1-gap)**2,'fidelity_root_gap':gap,'p0':p,'p1':1-p},pair


def parity_signal(first,second):
    # The public mask blocks contain opposite copies of
    # (first_0-first_1) tensor (second_0-second_1)/2, with weighted marginals.
    d=first['D']*second['D']
    p=.5+.5*d
    return {'D':d,'F':second['F'],'fidelity_root_gap':second['fidelity_root_gap'],'p0':p,'p1':1-p}


def certify_parity_at_samples(pair,pad_pair,signal,checks):
    for idx in (0,len(signal['D'])//3,len(signal['D'])-1):
        observed=norm_distance(np.kron(pair[0][idx]-pair[1][idx],2*(pad_pair[0][idx]-pad_pair[1][idx])))
        merge(checks,parity_trace_factorization=abs(observed-signal['D'][idx]))


def rotate(kets,B,angle):
    return np.cos(angle)*kets-1j*np.sin(angle)*(B@kets)


def spectral_probability(states,readout):
    _,basis,groups=readout
    return (abs(basis.conj().T@states)**2).sum(axis=1)@groups


def average_work(pair,H,B,angles):
    return float(sum(np.vdot(x,H@x).real-np.vdot(y,H@y).real
                     for x,y in zip(pair,(rotate(x,B,a) for x,a in zip(pair,angles)))))


def voluntary(tag,model,enc,B,theta,times,checks):
    cfg=model.config
    readout=observable_projection(cfg.H_B.toarray())
    actual=model.evolve(times)
    output=[]; decoders={}
    algebra=model.regions['energy_support']
    for t,wave in zip(times,actual):
        pair=tuple(wave[:,m:m+1] for m in (0,1))
        def conditional_distance(states):
            densities=[algebra.ensemble(x[None])[0] for x in states]
            densities=[rho/np.trace(rho).real for rho in densities]
            return float(norm_distance(densities[0]-densities[1]))
        tv=conditional_distance(pair)
        for label,angles in (('feedback',(theta,-theta)),('zero',(0.,0.)),('blind_pi_over_8',(np.pi/8,np.pi/8))):
            work=average_work(pair,cfg.H_B,B,angles)
            merge(checks,work_locality=abs(work-average_work(pair,cfg.H,B,angles)))
            for claim in (0,1):
                # Both hypotheses use the same Bob operation for this announced value.
                rotated=tuple(rotate(x,B,angles[claim]) for x in pair)
                energies=[spectral_probability(x,readout) for x in rotated]
                normalized=[x/x.sum() for x in energies]
                h,q=normalized[claim],normalized[1-claim]
                w=likelihood_effect(h,q)
                energy_tv=float(np.clip(.5*abs(h-q).sum(),0,1))
                merge(checks,verifier_honest_calibration=abs(w@h-(1-ALPHA)),
                      verifier_against_random_acceptance=max(0.,float(w@q)-(1-ALPHA)))
                merge(checks,outcome_rotation_trace_invariance=abs(tv-conditional_distance(rotated)),
                      energy_readout_contractivity=max(0.,energy_tv-tv))
                output.append({'case':tag,'Jt':float(t),'verifier':label,'announced_outcome_bit':claim,
                               'work_mean':work,'energy_total_variation':energy_tv,
                               'honest_acceptance':float(w@h),'false_announcement_acceptance':float(w@q),
                               'energy_levels':readout[0].tolist(),'acceptance_weights':w.tolist(),
                               'honest_energy_pmf':h.tolist(),'false_energy_pmf':q.tolist()})
                if label=='feedback':
                    decoders[float(t),claim]=(readout,w,angles[claim])
        # A claim verifier based on the full declared energy-machine access
        # supplies a measurement-limited benchmark without an energy readout.
        output.append({'case':tag,'Jt':float(t),'verifier':'full_accessible_state_tv','energy_total_variation':None,
                       'conditional_state_trace_distance':tv})
    return output,decoders


def force_on_branch(model,algebra,branches,E,wait,claim):
    if not branches:
        return 0.
    x=np.column_stack(branches)
    y=model.evolve(wait,x)[0]
    state=algebra.ensemble(y[None])[0]
    effect=E if claim==0 else np.eye(algebra.dimension)-E
    return float(np.clip(np.trace(state@effect).real,0.,1.))


def delayed_choice(tag,model,enc,P,B,decoders,times,forcing_times,checks):
    # The one left apparatus and the public mask are fixed across both declarations.
    rows=[]
    full=model.regions['II']
    fixed_c=0
    g0=model.config.ground[:,None]
    for t in times:
        wave=model.evolve(t)[0]
        pair=[wave[:,i:i+1] for i in (0,1)]
        stationary=model.evolve(t,g0)[0]
        undone=[P[0]@pair[0]+P[1]@pair[1],P[1]@pair[0]+P[0]@pair[1]]
        if t==0.:
            merge(checks,coherent_preparation_reversal=np.linalg.norm(undone[0]-g0)+np.linalg.norm(undone[1]))
        late=[P[0]@stationary,P[1]@stationary]
        all_bases=model.config.parts.operators
        A=P[0]-P[1]
        flip=next((o.matrix for _,o in sorted(all_bases.items()) if max(o.indices)<model.config.parts.a
                   and np.max(abs((o.matrix@A+A@o.matrix).data),initial=0.)<TOL),None)
        for force_time in sorted(set(float(x) for x in forcing_times if x>=t)):
            force_initial=branch_matrices(full,model.evolve([force_time]))
            E=outcome_effect(force_initial[0][0],force_initial[1][0])
            cases={
                'early_measure_adaptive_announcement':lambda d:pair,
                'early_measure_selective_abort':lambda d:[pair[d]],
                'stationary_defer_measurement_always_announce':lambda d:late,
                'stationary_defer_measurement_selective_abort':lambda d:[late[d]],
                'coherent_precommit_erase_and_remeasure':lambda d:[q@x for x in undone for q in P],
                'coherent_precommit_erase_and_postselect':lambda d:[P[d]@x for x in undone],
            }
            if flip is not None:
                cases['early_measure_flip_Alice_on_mismatch']=lambda d:[pair[d],flip@pair[1-d]]
            for strategy,choices in cases.items():
                record={}
                for secret in (0,1):
                    claim=message_secret(fixed_c,secret)
                    branches=choices(claim)
                    readout,w,angle=decoders[float(t),claim]
                    probs=spectral_probability(rotate(np.column_stack(branches),B,angle),readout)
                    accept=float(w@probs)
                    force=force_on_branch(model,full,branches,E,force_time-t,claim)
                    record[secret]=accept,force
                v=[record[i][0] for i in (0,1)]
                f=[record[i][1] for i in (0,1)]
                rows.append({'case':tag,'opening_Jt':float(t),'forced_Jt':force_time,'forced_access':'II',
                             'policy':strategy,'fixed_mask':fixed_c,'voluntary_accept_0':v[0],'voluntary_accept_1':v[1],
                             'tested_binding_violation':violation({'shared':tuple(v)}),
                             'counterfactual_force_support_0':f[0],'counterfactual_force_support_1':f[1],
                             'counterfactual_force_sum':sum(f),'force_paths':'alternative executions without the energy readout'})
    return rows


def time_grid():
    return np.unique(np.round(np.r_[0.,np.geomspace(1e-5,.1,42),np.arange(.1,10.001,.025),
                                    np.arange(10.,100.001,.25),.5,1.,3.8075,4.,23.5],12))


def dump(output,name,rows):
    fields=tuple(dict.fromkeys(k for row in rows for k in row))
    write_csv(output/f'experiment_010_{name}.csv',fields,
              ({k:json.dumps(v,separators=(',',':')) if isinstance(v,(list,tuple)) else v for k,v in row.items()}
               for row in rows))


def record_signal(data,tag,case,access,model_type,times,signal,pair,checks,pad=None,pad_pair=None):
    if pad is not None:
        combined=parity_signal(signal,pad)
        certify_parity_at_samples(pair,pad_pair,combined,checks)
    for copies in BUDGETS:
        if pad is None:
            summary,fixed,upper,late=force_digest(times,signal,pair,copies)
        else:
            _,_,first=release_window(times,combined,copies)
            anchor=first[0] if first else int(combined['D'].argmax())
            frozen=.5+.5*(2*fixed_mask_p(pair,anchor)-1)*(2*fixed_mask_p(pad_pair,anchor)-1)
            # Supplying m for free leaves precisely the pad-rail discrimination.
            # Its fidelity provides a valid upper bound when the mask is public.
            summary,fixed,upper,late=force_digest(times,combined,None,copies,frozen=frozen)
        common={'case':tag,'encoding':case,'access':access,'dynamics':model_type,'copies':copies}
        data['windows'].append({**common,**summary})
        for i,t in enumerate(times):
            data['curves'].append({**common,'Jt':float(t),'P_guess_achievable':float(late[i]),
                                   'P_guess_upper':float(upper[i]),'P_fixed_decoder':float(fixed[i]),
                                   'P_outcome_optimal_single':float(signal['p0'][i]),
                                   'P_pad_optimal_single':float(pad['p0'][i]) if pad is not None else None})


def early_attacks(tag,model,encoding,pad_entry,cutoffs,checks,masses):
    policies=('passive','two_projective','three_adaptive_projective','three_adaptive_weak','coherent_memory')
    pmodel,penc=pad_entry
    rows=[]
    for t in cutoffs:
        for access in ('I','II','energy_support'):
            alg=model.regions[access]
            for name in policies:
                measured=attack_probabilities(model,alg,encoding,t,name,checks)
                p=float(np.clip(masses[1]+measured[0]-measured[1],0,1))
                pad_prob=attack_probabilities(pmodel,pmodel.regions['I'],penc,t,name,checks)
                r=.5+.5*float(pad_prob[0]-pad_prob[1])
                q=.5+.5*(2*p-1)*(2*r-1)
                for budget in BUDGETS:
                    rows.append({'case':tag,'Jt':t,'access':access,'policy':name,'copies':budget,
                                 'P_guess_direct':float(independent_guess(p,1-p,budget)),
                                 'P_guess_two_rail':float(independent_guess(q,1-q,budget)),
                                 'description':'explicit within-instance intervention, then independent repetitions'})
    return rows


def pad_verifier_rows(tag,pad_signal,times,voluntary_times):
    rows=[]
    for t in voluntary_times:
        idx=int(np.flatnonzero(times==t)[0])
        for budget in BUDGETS:
            amp=amplification(pad_signal,budget)
            d=2*float(amp['snapshot_P_guess_upper'][idx]) - 1.
            rows.append({'case':tag,'Jt':float(t),'copies':budget,'QET_only_honest_acceptance':.95,
                         'QET_only_flip_pad_acceptance':.95,'QET_only_same_strategy_binding_violation':.90,
                         'passive_pad_distance_upper':d,
                         'minimum_false_pad_acceptance_if_honest_95':max(0.,.95-d),
                         'proven_for':'fixed transcript with genuine m, independent pad rail and any passive verification at that clock',
                         'QET_only_scope':'the verifier reads only the genuine QET transcript, with a separately calibrated 95% acceptance'})
    return rows


def report(output,meta,data):
    shots=[x for x in data['parameters'] if x['case']=='size_snapshot']
    origin=[x for x in data['curves'] if x['Jt']==0 and x['copies']==1 and x['encoding']=='direct_mask' and x['dynamics']=='SYK']
    early=next(x for x in origin if x['case']=='six_per_side_quartic' and x['access']=='II')
    windows=data['windows']
    good=[x for x in windows if x['feasible']]
    demo_vol=[r for r in data['voluntary_verification'] if r['case']=='six_per_side_quartic' and r['Jt']==0 and
              r['verifier'] in ('feedback','blind_pi_over_8')]
    baseline=[r for r in data['voluntary_verification'] if r['case']=='eight_per_side_qet_reference' and r['Jt']==0 and
              r['verifier']=='feedback']
    demo_attacks=[r for r in data['delayed_choice'] if r['case']=='six_per_side_quartic']
    d0=[r for r in demo_attacks if r['opening_Jt']==0]
    attack=max(d0,key=lambda r:r['tested_binding_violation'])
    delayed=max(demo_attacks,key=lambda r:r['tested_binding_violation'])
    demo_fixed=lambda kind: next(w for w in windows if w['case']=='six_per_side_quartic' and w['encoding']=='two_rail'
                                and w['access']=='QET energy_support + pad I' and w['copies']==1000 and w['dynamics']==kind)
    syk,quad=(demo_fixed(kind) for kind in ('SYK','quadratic'))
    same_lock_attacks=[r for r in data['early_access'] if r['case']==syk['case'] and r['access']=='energy_support'
                       and r['copies']==syk['copies'] and r['Jt']==syk['T_lock']]
    locked_attack=max((r['P_guess_two_rail'] for r in same_lock_attacks),default=None)
    lines=[
        '# Experiment 010 — Timed QET commitment and autonomous escrow',
        '',
        'This experiment tests whether two opening paths recover the same bit and whether the voluntary path authenticates the value released by the autonomous path. The probability threshold is 51% early guessing and at least 95% late guessing across a sampled window of width 0.5 or more in dimensionless time. Hiding statements concern a declared physical access algebra and the full public mask. The verification threshold is 95% honest acceptance in the one-shot message test.',
        '',
        '## Encodings',
        '',
        '- **Direct mask.** Alice turns the sign of a local projective measurement into a bit m and publishes c = s XOR m at preparation. To open voluntarily she reveals m. Bob decodes s and tests the message with a QET-conditioned energy measurement. If no message arrives, Bob waits and uses a fixed calibrated outcome measurement to recover m and thus s.',
        '- **Two rails.** Alice also draws an independent uniform pad r and prepares a separate autonomous release register carrying r. She publishes c = s XOR m XOR r. Voluntary opening reveals both m and r. Forced opening reads both registers. Bob has restricted-right access to the pad rail. The preparation, mask, clocks, Hamiltonians, gates and readout hypotheses are fixed by the stated model. The voluntary energy measurement can consume the QET rail. The experiments compare alternative executions on the same encoded hypotheses.',
        '',
        'There is no post-preparation message in either forced path. In both encodings the honest messages recover s exactly on the classical path. The autonomous probabilities measure recovery of that same s, including decoder errors. Nominal forcing assumes custody that preserves the prepared input, prevents later Alice interventions and fixes the Hamiltonian until readout. The adversarial rows relax the restriction on Alice’s local interventions. A failed destructive energy check has no implicit fallback on the consumed register.',
        '',
        '## Outcome prediction, no-signalling and access',
        '',
        f'With 12 Majoranas total and the checked-in tutorial parameters (seed 7, η = 0, μ = 0.3), full-right outcome guessing is **{early["P_outcome_optimal_single"]:.4%}** for the quartic measurement. The checked-in tutorial uses eight Majoranas per side. The separate 12-per-side snapshot and the checked-in geometry are included to make the size ambiguity explicit. The external demo configuration that produced roughly 95.4% was unavailable, so these are documented reference runs.',
        '',
        'The reported outcome probabilities use the actual Born priors. The snapshots also report equalized priors and prior-only guessing. An outcome can be predictable from correlations while the nonselective measurement leaves the remote reduced state unchanged at preparation. For a fixed public c in the direct mask, the outcome and secret are in one-to-one correspondence. Without c, averaging over outcomes gives the same state for both secrets. [Watrous, The Theory of Quantum Information](https://johnwatrous.com/wp-content/uploads/TQI.pdf#page=132)',
        '',
        '| Setting | Total Majoranas | Weighted outcome guessing with full-right access | Equalized priors | Prior only |',
        '|---|---:|---:|---:|---:|',
    ]
    for row in shots:
        lines.append(f"| Tutorial parameters | {row['N_total']} | {row['P_guess_weighted']:.6f} | {row['P_guess_equalized']:.6f} | {row['P_guess_prior_only']:.6f} |")
    lines.extend([
        '',
        'The access labels are I for restricted right, II for full right, and energy support for the actual support of the shifted Bob Hamiltonian. The energy-support view includes left modes when the meter uses pairing terms. If this meter exposes extra modes to Bob before opening, the energy-support leakage is the applicable calculation. A genuinely gated meter requires a trusted access restriction.',
        '',
        '## Forced decoding and early leakage',
        '',
        'The single-copy curves are optimal for passive snapshots under the even fermionic algebra. The two-rail trace distance equals the product of the outcome and pad trace distances. Independent copies encode the same secret with fresh masks and pad bits. At larger budgets, independent measurements give achievable success and additive and fidelity inequalities give upper bounds. The two-rail fidelity bound grants Bob the outcome for free, leaving pad discrimination. These upper bounds have sampled passive scope. Interventions are evaluated separately as achievable early guesses.',
        '',
        f'{len(good)} of {len(windows)} configurations in the window table meet the sampled thresholds using one frozen forced decoder. The following rows show the nominal full-right comparisons. Both late measurement policies and the first time-calibrated decoding window are retained in the CSV.',
        '',
        '| QET rail | Encoding | Preparations | Early bound at preparation | First sampled lock end | First fixed decoding window | Peak frozen success |',
        '|---|---|---:|---:|---:|---|---:|',
    ])
    subset=[w for w in windows if w['dynamics']=='SYK' and w['access'] in ('II','QET II + pad I') and w['copies'] in (1,1000)]
    for row in subset:
        lock='—' if row['T_lock'] is None else f"{row['T_lock']:.4g}"
        interval='—' if not row['feasible'] else f"{row['T_unlock']:.5g}–{row['T_end']:.5g}"
        lines.append(f"| {row['case']} | {row['encoding']} | {row['copies']} | {row['P_early_upper_0']:.6f} | {lock} | {interval} | {row['P_fixed_peak']:.6f} |")
    lines.extend([
        '',
        (f'The two-rail model with the energy meter in Bob’s access hides through {syk["T_lock"]:.6g} and reaches '
         f'{syk["late_minimum"]:.4%} or better on the sampled window {syk["T_unlock"]:.6g}–{syk["T_end"]:.6g} '
         f'with 1,000 preparations. At the last sampled time in the hidden prefix, the strongest tested early intervention '
         f'achieves {locked_attack:.4%}.' if syk['feasible'] and locked_attack is not None else
         'See the energy-support rows for the same-access check of early hiding and late recovery.'),
        ('With the same access and budget, the quadratic control hides through '
         f'{quad["T_lock"]:.6g} and decodes from {quad["T_unlock"]:.6g} through {quad["T_end"]:.6g}.' if quad['feasible'] else
         'The same-access quadratic control did not meet both numerical thresholds.'),
        '',
        'The quadratic controls evolve the same initial branch states at the same coupling per paired link and with identical readout access. Replacing quartic interactions changes the bandwidth and propagation. Decoupling is a negative control. The outcome correlations already present at preparation also remain present under local decoupled evolution on the full right. The simulation therefore measures information transport and pre-existing correlations separately from scrambling.',
        '',
        '## What the voluntary test actually verifies',
        '',
        f'At preparation the blind π/8 rotation in the 12-total model has mean work {next(x["work_mean"] for x in demo_vol if x["verifier"]=="blind_pi_over_8"):.6g} J. The repository QET reference has mean feedback work {baseline[0]["work_mean"]:.6g} J. For each announced bit, the energy tester uses the randomized likelihood rule on the measured spectrum, comparing genuine and opposite branch preparations under the same announced operation. The 12-total quartic energy distributions are disjoint at preparation even with zero rotation. A common accessible rotation preserves the conditional-state trace distance.',
        '',
        f'For the 12-total model at preparation, the largest tested single-copy binding violation was {attack["tested_binding_violation"]:.6g} using {attack["policy"].replace("_"," ")}. Each row starts with a fixed published mask and the same commitment-stage policy for both possible declarations. Abort counts as failure. Counterfactual forced support is evaluated on a separate branch without the voluntary energy measurement. It is therefore a diagnostic of the two alternative executions and does not represent their joint success probability.',
        f'At voluntary time {delayed["opening_Jt"]:.6g}, the policy {delayed["policy"].replace("_"," ")} achieves voluntary acceptance {delayed["voluntary_accept_0"]:.4%} for one secret and {delayed["voluntary_accept_1"]:.4%} for the other. That gives a same-strategy violation of {delayed["tested_binding_violation"]:.6g}. Binding at one clock does not establish binding throughout voluntary access.',
        '',
        'The two-rail design exposes an exact substitution attack when Bob checks only the genuine QET message. Alice can keep m unchanged and flip the declared pad. The two declarations then pass the same energy check and give opposite classical secrets. The forced decoder still reads the originally prepared pad. With 95% honest acceptance on both declarations, the QET-only test has a same-strategy violation of 0.90. A passive verification that also measures the pad rail can lower false acceptance by at most its trace distance at the same preparation budget. At preparation that distance is zero in this model. An external commitment or trusted authentication must bind the voluntary transcript to the actual stored value if voluntary acceptance is to authenticate the escrowed secret. [Mayers, Unconditionally Secure Quantum Bit Commitment Is Impossible](https://arxiv.org/abs/quant-ph/9605044)',
        '',
        '## Reproduction',
        '',
        'Run `python -m experiments.experiment_010_hybrid_escrow` from the repository root. The classical masks, fixed calibration choices and restrictions apply to the same bit in both paths. The experiment does not assume that coupling or wait time is a cryptographic resource bound.',
    ])
    (output/'experiment_010_report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')


def run(output,seed=7):
    started=perf_counter()
    checks={};data={key:[] for key in DATASETS}
    output.mkdir(parents=True,exist_ok=True)
    times=time_grid()
    vt=(0.,.1,.5,1.,4.)
    (pad,pad_encoding,pad_description),pad_reference=pad_model(seed)
    for n in (6,8,12):
        print(f'Outcome snapshot with {n} Majoranas per side',flush=True)
        data['parameters'].append(commute_snapshot(n,0.,.3,seed))
    p_models=dict((name,H) for name,H,_ in matched_hamiltonians(pad,'I'))
    storage={}
    modes=(('SYK','interacting_SYK'),('quadratic','quadratic_Majorana'),('decoupled','decoupled_SYK'))
    for kind,tag in modes:
        pad_trial=pad if kind=='SYK' else controlled_model(pad,p_models[tag])
        storage[kind]=pad_metrics(pad_trial,pad_encoding,times,checks)
    for setting,label,A in ((DEMO,'six_per_side_quartic',None),(DEMO,'six_per_side_balanced','b01'),
                            (REFERENCE,'eight_per_side_qet_reference',None)):
        print(f'Simulating {label}',flush=True)
        model,enc,P,B,theta,config=qet_model(setting,A,seed)
        data['parameters'].append({'case':label,**config})
        masses=np.sum(abs(model.basis)**2,axis=0)
        qet,verify=voluntary(label,model,enc,B,theta,vt,checks)
        data['voluntary_verification'].extend(qet)
        data['delayed_choice'].extend(delayed_choice(label,model,enc,P,B,verify,vt,(0.,1.,4.,23.5),checks))
        q_models=dict((name,H) for name,H,_ in matched_hamiltonians(model,'I'))
        for kind,tag in modes:
            trial=model if kind=='SYK' else controlled_model(model,q_models[tag])
            pad_signal,pad_pair=storage[kind]
            wave=trial.evolve(times)
            for name in ('I','II','energy_support'):
                signal,pair=mask_metrics(trial.regions[name],wave,model.config.ground,checks)
                if kind=='decoupled' and name=='II':
                    merge(checks,decoupled_full_right_invariance=np.max(abs(signal['D']-signal['D'][0])))
                record_signal(data,label,'direct_mask',name,kind,times,signal,pair,checks)
                record_signal(data,label,'two_rail','QET '+name+' + pad I',kind,times,signal,pair,checks,pad_signal,pad_pair)
        locks={row['T_lock'] for row in data['windows'] if row['case']==label and row['encoding']=='two_rail'
               and row['dynamics']=='SYK' and row['feasible']}
        data['early_access'].extend(early_attacks(label,model,enc,(pad,pad_encoding),sorted({.01,.1,.5,*locks}),checks,masses))
        data['paired_pad'].extend(pad_verifier_rows(label,storage['SYK'][0],times,sorted({*vt,*locks})))
    check_residuals(checks,TOL)
    for name,rows in data.items():
        dump(output,name,rows)
    meta={'revision':repository_commit(),'python':python_version(),'numpy':np.__version__,'scipy':scipy.__version__,
          'seed':seed,'unit_time':'Jt/hbar','copies':BUDGETS,
          'time_samples':times.tolist(),'voluntary_Jt':vt,'forced_attack_Jt':(0.,1.,4.,23.5),
          'thresholds':{'early_max':.51,'late_min':.95,'duration_min':MIN_WINDOW},
          'pad_reference':pad_reference,'pad_encoding':pad_description,
          'validation':checks,'matrix_tolerance':TOL,'row_counts':{k:len(v) for k,v in data.items()},
          'notes':'Energy comparisons use the actual shifted H_B and disjoint causal custody is not assumed by default.',
          'runtime_seconds':perf_counter()-started}
    # Writes an experiment-native scientific plot without requiring an interactive display.
    from experiments.plot_experiment_010 import plot
    meta['figure']=plot(output,data)
    report(output,meta,data)
    (output/'experiment_010_metadata.json').write_text(json.dumps(meta,indent=2,allow_nan=False,default=lambda v:v.item())+'\n',encoding='utf-8')
    return meta


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    parser.add_argument('--seed',type=int,default=7)
    args=parser.parse_args()
    result=run(args.output_dir,args.seed)
    print(f'Experiment 010 completed in {result["runtime_seconds"]:.1f} seconds.')


if __name__=='__main__':
    main()
