"""Experiment 014: admission feasibility in the protected-custody escrow."""

import argparse
import csv
from itertools import combinations, product
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_003_fermionic_access import norm_distance
from experiments.experiment_008_windows import independent_guess
from experiments.experiment_011_physics import PhysicalModel
from experiments.experiment_011_verification import majority
from experiments.experiment_012_operator_consistency import transcript_rows
from experiments.experiment_012_operators import Deposited, effect_error, hermitian, pullback, trace
from experiments.experiment_012_sdp import steering_binding
from experiments.experiment_013_keyed import Bank, check_density, distance, np_effect, product_distance, roots, spectral_pad
from experiments.experiment_013_preparation_key import calibrated, expect, force_window, frontier, holdout
from experiments.experiment_014_admission import (
    audit_count, authentic, certified_gate, classical_checks, compact_density, intersection, make_batch,
    marginals, p_miss, pass_map,
)


T=.575
ALPHA=.95
SEED=14014
SUITE='local_keys'
TABLES=('reproduction','heldout','admission','spectral','postselection','steering','sampling',
        'budget','hiding','active','hash','controls')


def replay(data,bank,prior):
    prior_results={'transcript_attacks':[]}
    transcript_rows(Deposited(prior,'D'),T,prior_results)
    old=next(x for x in prior_results['transcript_attacks'] if x['copies']==1000 and x['access']=='all_accessible')
    new={'frontier':[]}
    f=bank.force(SUITE)
    window=frontier(bank,SUITE,f,new)
    lower=next(x for x in new['frontier'] if x['copies']==1000 and x['alpha']==ALPHA)
    expected={'012_collective_consistency':(.883531287170025,old['consistency_epsilon_lower']),
              '013_local_consistency':(.8827313,lower['epsilon_lower']),
              '013_local_binding':(.8800083,lower['binding_lower']),
              '013_local_worst_key_release':(.950505825076836,window['worst_key_bit_time'])}
    for metric,(target,got) in expected.items():
        tol=1e-7 if metric in ('013_local_binding','013_local_consistency') else 1e-8
        if abs(target-got)>tol:
            raise RuntimeError(f'Reproduction failed for {metric}: {got}')
        data['reproduction'].append({'metric':metric,'archive':target,'reproduced':got,'abs_error':abs(target-got),'tol':tol})
    D,g=distance(*bank.hidden(SUITE,T),bank.checks)
    cases=calibrated(bank,SUITE,T)
    actual=min(expect(bank,SUITE,T,state,E['direct']) for state,E in cases.items())
    if .5+.5*product_distance(D,g,1000)>.51 or actual<.95-1e-8 or window['worst_key_bit_time']<.95:
        raise RuntimeError('Experiment 013 honest reference no longer meets its targets')
    print('Reproducing the 20 held-out disorders from Experiment 013',flush=True)
    held={'heldout':[]}
    holdout(bank,held)
    with (ROOT/'results'/'experiment_013_heldout.csv').open(encoding='utf-8',newline='') as stream:
        original={(int(r['seed']),r['suite'],r['region'],r['calibration']):r for r in csv.DictReader(stream)}
    comparison=('passive_upper_at_open','honest_count_min','worst_key_bit_time')
    for r in held['heldout']:
        key=tuple(r[k] for k in ('seed','suite','region','calibration'))
        delta=max(abs(float(original[key][column])-r[column]) for column in comparison)
        data['heldout'].append({**r,'replay_error':delta,'joint_honest_pass':r['passive_upper_at_open']<=.51 and
               r['honest_count_min']>=.95-1e-8 and r['worst_key_bit_time']>=.95})
        if delta>1e-7 or (r['seed']!=7 and data['heldout'][-1]['joint_honest_pass']):
            raise RuntimeError(f'Held-out replay disagrees for {key}')
    return f,cases,window


def relation_measurements(bank,data,checks,archive):
    """Optimize parity detection for the actual two-pad accessible algebra."""
    pad=bank.pad(SUITE,T)
    alg=bank.p.regions['I']
    mask=np.kron(alg.even_mask,alg.even_mask)
    F=bank.force('reference')[1]
    C=np.eye(len(F))-F
    equality=np.kron(F,F)+np.kron(C,C)
    for j,k in product(range(pad.shape[1]),repeat=2):
        states=tuple(sum(np.kron(pad[x,j],pad[x^z,k]) for x in (0,1))/2 for z in (0,1))
        D=float(norm_distance(states[0]-states[1]))
        for parity_claim in (0,1):
            h,x=states[parity_claim],states[parity_claim^1]
            E,dual=np_effect(h,x,.95,mask)
            l=trace(E,x)
            actual=trace(E,h)
            key=f'{bank.kind}_relation_{j}_{k}_{parity_claim}'
            # Same global complement only exchanges the two summands.
            complemented=sum(np.kron(pad[x^1,j],pad[x^1^parity_claim,k]) for x in (0,1))/2
            G=np.eye(len(equality))-equality if parity_claim else equality
            data['admission'].append({'candidate':'C','dynamics':bank.kind,'method':'accessible parity NP SDP',
                'key':key,'j':j,'k':k,'parity':parity_claim,'honest':actual,'inconsistent_parity_accept':l,
                'global_wrong_accept':trace(E,complemented),'raw_equality_honest':trace(G,h),
                'raw_equality_wrong_parity':trace(G,x),'distance':D,'rank':int(np.linalg.matrix_rank(h)),
                'full_support_stabilizer_pass':float(np.trace(x).real) if np.linalg.matrix_rank(h)==len(h) else None,
                'dual':dual,'duality_gap':max(0.,l-dual)})
            checks[f'{bank.kind}_parity_sdp']=max(checks.get(f'{bank.kind}_parity_sdp',0.),
                abs(l-dual),abs(actual-.95),effect_error(E),check_density(h,1.),check_density(x,1.),
                float(np.max(abs(h-complemented))))
            archive[f'{key}_A']=E
            archive[f'{key}_honest']=h
            archive[f'{key}_wrong_parity']=x
    # Force operator evolved backwards only to the audit frame. Orthogonally
    # project it onto Bob's region-I even algebra via the normalized trace.
    P=F
    U=roots(bank.p,bank.release[0]-T)
    full=pullback(alg,U,P)
    avail=alg.padded.embed(alg.restriction(full)/alg.padded.environment)
    frac=np.linalg.norm(full-avail)/max(np.linalg.norm(full),1e-14)
    data['controls'].append({'dynamics':bank.kind,'candidate':'C','method':'forced pad pullback at audit time',
        'outside_access_relative_Frobenius':float(frac),'pass':None,'wrong_audit_pass':None,'forced':None})


def fits(bank,force,cases,data):
    for mode in ('direct','joint_zero','joint_qet'):
        for state,items in cases.items():
            b,m,j=state
            E=items[mode]
            honest=expect(bank,SUITE,T,state,E)
            wrong=expect(bank,SUITE,T,(b^1,m,j),E)
            alternate=expect(bank,SUITE,T,state,cases[b^1,m^1,j][mode])
            data['admission'].append({'candidate':'A/B','dynamics':bank.kind,'method':mode,'j':j,'k':m,'parity':b,
                'honest':honest,'global_wrong_accept':wrong,'key_substitution_accept':alternate})
        rows=[r for r in data['admission'] if r['dynamics']==bank.kind and r['method']==mode]
        q=force_window(bank,SUITE,force)['worst_key_bit_time']
        data['controls'].append({'dynamics':bank.kind,'candidate':'B','method':mode,
            'pass':min(r['honest'] for r in rows),'wrong_audit_pass':min(r['global_wrong_accept'] for r in rows),'forced':q})


def full_witnesses(bank,force,cases,data,checks,archive,suite):
    """Exact one-copy operator maxima and simultaneous accept/wrong subspaces."""
    alg=bank.p.regions['I']
    U=roots(bank.p,T)
    Q,P=bank.pull_force(force)
    tag=f'{bank.kind}_{suite}'
    for label,matrix in (('Q',Q),('P',P),('U',U)):
        archive[f'{tag}_{label}']=matrix
    checks[f'{tag}_range']=max(effect_error(Q),effect_error(P),
        float(np.max(abs(U.conj().T@U-np.eye(len(U))))))
    strategies={}
    for d in (0,1):
        effect=cases[d,0,0]['direct'][1]
        E=pullback(alg,U,effect)
        value,p,q,v,w=spectral_pad(P,Q,E,d)
        a=float(np.vdot(v,Q@v).real)
        PB=P if d==0 else np.eye(len(P))-P
        F=a*PB+(1.-a)*(np.eye(len(P))-PB)
        common=intersection(E,F)
        key=f'{tag}_{d}'
        checks[f'{key}_spectral']=max(abs(p-q-value),float(np.linalg.norm((E-F)@w-value*w)),
            float(np.linalg.norm(Q@v-a*v)),abs(np.linalg.norm(w)-1.),abs(np.linalg.norm(v)-1.),
            float(np.linalg.norm((np.eye(len(E))-E)@common)),float(np.linalg.norm(F@common)))
        archive[f'{key}_E_compact']=effect
        archive[f'{key}_q_ket']=v
        archive[f'{key}_pad_ket']=w
        archive[f'{key}_intersection']=common[:,:2]
        data['spectral'].append({'key':key,'dynamics':bank.kind,'suite':suite,'public_mask':d,
            'full_space_dimension':len(P)*len(Q),'lambda_max':value,'accept':p,'forced_claim':q,
            'same_parity_intersection_dimension':common.shape[1],'qet_eigenvalue':a})
        strategies[d]=(p,q,E,F,common)
    return strategies


def postselection(bank,force,cases,strategies,data,checks,archive):
    """Exact small post-measurement states on a physical pad subspace."""
    pad=bank.pad_wave(SUITE,0.)
    V=np.linalg.qr(pad[:,[0,pad.shape[1]//2]])[0]
    a=np.array([1.,0.]); b=np.array([0.,1.])
    outer=lambda v:np.outer(v,v.conj())
    c=np.kron(a,a);d=np.kron(b,b)
    E=compact_density(V,strategies[0][2])
    F=compact_density(V,strategies[0][3])
    U=roots(bank.p,T)
    odd_claim=pullback(bank.p.regions['I'],U,cases[1,0,0]['direct'][1])
    other=pullback(bank.p.regions['I'],U,cases[1,1,0]['direct'][1])
    G,J=(compact_density(V,x) for x in (odd_claim,other))
    # Same quantum input for the two alternatives, including when the
    # relative phase can be selected by measuring an external reference.
    states={'product':outer(c),'correlated_mixture':(outer(c)+outer(d))/2,
            'entangled_plus':outer((c+d)/np.sqrt(2)),
            'entangled_minus':outer((c-d)/np.sqrt(2))}
    for s,rho in states.items():
        for site in (0,1):
            before=pass_map(rho,np.eye(2),(site,),2,2)
            after=pass_map(rho,E,(site,),2,2)
            reject=pass_map(rho,np.eye(2)-E,(site,),2,2)
            wt=float(np.trace(after).real)
            m=marginals(after,E,F)
            m['conditional_trace_change']=float(norm_distance(after/wt-before)) if wt else None
            m['joint_other_voluntary']=trace(J,after)
            m['joint_binding_lower']=max(0.,m['joint_voluntary']+m['joint_other_voluntary']-wt)
            data['postselection'].append({'dynamics':bank.kind,'type':s,'audit_site':site,'K':2,'a':1,**m})
            checks['instrument_normalization']=max(checks.get('instrument_normalization',0.),
                float(np.max(abs(after+reject-before))),check_density(after,wt),check_density(reject,1-wt))
            archive[f'state_{s}_{site}_admitted']=after
    # A reference measurement in the X basis on a purifying register
    # gives the plus/minus components, each with subnormalized weight half.
    qmean=sum(pass_map(states[k],E,(0,),2,2) for k in ('entangled_plus','entangled_minus'))/2
    checks['steering_reference_normalization']=float(np.max(abs(qmean-pass_map(states['correlated_mixture'],E,(0,),2,2))))
    X0=np.kron(E,E)
    X1=np.kron(E,G)
    X2=np.kron(E,J)
    values,cert=steering_binding(((X0,),(X1,X2)))
    # This SDP uses a fixed announced audit site, so any optimum can be
    # transferred to random-site protocols only with a separate argument.
    rho,sigma,Y=cert
    archive['steering_rho']=rho
    archive['steering_Y']=np.asarray(Y)
    for claim,blocks in enumerate(sigma):
        archive[f'steering_sigma_{claim}']=np.asarray(blocks)
    archive['steering_E0']=np.asarray((X0,))
    archive['steering_E1']=np.asarray((X1,X2))
    # steering_binding returns clipped max(p0+p1-1,0); include actual sums
    # because the postselected scores need not approach one.
    data['steering'].append({'dynamics':bank.kind,'scope':'fixed public audited site; physical 2x2 pad span, no postselection',
        'p0_joint':values['p0'],'p1_joint':values['p1'],'lower':values['lower'],'upper':values['upper'],
        'gap':values['gap'],'status':values['status']})
    checks['steering_sdp_state']=max(values['sigma_sum_residual'],values['sigma_psd_residual'])
    # Candidate C genuinely measures a two-pad relation on audited sites.
    # Compress the embedded readout by its adjoint map on each pair of
    # physical basis kets. The unmeasured site is never acted on.
    from experiments.experiment_008_states import restrict_cross
    par=archive[f'{bank.kind}_relation_0_0_0_A']
    alg=bank.p.regions['I']
    waves=U@V
    local={(j,k):restrict_cross(alg,waves[:,j:j+1],waves[:,k:k+1]) for j,k in product((0,1),repeat=2)}
    ij=list(product((0,1),repeat=2))
    C=hermitian(np.array([[np.trace(par@np.kron(local[r,k],local[s,l]))
                           for r,s in ij] for k,l in ij]))
    checks['pair_pullback_range']=effect_error(C)
    archive['parity_span_effect']=C
    u,v=np.kron(c,a),np.kron(d,b)
    mixtures={'parity_product':outer(u),'parity_cat':outer((u+v)/np.sqrt(2)),
              'parity_mixture':(outer(u)+outer(v))/2}
    for name,rho in mixtures.items():
        S=(0,1)
        yes=pass_map(rho,C,S,2,3)
        no=pass_map(rho,np.eye(4)-C,S,2,3)
        before=pass_map(rho,np.eye(4),S,2,3)
        row=marginals(yes,E,F)
        w=row['admit']
        data['postselection'].append({'dynamics':bank.kind,'type':name,'K':3,'a':2,
            'conditional_trace_change':float(norm_distance(yes/w-before)) if w else None,**row})
        checks['pair_instrument_normalization']=max(checks.get('pair_instrument_normalization',0.),
            check_density(yes,w),check_density(no,1-w),float(np.max(abs(yes+no-before))))
        archive[f'{name}_admitted']=yes


def hash_control(data):
    masks=(0,1,0,1)
    for flipped in (False,True):
        batch=make_batch(0,masks,flipped)
        session,opening,shares,hidden=batch
        for S in combinations(range(4),2):
            row=classical_checks(batch,S)
            data['hash'].append({'K':4,'audit':','.join(map(str,S)),'global_commitment':opening.digest.hex(),
                'committed_shares_opposite':flipped,'physical_global_opposite':True,**row,
                'opposite_global_digest_valid':authentic(opening,session,0,0,1),
                'role_swap_valid':authentic(shares[0],session,2,0),'salt_used_by_force':False})


def sampling(data,checks):
    rng=np.random.default_rng(SEED)
    for K in (4,8,16,32):
        for a in range(1,K):
            r=K-a
            for label,d in (('single',1),('quarter',K//4),('wrong_majority',r//2+1)):
                exact=p_miss(K,d,a)
                N=24000
                hits=rng.hypergeometric(d,K-d,a,size=N)
                empirical=float(np.mean(hits==0))
                if K<=8:
                    sets=list(combinations(range(K),a))
                    enum=sum(not any(i<d for i in S) for S in sets)/len(sets)
                    checks['finite_sampling']=max(checks.get('finite_sampling',0.),abs(enum-exact))
                else:
                    enum=None
                data['sampling'].append({'K':K,'audit':a,'retained':r,'case':label,'inconsistent':d,
                    'exact_miss':exact,'enumerated':enum,'monte_carlo':empirical,'trials':N,
                    'exponential_upper':float((1.-d/K)**a)})


def budget_and_hiding(bank,force,cases,window,reference,data):
    F=bank.force_prob(SUITE,bank.release[0],force)
    w=np.array([np.trace(Q).real for Q in bank.q_parts(0.)])
    pq=float(np.einsum('bmj,m->bj',F,w).mean())
    ref_v=min(expect(bank,SUITE,T,(b^1,m,j),items['direct'])
              for (b,m,j),items in cases.items())
    p_worst=window['worst_one_copy']
    conditional=[distance(x,y,bank.checks) for x,y in zip(*bank.pad(SUITE,T))]
    D_key,g_key=np.mean(conditional,axis=0)
    guaranteed_fixed=min(fixed_swap_vote(bank,force,float(t)) for t in np.linspace(*bank.release,23))
    for regime,allocations in (
            ('equal total small',[(8,a) for a in (0,2,4,6)]),
            ('equal retained small',[(4+a,a) for a in (0,2,4,6,8)]),
            ('equal total reference',[(1000,a) for a in (0,20,100,250,500)]),
            ('equal retained reference',[(1000+a,a) for a in (0,20,100,250,500)])):
        for K,a in allocations:
            R=K-a
            for candidate in 'ABCD':
                n=a//2 if candidate=='C' else a
                h=1. if candidate=='D' or a==0 else ALPHA
                first=float(majority(pq,R))
                q_release=float(majority(p_worst,R))
                if candidate=='D':
                    mass=0.
                    voluntary=0.
                    forced=0.
                    e=0.
                    b=0.
                else:
                    mass=(h if candidate=='C' else audit_count(n,ref_v))
                    voluntary=audit_count(R,ref_v)*mass
                    forced=mass*first
                    e=max(0.,voluntary+forced-mass)
                    b=max(0.,voluntary+ALPHA*mass-mass)
                # All K states carry the claimed labels on both hypotheses.
                # Contractivity covers the joint pass-and-voluntary event.
                universal=max(0.,h*ALPHA-product_distance(D_key,g_key,K)-(1.-first))
                data['budget'].append({'candidate':candidate,'regime':regime,'K':K,'audit':a,'retained':R,
                    'rails':2*K,'audit_fraction':a/K,'honest_admit':h,'honest_voluntary_conditional':ALPHA,
                    'honest_joint_voluntary':h*ALPHA,'honest_forced_window_min':q_release,
                    'global_flip_audit_lower':mass,'global_flip_joint_voluntary_lower':voluntary,
                    'global_flip_joint_forced_opposite_lower':forced,'consistency_lower_unconditional':e,
                    'consistency_lower_conditional':e/mass if mass else None,'physical_binding_lower_joint':b,
                    'certified_source_consistency_upper':max(0.,ALPHA-q_release) if candidate=='D' else None,
                    'certified_fixed_transcript_forced_lower':float(majority(guaranteed_fixed,R)) if candidate=='D' else None,
                    'all_snapshot_verifiers_gap_lower':universal if candidate!='D' else None,
                    'modeled_hash_binding_upper':0.})
    # Complete honest transcript is factored analytically with frozen public
    # challenge. After masks are opened only retained physical systems depend
    # on the global bit in B/C. The ideal D device certifies this same source.
    for candidate in 'ABCD':
        for K,a in ((8,2),(1000,100),(1100,100)):
            R=K-a
            for timing in (0.,.1,.25,.4,T):
                D,gap=distance(*bank.hidden(SUITE,timing),bank.checks)
                def bound(n):
                    return .5+.5*product_distance(D,gap,n)
                def achievable(n):
                    return float(independent_guess(.5+.5*D,.5-.5*D,n))
                stages=('hash','deposit','selection','messages','pass','through_lock')
                for stage in stages:
                    if (stage in ('hash','deposit','selection') and timing!=0.) or (stage in ('messages','pass') and timing!=T):
                        continue
                    post=(stage in ('messages','pass')) or (stage=='through_lock' and timing==T)
                    if candidate=='A' and post:
                        lo=hi=1.
                    elif post:
                        lo,hi=achievable(R),bound(R)
                    elif (candidate=='A' and stage!='hash'):
                        lo,hi=achievable(K),bound(K)
                    else:
                        lo=hi=.5
                    data['hiding'].append({'candidate':candidate,'K':K,'audit':a,'retained':R,'clock':timing,'stage':stage,
                        'lower':lo,'upper':hi,'conditioning':'honest randomized protocol; computational hash hybrid'})
            D,_=distance(*bank.active_pulse(SUITE,T),bank.checks)
            p=float(independent_guess(.5+.5*D,.5-.5*D,R))
            data['active'].append({'candidate':candidate,'K':K,'retained':R,'clock':T,
                'strategy':'disclosed audit bit' if candidate=='A' else 'fixed pad bilinear pulse then Helstrom on retained',
                'achievable':1. if candidate=='A' else p})
    # Product eigenvectors are an explicit, subset-independent attack.
    for suite,results in reference.items():
        p=min(v[0] for v in results.values())
        q=max(v[1] for v in results.values())
        for a in (1,2,4,6):
            a_prob=audit_count(a,p)
            R=8-a
            early=audit_count(R,p)
            late=float(majority(q,R))
            data['postselection'].append({'dynamics':'SYK','type':f'whole-batch spectral witness, {suite}',
                'K':8,'a':a,'admit':a_prob,'joint_voluntary':a_prob*early,'joint_forced_claim':a_prob*late,
                'joint_forced_opposite':a_prob*(1.-late),'unconditional_gap':max(0.,a_prob*(early-late)),
                'conditional_voluntary':early,'conditional_forced_claim':late,'conditional_gap':max(0.,early-late)})
    # Certified source is a private provenance restriction, not an SAT test
    # on an arbitrary density. These numbers are averages in that source.
    model_state=np.diag([pq,1.-pq])
    for good in (True,False):
        retained=certified_gate(good,0,0,model_state)
        row=marginals(retained,.95*np.eye(2),np.diag([1.,0.]))
        data['postselection'].append({'dynamics':'SYK','type':'trusted provenance valid' if good else 'trusted provenance invalid',
            'K':2,'a':1,**row})


def fixed_swap_vote(bank,force,t):
    """Worst fixed mask/bit, with source privately drawing the honest keys."""
    Q,P=force
    q=[trace(Q,x) for x in bank.q_parts(t)]
    w=[np.trace(x).real for x in bank.q_parts(t)]
    pad=bank.pad(SUITE,t).mean(axis=1)
    p=[trace(P,x) for x in pad]
    z=[]
    for b in (0,1):
        zero=sum(q[m]*p[b^m]+(w[m]-q[m])*(1.-p[b^m]) for m in (0,1))
        z.append(zero if b==0 else 1.-zero)
    return min(z)


def run(output):
    output.mkdir(parents=True,exist_ok=True)
    started=perf_counter()
    data={k:[] for k in TABLES}
    checks={}
    archive={}
    prior=PhysicalModel('SYK',{})
    bank=Bank('SYK',physical=prior)
    force,cases,window=replay(data,bank,prior)
    reference={}
    print('Fitting physical relation tests and constructing whole-batch witnesses',flush=True)
    for kind in ('SYK','quadratic','decoupled'):
        current=bank if kind=='SYK' else Bank(kind)
        F=force if kind=='SYK' else current.force(SUITE)
        E=cases if kind=='SYK' else calibrated(current,SUITE,T)
        relation_measurements(current,data,checks,archive)
        fits(current,F,E,data)
        spectra=full_witnesses(current,F,E,data,checks,archive,SUITE)
        if kind=='SYK':
            reference[SUITE]=spectra
            reference['reference']=full_witnesses(current,current.force('reference'),
                calibrated(current,'reference',T),data,checks,archive,'reference')
            postselection(current,F,E,spectra,data,checks,archive)
        win=force_window(current,SUITE,F)
        data['controls'].append({'dynamics':kind,'candidate':'D','method':'ideal certified source',
            'pass':1.,'wrong_audit_pass':0.,'forced':win['worst_key_bit_time']})
    # Exact product/GHZ witness on the projective archival decoder.
    if all(r[-1].shape[1]>=2 for r in reference['reference'].values()):
        data['postselection'].append({'dynamics':'SYK','type':'full-deposit GHZ, every subset',
            'K':4,'a':2,'admit':1.,'joint_voluntary':1.,'joint_forced_claim':0.,
            'joint_forced_opposite':1.,'unconditional_gap':1.,'conditional_voluntary':1.,
            'conditional_forced_claim':0.,'conditional_gap':1.})
    sampling(data,checks)
    hash_control(data)
    budget_and_hiding(bank,force,cases,window,reference,data)
    check_residuals(checks,1e-7)
    for name,rows in data.items():
        fields=tuple(dict.fromkeys(k for row in rows for k in row))
        write_csv(output/f'experiment_014_{name}.csv',fields,rows)
    np.savez_compressed(output/'experiment_014_certificates.npz',**archive)
    meta={'revision':repository_commit(),'seed':SEED,'physical_seed':7,'open_and_audit_time':T,'clock_unit':'Jt/hbar',
          'rows':{k:len(v) for k,v in data.items()},'rail_preparations_per_composite':2,'tolerance':1e-7,
          'validation':checks,'no_untrusted_feasible':True,
          'large_budget_scope':'honest resource curves and analytic explicit product attack bounds only',
          'audit_order':'Choose one uniform subset after custody. Pair selected indices in sorted order for C.',
          'runtime_seconds':perf_counter()-started}
    from experiments.plot_experiment_014 import plots
    from experiments.experiment_014_report import write_report
    meta['figures']=plots(output,data)
    (output/'experiment_014_metadata.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    write_report(output,data,meta)
    print(f'Experiment 014 completed ({perf_counter()-started:.1f} s)',flush=True)
    return meta


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    run(parser.parse_args().output_dir)


if __name__=='__main__':
    main()
