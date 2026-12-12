"""Experiment 013: direct early verification with a revealed preparation key."""

import argparse
import csv
import json
from itertools import product
from pathlib import Path
from time import perf_counter

import numpy as np

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, write_csv
from experiments.experiment_004_dynamics import merge
from experiments.experiment_007_protocol import count_rule
from experiments.experiment_008_windows import independent_guess
from experiments.experiment_010_hybrid_escrow import early_attacks
from experiments.experiment_011_physics import PhysicalModel
from experiments.experiment_011_verification import majority
from experiments.experiment_012_operators import adjoint, effect_error, extreme, parity, pullback, trace
from experiments.experiment_012_sdp import steering_binding
from experiments.experiment_013_audit import audit
from experiments.experiment_013_keyed import (
    ALPHA, N, SUITES, Bank, commit, distance, normalize, np_effect, pad_effects, product_distance,
    qet_gate, roots, spectral_pad, verify, vote_table,
)


HOLDOUT=tuple(range(1301,1321))
OPEN=.575
ALPHAS=(.25,.5,.75,.9,.95,.99)
VOLUNTARY=(0.,.1,.25,.4,.575,1.,2.,4.)
TABLES=('curves','verifiers','spectra','attacks','frontier','collective','heldout','hash','active','operating')
METHODS=('direct','expected','occupation','joint_zero','joint_qet')


def dump(output,name,rows):
    keys=tuple(dict.fromkeys(k for r in rows for k in r))
    write_csv(output/f'experiment_013_{name}.csv',keys,rows)


def force_window(bank,suite,effects,region='I'):
    clocks=np.linspace(*bank.release,23)
    branch=np.array([bank.force_prob(suite,float(t),effects,region) for t in clocks])
    w=np.array([np.trace(x).real for x in bank.q_parts(0.)])
    # j can be fixed while the intrinsically random QET outcome is averaged.
    by_j=np.einsum('tbmj,m->tbj',branch,w)
    avg=by_j.mean(axis=-1)
    t,b,m,j=np.unravel_index(branch.argmin(),branch.shape)
    return {'worst_key_bit_time':float(majority(branch.min(),N)),
            'worst_j_bit_time':float(majority(by_j.min(),N)),
            'worst_bit_time_iid_keys':float(majority(avg.min(),N)),
            'worst_one_copy':float(branch.min()),'worst_clock':float(clocks[t]),
            'worst_physical_bit':int(b),'worst_outcome_key':int(m),'worst_unitary_key':int(j)}


def curves(bank,suite,effects,data):
    times=np.unique(np.r_[np.linspace(0.,OPEN,30),np.linspace(.6,6,55),np.linspace(*bank.release,23),bank.release[0],bank.release[1]])
    for t in times:
        rho=bank.hidden(suite,float(t))
        D,gap=distance(*rho,bank.checks)
        branch=bank.force_prob(suite,float(t),effects)
        w=[np.trace(x).real for x in bank.q_parts(0.)]
        by_j=np.einsum('bmj,m->bj',branch,w)
        for n in (1,2,N):
            data['curves'].append({'dynamics':bank.kind,'suite':suite,'clock':t,'copies':n,
                'passive_optimal_one_copy':.5+.5*D,
                'passive_guess_upper':.5+.5*product_distance(D,gap,n),
                'passive_product_measurement_lower':float(independent_guess(.5+.5*D,.5-.5*D,n)),
                'forced_worst_full_key':float(majority(branch.min(),n)),
                'forced_worst_j':float(majority(by_j.min(),n)),
                'forced_iid_keys':float(majority(by_j.mean(axis=-1).min(),n))})


def calibrated(bank,suite,t):
    pad=bank.pad(suite,t)
    alg=bank.p.regions['I']
    gates={(m,mode):qet_gate(bank,t,m,angle,np.sqrt(ALPHA)) for m in (0,1)
           for mode,angle in (('joint_zero',0.),('joint_qet',bank.theta))}
    identity=np.eye(bank.qalg.dimension)
    cases={}
    for b,m,j in product((0,1),(0,1),range(pad.shape[1])):
        a=b^m
        h,x=pad[a,j],pad[a^1,j]
        effects,dual=pad_effects(h,x,alg)
        # For fixed m the QET factor is common to both bit hypotheses. A pad
        # effect tensored with identity attains the full joint NP optimum.
        joined=np_effect(h,x,np.sqrt(ALPHA),alg.even_mask)[0]
        cases[b,m,j]={**{k:(identity,E) for k,E in effects.items()},
                      **{k:(gates[m,k],joined) for k in ('joint_zero','joint_qet')},'np_dual':dual}
    return cases


def expect(bank,suite,t,state,effect):
    b,m,j=state
    Q,P=effect
    return trace(Q,normalize(bank.q_parts(t)[m]))*trace(P,bank.pad(suite,t)[b^m,j])


def verification(bank,suite,t,cases,data):
    keys=list(cases)
    for state,items in cases.items():
        b,m,j=state
        for method in METHODS:
            E=items[method]
            scores={q:expect(bank,suite,t,state,cases[q][method]) for q in keys}
            correct=scores[state]
            opposite=expect(bank,suite,t,(b^1,m,j),E)
            substitute=max((q for q in keys if q[0]!=b),key=lambda q:scores[q])
            wrong_key=max((scores[q] for q in keys if q[0]==b and q!=state),default=0.)
            row={'dynamics':bank.kind,'suite':suite,'clock':t,'method':method,'physical_bit':b,'outcome_key':m,
                 'unitary_key':j,'honest':correct,'opposite_same_key':opposite,
                 'opposite_claim_same_key':scores[b^1,m,j],'wrong_key_same_bit':wrong_key,
                 'flipped_outcome_and_bit':scores[b^1,m^1,j],'best_opposite':scores[substitute],
                 'best_opposite_m':substitute[1],'best_opposite_j':substitute[2],
                 'np_dual':items['np_dual'] if method=='direct' else None,
                 'np_gap':opposite-items['np_dual'] if method=='direct' else None}
            data['verifiers'].append(row)
            merge(bank.checks,effect_range=max(effect_error(A) for A in E),
                  honest_deficit=max(0.,ALPHA-correct),
                  np_duality=abs(opposite-items['np_dual']) if method=='direct' else 0.)


def exact_attacks(bank,suite,t,cases,force,data,archive):
    Q,P=bank.pull_force(force)
    pa=bank.p.regions['I']
    U=roots(bank.p,t)
    prefix=f'{bank.kind}_{suite}'
    archive[f'{prefix}_Q']=Q
    archive[f'{prefix}_P']=P
    archive[f'{bank.kind}_open_pad_U']=U
    merge(bank.checks,force_range=max(effect_error(X) for X in (Q,P,np.eye(len(Q))-Q,np.eye(len(P))-P)),
          unitary=float(np.max(abs(adjoint(U)@U-np.eye(len(U))))))
    if suite=='reference':
        merge(bank.checks,force_projector=max(float(np.max(abs(X@X-X))) for X in (Q,P)))
    rows=[]
    rule=count_rule(ALPHA,N,.05)
    for (b,m,j),methods in cases.items():
        for method in ('direct','occupation'):
            E=pullback(pa,U,methods[method][1])
            lam,p,q,qket,pket=spectral_pad(P,Q,E,b)
            key=f'{prefix}_{method}_{b}_{m}_{j}'
            merge(bank.checks,eigen_witness=abs(lam-(p-q)))
            orig=bank.pad_wave(suite,0.).reshape(len(U),2,-1)[:,b^m,j]
            merge(bank.checks,pullback_born=abs(np.vdot(orig,E@orig).real-expect(bank,suite,t,(b,m,j),methods[method])))
            archive[f'{key}_compact_E']=methods[method][1]
            archive[f'{key}_wq']=qket
            archive[f'{key}_wp']=pket
            row={'key':key,'dynamics':bank.kind,'suite':suite,'clock':t,'method':method,'claim':b,'m':m,'j':j,
                 'copies':1,'full_dimension':len(P)*len(Q),'lambda_max':lam,'epsilon':max(0.,lam),'p':p,'q':q,
                 'witness_mode':'product eigenstate of the full deposited operator, d=0'}
            data['spectra'].append(row)
            rows.append(row)
            for n in (2,N):
                pv=(p if n==2 else vote_table(rule,p))
                qv=float(majority(q,n))
                data['attacks'].append({'dynamics':bank.kind,'suite':suite,'clock':t,'method':method,
                    'strategy':'repeated spectral eigenstate','copies':n,'claim':b,'m':m,'j':j,
                    'p':pv,'q':qv,'epsilon_lower':max(0.,pv-qv),'binding_lower':None})
    for method in METHODS:
        worst=take(data['verifiers'],dynamics=bank.kind,suite=suite,clock=t,method=method)
        for row in worst:
            b,m,j=(row[k] for k in ('physical_bit','outcome_key','unitary_key'))
            h=row['honest']
            x=row['best_opposite']
            q=force_onto(bank,suite,force,bank.release[0],b,m,j)
            for n in (1,2,N):
                hv,xv=(vote_table(rule,h),vote_table(rule,x)) if n==N else (h,x)
                qv=float(majority(q,n))
                data['attacks'].append({'dynamics':bank.kind,'suite':suite,'clock':t,'method':method,
                    'strategy':'key search from honest deposit','copies':n,'claim':1-b,'m':m,'j':j,
                    'p':xv,'q':1-qv,'epsilon_lower':max(0.,xv+qv-1),'binding_lower':max(0.,hv+xv-1)})
    return rows


def force_onto(bank,suite,force,t_release,b,m,j):
    Q,P=force
    q=trace(Q,normalize(bank.q_parts(t_release)[m]))
    p=trace(P,bank.pad(suite,t_release)[b^m,j])
    z=q*p+(1-q)*(1-p)
    return z if b==0 else 1-z


def cq_open(bank,suite,t):
    rho=bank.pad(suite,t)
    permutations=(tuple(range(rho.shape[1])),)
    if suite=='masked_keys':
        permutations+=((1,0),)
    possibilities=[]
    for mapping in permutations:
        g=[distance(rho[0,j],rho[1,k],bank.checks) for j,k in enumerate(mapping)]
        possibilities.append((tuple(np.mean(g,axis=0)),mapping))
    # Each mapping preserves the uniform key distribution and keeps the genuine
    # QET outcome. Optimize the bound over this explicit finite attack family.
    return possibilities


def frontier(bank,suite,force,data):
    permutations=cq_open(bank,suite,OPEN)
    reference=force_window(bank,suite,force)
    F=bank.force_prob(suite,bank.release[0],force)
    w=np.array([np.trace(q).real for q in bank.q_parts(0.)])
    good1=float(np.einsum('bmj,m->bj',F,w).mean())
    # The worst endpoint of the window is valid but weaker. Use the actual
    # fixed force clock for the collective cq certificate.
    goodN=float(majority(good1,N))
    for n,kappa in ((1,good1),(N,goodN)):
        upper_D,mapping=min((product_distance(*g,n),mapping) for g,mapping in permutations)
        for alpha in ALPHAS:
            elo=max(0.,alpha-upper_D-(1-kappa))
            data['frontier'].append({'dynamics':bank.kind,'suite':suite,'clock':OPEN,'copies':n,'alpha':alpha,
                'cq_D_upper':upper_D,'force_correct':kappa,'epsilon_lower':elo,'epsilon_upper':alpha,
                'optimality_gap':alpha-elo,'binding_lower':max(0.,2*alpha-upper_D-1),
                'key_permutation':str(mapping),
                'method':'arbitrary collective effect, independent honest distribution with public swaps'})
    return reference


def take(rows,**filters):
    return [r for r in rows if all(r[k]==v for k,v in filters.items())]


def steering_and_collective(bank,suite,force,cases,spectra,data,archive):
    # All messages are included in the one-copy program. The state and dual
    # live on the accessible pad algebra, which has a physical extension.
    compact=tuple(tuple(v['direct'][1] for k,v in cases.items() if k[0]==b) for b in (0,1))
    st,(rho,sigmas,Y)=steering_binding(compact)
    key=f'{bank.kind}_{suite}_steering'
    archive[f'{key}_rho']=rho
    archive[f'{key}_sigmas']=np.asarray(sigmas)
    archive[f'{key}_dual']=np.asarray(Y)
    data['collective'].append({'dynamics':bank.kind,'suite':suite,'copies':1,'case':'all keys, steering SDP',
        'key':key,'binding_lower':st['lower'],'binding_upper':st['upper'],'primal_dual_gap':st['gap'],
        'status':st['status'],'abort_decomposition_residual':st['sigma_sum_residual']})
    local=max(r['epsilon'] for r in spectra if r['method']=='direct')
    # At 95% calibrated one-copy acceptance, the prescribed two-copy count
    # is exactly the mean. The spectral optimum and binding SDP compose.
    data['collective'].append({'dynamics':bank.kind,'suite':suite,'copies':2,'case':'actual product count, arbitrary inputs',
        'epsilon_lower':local,'epsilon_upper':local,'binding_lower':st['lower'],'binding_upper':st['upper']})
    pad=bank.pad(suite,OPEN)
    pa=bank.p.regions['I']
    mask=np.kron(pa.even_mask,pa.even_mask)
    for b in (0,1):
        # Two named key strings cover identical and nonidentical preparation keys.
        for j,k in ((0,0),(0,pad.shape[1]-1)):
            h=np.kron(pad[b,j],pad[b^1,k])
            x=np.kron(pad[b^1,j],pad[b,k])
            E,dual=np_effect(h,x,ALPHA,mask)
            acceptance=trace(E,x)
            product_E=(np.kron(cases[b,0,j]['direct'][1],np.eye(pa.dimension))+
                       np.kron(np.eye(pa.dimension),cases[b,1,k]['direct'][1]))/2
            q=(force_onto(bank,suite,force,bank.release[0],b^1,0,j)+
               force_onto(bank,suite,force,bank.release[0],b^1,1,k))/2
            row={'dynamics':bank.kind,'suite':suite,'copies':2,'case':'joint pairwise POVM, selected strings',
                 'claim':b,'first_j':j,'second_j':k,'honest_accept':trace(E,h),'pairwise_false':acceptance,
                 'product_false':trace(product_E,x),'np_primal_dual_gap':acceptance-dual,
                 'epsilon_lower':max(0.,acceptance+q-1),'epsilon_upper':extreme(E)[0]}
            data['collective'].append(row)
    entangled(bank,suite,force,cases,data,archive)


def entangled(bank,suite,force,cases,data,archive):
    """Explicit correlated deposit with a coherent two-pad component."""
    Q,P=force
    # Choose one occupied parity sector of the actual pad kets. Orthogonalize
    # within it so the two-term superposition has exact unit norm.
    waves=bank.pad_wave(suite,0.)
    a=waves[:,0]
    v=waves[:,waves.shape[1]//2]
    v=v-a*np.vdot(a,v)
    if np.linalg.norm(v)<1e-8:
        return
    v/=np.linalg.norm(v)
    pa=bank.p.regions['I']
    U=roots(bank.p,OPEN)
    from experiments.experiment_008_states import restrict_cross
    terms=[restrict_cross(pa,U@x[:,None],U@y[:,None]) for x,y in product((a,v),repeat=2)]
    rho=sum(np.kron(x,x) for x in terms)/2
    force_P=pullback(pa,roots(bank.p,bank.release[0]),P)
    q=trace(Q,normalize(bank.q_parts(bank.release[0])[0]))
    z=(np.vdot(a,force_P@a).real+np.vdot(v,force_P@v).real)/2
    q0=q*z+(1.-q)*(1.-z)
    acts=tuple(np.kron(cases[b,0,0]['direct'][1],np.eye(pa.dimension))/2+
               np.kron(np.eye(pa.dimension),cases[b,0,0]['direct'][1])/2 for b in (0,1))
    p0,p1=(trace(x,rho) for x in acts)
    key=f'{bank.kind}_{suite}_entangled'
    archive[f'{key}_pad_a']=a
    archive[f'{key}_pad_v']=v
    data['collective'].append({'key':key,'dynamics':bank.kind,'suite':suite,'copies':2,'case':'entangled pad witness',
        'p0':p0,'p1':p1,'q0':q0,'q1':1-q0,'binding_lower':max(0.,p0+p1-1),
        'epsilon_lower':max(0.,p0-q0,p1-(1-q0))})
    merge(bank.checks,entangled_norm=abs(np.trace(rho)-1),
          entangled_psd=max(0.,float(-np.linalg.eigvalsh(rho)[0])))


def physical_hash(bank,force,cases,data):
    rule=count_rule(ALPHA,N,.05)
    # Publish an honestly formed digest for bit zero. The actual physical
    # input is bit one with a selected allowed preparation key.
    for m,swaps in product((0,1),('fixed_zero','public_iid')):
        d=(0,) if swaps=='fixed_zero' else (0,1)
        p=float(np.mean([expect(bank,'reference',OPEN,(1^x,m,0),cases[x,m,0]['direct']) for x in d]))
        q=(force_onto(bank,'reference',force,bank.release[0],1,m,0) if swaps=='fixed_zero' else
           bank.force_prob('reference',bank.release[0],force)[1,m,0])
        for n in (1,N):
            keys=[m]*n
            digest,salt=commit(0,keys)
            valid=verify(digest,0,keys,salt)
            pv=vote_table(rule,p) if n==N else p
            qv=float(majority(q,n))
            data['hash'].append({'copies':n,'outcome_key':m,'declared_bit':0,'physical_bit':1,
                'public_swaps':swaps,'digest':digest.hex(),'valid_opening':valid,'opposite_bit_hash_valid':verify(digest,1,keys,salt),
                'forced_gets_salt':False,'p_voluntary':pv if valid else 0.,'q_opposite':qv,'epsilon_lower':max(0.,pv+qv-1)})


def holdout(reference,data):
    calibrated_reference={}
    for suite in SUITES[:2]:
        for region in ('I','II'):
            calibrated_reference[suite,region]=(reference.force(suite,region),opening_effects(reference,suite,region))
    for seed in (7,*HOLDOUT):
        bank=reference if seed==7 else Bank('SYK',seed)
        for suite in SUITES[:2]:
            for region in ('I','II'):
                D,gap=distance(*bank.hidden(suite,OPEN,region),bank.checks)
                H=.5+.5*product_distance(D,gap,N)
                for mode in ('frozen','recalibrated'):
                    F,E=(calibrated_reference[suite,region] if mode=='frozen' else
                         (bank.force(suite,region),opening_effects(bank,suite,region)))
                    vals=[trace(effect,bank.pad(suite,OPEN,region)[b,j]) for (b,j),effect in E.items()]
                    result=force_window(bank,suite,F,region)
                    data['heldout'].append({'seed':seed,'suite':suite,'region':region,'calibration':mode,
                        'passive_upper_at_open':H,'honest_min':min(vals),'honest_mean':float(np.mean(vals)),
                        'honest_count_min':vote_table(count_rule(ALPHA,N,.05),min(vals)),**result})


def opening_effects(bank,suite,region):
    p=bank.pad(suite,OPEN,region)
    mask=bank.p.regions[region].even_mask
    return {(b,j):np_effect(p[b,j],p[b^1,j],ALPHA,mask)[0] for b,j in product((0,1),range(p.shape[1]))}


def active_access(bank,suite,data):
    for t in (0.,OPEN):
        for region in ('I','II'):
            D,gap=distance(*bank.hidden(suite,t,region),bank.checks)
            data['active'].append({'suite':suite,'dynamics':bank.kind,'clock':t,'access':region,'copies':N,
                'method':'passive accessible algebra','lower':float(independent_guess(.5+.5*D,.5-.5*D,N)),
                'upper':.5+.5*product_distance(D,gap,N)})
        G=bank.global_guess(suite,t)
        data['active'].append({'suite':suite,'dynamics':bank.kind,'clock':t,'access':'full deposit','copies':1,
            'method':'global Helstrom','lower':G,'upper':G})
    D,_=distance(*bank.active_pulse(suite,OPEN),bank.checks)
    data['active'].append({'suite':suite,'dynamics':bank.kind,'clock':OPEN,'access':'I','copies':N,
        'method':'one parity-preserving bilinear pulse, then Helstrom',
        'lower':float(independent_guess(.5+.5*D,.5-.5*D,N)),'upper':None})


def run(output):
    output.mkdir(parents=True,exist_ok=True)
    started=perf_counter()
    data={name:[] for name in TABLES}
    archive={}
    validations={}
    prior=PhysicalModel('SYK',{})
    phase=audit(prior,output)
    reference=Bank('SYK',physical=prior)
    for kind in ('SYK','quadratic','decoupled'):
        print(f'{kind}: fixed release, key-dependent verification and full-space witnesses',flush=True)
        bank=reference if kind=='SYK' else Bank(kind)
        for suite in SUITES:
            print(f'  {suite}',flush=True)
            # Minimum change uses the historical key-blind reference decoder.
            force=bank.force(suite)
            curves(bank,suite,force,data)
            for t in VOLUNTARY:
                cases=calibrated(bank,suite,t)
                verification(bank,suite,t,cases,data)
            cases=calibrated(bank,suite,OPEN)
            spectra=exact_attacks(bank,suite,OPEN,cases,force,data,archive)
            if kind=='SYK':
                steering_and_collective(bank,suite,force,cases,spectra,data,archive)
                if suite=='reference':
                    physical_hash(bank,force,cases,data)
            window=frontier(bank,suite,force,data)
            active_access(bank,suite,data)
            curve=take(data['curves'],dynamics=kind,suite=suite,copies=N)
            bound=max(r['passive_guess_upper'] for r in curve if r['clock']<=OPEN)
            sec=take(data['frontier'],dynamics=kind,suite=suite,copies=N,alpha=ALPHA)[0]
            w=np.array([np.trace(q).real for q in bank.q_parts(0.)])
            K=bank.pad(suite,OPEN).shape[1]
            for method in METHODS:
                rows=take(data['verifiers'],dynamics=kind,suite=suite,clock=OPEN,method=method)
                scores=[r['honest'] for r in rows]
                minimum=vote_table(count_rule(ALPHA,N,.05),min(scores))
                data['operating'].append({'dynamics':kind,'suite':suite,'method':method,'copies':N,'rail_preparations':2*N,
                    'open_clock':OPEN,'force_start':bank.release[0],'force_end':bank.release[1],
                    'hiding_upper_prefix':bound,'honest_worst':minimum,
                    'honest_avg_key':vote_table(count_rule(ALPHA,N,.05),
                        sum(r['honest']*w[r['outcome_key']] for r in rows)/(2*K)),**window,
                    'epsilon_lower':sec['epsilon_lower'],'binding_lower':sec['binding_lower'],
                    'honest_iid_pass':bound<=.51 and minimum>=.95-1e-8 and window['worst_bit_time_iid_keys']>=.95,
                    'all_keys_pass':bound<=.51 and minimum>=.95-1e-8 and window['worst_key_bit_time']>=.95})
        check_residuals({k:v for k,v in bank.checks.items() if k!='key_blind_decoder_SDP_gap'},1e-7)
        validations[kind]=dict(bank.checks)
    print('Held-out disorder: twenty seeds, two access regions, frozen and recalibrated',flush=True)
    holdout(reference,data)
    previous=early_attacks('key_reference',prior.q,prior.enc,(prior.p,prior.penc),(OPEN,),prior.checks,
                           np.sum(abs(prior.q.basis)**2,axis=0))
    for row in previous:
        if row['access']=='energy_support' and row['copies']==N:
            data['active'].append({'suite':'reference','dynamics':'SYK','clock':OPEN,'access':'I','copies':N,
                'method':row['policy'],'lower':row['P_guess_two_rail'],'upper':None})
    for name,rows in data.items():
        dump(output,name,rows)
    np.savez_compressed(output/'experiment_013_witnesses.npz',**archive)
    meta={'revision':repository_commit(),'reference_seed':7,'heldout_seeds':HOLDOUT,'copies':N,
          'rails_per_preparation':2,'physical_access':{'QET':list(reference.qalg.indices),
             'I':list(reference.p.regions['I'].indices),'II':list(reference.p.regions['II'].indices)},
          'key_encoding':'byte 2*j+m, d_i public iid swap, c fixed for secret discrimination',
          'tolerance':1e-7,'rows':{k:len(v) for k,v in data.items()},'phase_0':phase,'validation':validations,
          'witness_archive':'Pull compact_E back with the matching open_pad_U and region I; Q and P are already at commitment.',
          'thresholds':{'hiding':.51,'completeness':.95,'forced':.95,'epsilon':.025,'binding':.05},
          'runtime_seconds':perf_counter()-started}
    from experiments.plot_experiment_013 import plots
    from experiments.experiment_013_report import report
    meta['figures']=plots(output,data)
    (output/'experiment_013_metadata.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    report(output,data,meta)
    print(f'Experiment 013 completed ({perf_counter()-started:.1f} s)',flush=True)
    return meta


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    run(parser.parse_args().output_dir)


if __name__=='__main__':
    main()
