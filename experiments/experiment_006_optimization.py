"""Screen fixed local witnesses, calibrate angles, and compare access algebras."""

from dataclasses import dataclass
from itertools import combinations

import numpy as np
from scipy.optimize import minimize_scalar

from experiment_001 import check_residuals
from experiments.experiment_003_fermionic_access import fidelity, norm_distance, optimal_measurement
from experiments.experiment_004_access import Algebra, ensemble_distance, validate_expectations
from experiments.experiment_004_dynamics import merge, taylor_coefficients
from experiments.experiment_004_static import protocol
from experiments.experiment_006_measurements import (
    OUTCOMES, angle_distribution, angle_tables, conditional_states, distribution, energy_expectation, projection, rotated,
)
from experiments.experiment_006_statistics import (
    TOL, chernoff, common_solution, covariance_solution, information, moments, normalize, restricted_solution, separation, snr, tv,
)


@dataclass(frozen=True)
class Verifier:
    name: str
    readouts: tuple
    angles: tuple
    augmented: bool = False
    outcome_independent: bool = False


def build_tape(config, record, meter, times, all_strategies=True, actual_energy=True):
    operators, families, checks = conditional_states(config, record, times, all_strategies)
    angles = (record['angle0'], record['angle1'])
    tape, retained = {}, {}
    for d in range(2):
        B, theta = operators[d+2], angles[d]
        tape[d] = {}
        for name, branches in families[d].items():
            table = angle_tables(meter, branches, B)
            p = angle_distribution(table, theta)
            merge(checks, joint_probability=np.max(abs(p.sum(axis=(1,2))-1)))
            before_after = {}
            if actual_energy and name in ('honest','crossed'):
                states = rotated(branches, B, theta)
                before_after = {'E_pre':energy_expectation(config.H_B, branches), 'E_post':energy_expectation(config.H_B, states)}
                merge(checks, direct_joint_distribution=np.max(abs(p[:1]-distribution(meter, [(m,x[:,:1]) for m,x in states]))))
            tape[d][name] = {'table':table, 'p':p, **before_after}
            if name in ('honest','crossed'):
                retained[d,name] = branches
    check_residuals(checks,TOL)
    return tape, retained, checks


def subsets(pairs):
    return [i for size in range(1,pairs+1) for i in combinations(range(pairs),size)]


def readout_distribution(tape, verifier, d, strategy):
    by_m = verifier.readouts[d].apply(angle_distribution(tape[d][strategy]['table'], verifier.angles[d], verifier.outcome_independent))
    return by_m.reshape(len(by_m), -1) if verifier.augmented else by_m.sum(axis=1)


def paired_region(config, indices):
    return tuple(sorted(j for i in indices for j in (config.parts.a+i,config.parts.n+config.parts.a+i)))


def physical_region(config, record, verifier):
    word = {j for readout in verifier.readouts for j in paired_region(config, readout.indices)}
    for d,angle in enumerate(verifier.angles):
        if abs(np.sin(angle)) > 1e-14:
            word.update(config.parts.n+j for j in config.parts.operators[record[f'B{d}']].indices)
    return tuple(sorted(word))


def accessible_word(config, indices):
    return [('L' if j < config.parts.n else 'R') + str(j%config.parts.n) for j in indices]


def cq_ensemble(branches, positions=None):
    return {m: np.stack([(psi if positions is None else psi[:,positions]).T for value,psi in branches if value==m],axis=-1)
            for m in OUTCOMES}


def reduced_cq(algebra, cq):
    return {m:algebra.ensemble(factors) for m,factors in cq.items()}


def cq_distance(first,second):
    return sum(norm_distance(first[m]-second[m]) for m in OUTCOMES)


def get_algebra(cache, config, word):
    if word not in cache:
        cache[word] = Algebra.build('region',word,config.parts.n)
    return cache[word]


def region_screen(tag, config, record, tape, states, meter, shifted, local_rows, cache):
    regions, joint_rows, checks = [],[],{}
    angles = (record['angle0'],record['angle1'])
    for indices in subsets(len(meter.operators)):
        summed = projection(meter.signs,shifted,indices)
        joint = projection(meter.signs,shifted,indices,joint=True)
        verifier = Verifier('basic',(summed,summed),angles)
        p_hc, joint_hc, stats, attack_distances = [],[],[],[]
        for d in range(2):
            h,c = (summed.apply(tape[d][s]['p'][0]).sum(axis=0) for s in ('honest','crossed'))
            p_hc.append((h,c))
            stats.append(float(separation(h,c,summed.levels)[-1]))
            jh,jc = (joint.apply(tape[d][s]['p'][0]) for s in ('honest','crossed'))
            joint_hc.append(float(tv(jh.sum(axis=0),jc.sum(axis=0))))
            merge(checks, coarse_graining=max(0.,float(tv(h,c))-joint_hc[-1]))
            for strategy, data in tape[d].items():
                q = summed.apply(data['p'][0]).sum(axis=0)
                if strategy not in ('honest','crossed'):
                    attack_distances.append(float(tv(h,q)))
                if len(indices)==1:
                    mu,var = moments(q,summed.levels[:,None])
                    hc = separation(h,c,summed.levels)
                    local_rows.append({**local_rows[indices[0]],'declared_bit':d,'strategy':strategy,
                                       'mean':mu[0], 'variance':var[0,0], 'honest_mean':hc[0], 'crossed_mean':hc[1],
                                       'honest_variance':hc[2], 'crossed_variance':hc[3], 'S_honest_crossed':hc[4],
                                       'spectral_shifted':summed.levels.tolist(),'probabilities':q.tolist(),
                                       'joint_m_minus_plus':summed.apply(data['p'][0]).tolist(),**information(h,q)})
                joint_rows.append({'config':tag,'Jt':0.,'declared_bit':d,'strategy':strategy,'measurement':'pair_joint',
                                   'support':list(indices),'physical_sites':[config.parts.a+i for i in indices],
                                   'levels':list(range(joint.matrix.shape[1])),
                                   'joint_m_minus_plus':joint.apply(data['p'][0]).tolist(),
                                   'summed_levels':summed.levels.tolist(),'summed_joint_m_minus_plus':summed.apply(data['p'][0]).tolist(),
                                   'sum_TV_vs_honest':float(tv(h,q))})
        right = tuple(config.parts.n+config.parts.a+i for i in indices)
        algebra = get_algebra(cache,config,right)
        right_states = [reduced_cq(algebra,cq_ensemble(states[0,s],np.array([0]))) for s in ('honest','crossed')]
        margins = [sum(state.values()) for state in right_states]
        regions.append({'config':tag,'support':list(indices),'physical_sites':[config.parts.a+i for i in indices],
                        'paired_majoranas':len(indices)*2,'fixed_QET_majoranas':len(physical_region(config,record,verifier)),
                        'paired_support':accessible_word(config,paired_region(config,indices)), 'right_only_support':accessible_word(config,right),
                        'measured_pair_terms':len(indices),'summed_outcomes':len(summed.levels),'joint_outcomes':len(joint.levels),
                        'S0':stats[0],'S1':stats[1],'S_min':min(stats),'TV0':float(tv(*p_hc[0])),'TV1':float(tv(*p_hc[1])),
                        'TV_min':min(float(tv(*p)) for p in p_hc),'joint_TV_min':min(joint_hc),
                        'V_adv':min(attack_distances),'right_only_helstrom_no_m_theta0':float(norm_distance(margins[0]-margins[1])[0]),
                        'right_only_helstrom_cq_theta0':float(cq_distance(*right_states)[0])})
    check_residuals(checks,TOL)
    return regions, joint_rows, checks


def calibrate_weights(tag, config, tape, meter, shifted, shortlist_indices):
    rows, methods, checks = [],{},{}
    for indices in shortlist_indices:
        X = shifted[:,indices]
        deltas, covars, solutions, aud = [],[],[],[]
        uniform = normalize(np.ones(len(indices)))
        for d in range(2):
            p,q = (tape[d][s]['p'][0].sum(axis=0) for s in ('honest','crossed'))
            (mu0,c0),(mu1,c1) = moments(p,X), moments(q,X)
            delta, cov = mu0-mu1,(c0+c1)/2
            w, value,audit = covariance_solution(delta,cov)
            if np.isfinite(value):
                merge(checks, covariance_analytic_SNR=abs(snr(w,delta,cov)-value))
            for prob,cur in ((p,c0),(q,c1)):
                vals = X @ w
                merge(checks, covariance_spectral_variance=abs(float(w@cur@w)-float(prob@(vals-prob@vals)**2)))
            deltas.append(delta); covars.append(cov); solutions.append(w); aud.append(audit)
            for method, weights in [('uniform',uniform),('covariance',w),
                                    ('nonnegative',restricted_solution(delta,cov,nonnegative=True)),
                                    ('sparse_max_two',restricted_solution(delta,cov,maximum=min(2,len(indices))))]:
                rows.append({'config':tag,'Jt':0.,'support':list(indices),'declared_bit':d,'method':method,'weights':weights.tolist(),
                             'SNR':snr(weights,delta,cov),'single_channel_upper':value,
                             'delta_mu':delta.tolist(),'pooled_covariance':cov.tolist(),**audit})
        basis = [*np.eye(len(indices)), uniform, *solutions]
        common, score, bound = common_solution(deltas,covars,basis)
        constrained, nn_score, bound_nn = common_solution(deltas,covars,[abs(w) for w in basis],nonnegative=True)
        for d in range(2):
            for method,weights,val,upper in (('common_maximin',common,score,bound),('common_nonnegative',constrained,nn_score,bound_nn)):
                rows.append({'config':tag,'Jt':0.,'support':list(indices),'declared_bit':d,'method':method,'weights':weights.tolist(),
                             'SNR':snr(weights,deltas[d],covars[d]),'single_channel_upper':upper,
                             'delta_mu':deltas[d].tolist(),'pooled_covariance':covars[d].tolist(),**aud[d]})
        methods[indices] = {'individual':tuple(solutions),'common':(common,common),'nonnegative':(constrained,constrained)}
    check_residuals(checks,TOL)
    return rows,methods,checks


def angle_criteria(tables, readout, angle, control=False):
    h,c = (readout.apply(angle_distribution(table,angle,control)[0]).sum(axis=0) for table in tables)
    return h,c,float(separation(h,c,readout.levels)[-1]),float(tv(h,c))


def calibrate_angles(tag,tape,readouts,energy_angles, points):
    grid=np.linspace(-np.pi/2,np.pi/2,points,endpoint=False)
    step=np.pi/points
    rows, policies = [],{name:[] for name in ('SNR','TV','Chernoff')}
    for d,readout in enumerate(readouts):
        hs,cs = (tape[d][s]['table'] for s in ('honest','crossed'))
        def measure(theta, control=False):
            h,c,S,V=angle_criteria((hs,cs),readout,theta,control)
            return {'SNR':S,'TV':V,'Chernoff':chernoff(h,c)}
        values = [measure(theta) for theta in grid]
        def row(kind,theta,info,control=False):
            return {'config':tag,'support':list(readout.indices),'declared_bit':d,'method':kind,'theta':theta,
                    'outcome_independent':control,**info}
        rows.extend(row('sweep',th,v) for th,v in zip(grid,values))
        for method in policies:
            best=int(np.argmax([v[method] for v in values]))
            center=grid[best]
            fit=minimize_scalar(lambda t:-measure(t)[method],bounds=(center-step,center+step),method='bounded')
            theta=min((center,float(fit.x)),key=lambda t:-measure(t)[method])
            theta=float((theta+np.pi/2)%np.pi-np.pi/2)
            rows.append(row(method,theta,measure(theta)))
            policies[method].append(theta)
        for method,theta,m_free in [('energy_optimal',energy_angles[d],False),('theta_zero',0.,False),('outcome_independent_pi4',np.pi/4,True)]:
            rows.append(row(method,theta,measure(theta,m_free),m_free))
    return rows,policies


def choices(tape,regions,weights,meter,shifted,angles,optimized):
    full = tuple(range(len(meter.operators)))
    best_tv = tuple(max(regions,key=lambda r:(r['TV_min'],-r['paired_majoranas']))['support'])
    best_snr = tuple(max(regions,key=lambda r:(r['S_min'],-r['paired_majoranas']))['support'])
    def pair(indices,name,weight=None,joint=False):
        weight = (None,None) if weight is None else weight
        return tuple(projection(meter.signs,shifted,indices,weight[d],name,joint) for d in range(2))
    full_energy=pair(full,'uniform')
    joint=pair(full,'joint',joint=True)
    base=pair(best_tv,'subset_sum')
    classical_only=pair((),'no_quantum_readout')
    return [Verifier('full_energy',full_energy,angles), Verifier('best_TV_subset',base,angles),
            Verifier('best_SNR_subset',pair(best_snr,'subset_sum'),angles),
            Verifier('covariance_each',pair(full,'weighted',weights[full]['individual']),angles),
            Verifier('covariance_common',pair(full,'weighted',weights[full]['common']),angles),
            Verifier('full_joint',joint,angles), Verifier('full_joint_plus_m',joint,angles,True),
            Verifier('joint_plus_m_theta_zero',joint,(0.,0.),True),
            Verifier('announced_m_only',classical_only,(0.,0.),True),
            Verifier('subset_TV_angle',base,tuple(optimized['TV'])),
            Verifier('subset_theta_zero',base,(0.,0.)),
            Verifier('subset_fixed_rotation',base,(np.pi/4,np.pi/4),False,True)]


def summarize_hiding(tag,config,record,states,words,cache,times,physical_count,log_times,checks):
    p0,p1 = (np.stack([psi.T for _,psi in states[0,name]],axis=-1) for name in ('honest','crossed'))
    coefficients=taylor_coefficients(config.H,(p0,p1))
    gD=ensemble_distance(p0,p1)
    merge(checks,global_D_invariance=np.max(abs(gD-gD[0])))
    positions=np.unique(np.r_[0,np.searchsorted(times,[.01,.95,2.,20.]),physical_count-1])
    positions=positions[positions<len(times)]
    majoranas=(*config.parts.joint['L'],*config.parts.joint['R'])
    details,rows={},[]
    for word in sorted(set(words.values())):
        algebra=get_algebra(cache,config,word)
        first,second=(algebra.ensemble(p) for p in (p0,p1))
        for state, factors in ((first,p0),(second,p1)):
            merge(checks, reduced_even_moments=validate_expectations(algebra,majoranas,factors[positions],state[positions]),
                  reduced_trace=np.max(abs(np.trace(state,axis1=-2,axis2=-1)-1)),
                  reduced_negative_eigenvalue=max(0.,-float(np.min(np.linalg.eigvalsh(state)))))
        D,prob,validation=optimal_measurement(first,second,algebra)
        merge(checks, **{f'hiding_{key}':val for key,val in validation.items()}, hiding_initial=D[0],
              hiding_contractivity=max(0.,float(np.max(D-gD))))
        F=fidelity(first,second)
        coeff=norm_distance(np.asarray([algebra.restriction(matrix) for matrix in coefficients]))
        fit=(times>0)&(times<=1e-3)&(D>1e-12)
        exponent=float(np.polyfit(np.log(times[fit]),np.log(D[fit]),1)[0]) if fit.sum()>=3 else None
        details[word]={'D':D,'F':F,'p0':prob[0,0],'p1':prob[1,0],
                       'approximated_running_max':np.maximum.accumulate(D),'coeff':coeff,'exponent':exponent}
    for smaller in details:
        for larger in details:
            if set(smaller)<set(larger):
                merge(checks, nested_hiding=max(0.,float(np.max(details[smaller]['D']-details[larger]['D']))),
                      nested_fidelity=max(0.,float(np.max(details[larger]['F']-details[smaller]['F']))))
    for label,word in words.items():
        d=details[word]
        for j,t in enumerate(times):
            rows.append({'config':tag,'access':label,'Jt':t,'physical_support':accessible_word(config,word),
                         'majoranas':len(word),'D_hide':d['D'][j], 'sampled_running_max_D':d['approximated_running_max'][j],
                         'P_guess':.5*(1+d['D'][j]),'fidelity_squared':d['F'][j],
                         'P_Helstrom0_given_bit0':d['p0'][j],'P_Helstrom0_given_bit1':d['p1'][j],
                         'C0_half_trace_norm':d['coeff'][0],'C1_half_trace_norm':d['coeff'][1],
                         'C2_half_trace_norm':d['coeff'][2],'early_exponent':d['exponent'],
                         'grid_kind':'log_early' if t in log_times else 'verification'})
    return details,rows


def cq_upper_bounds(config,record,states,verifiers,physical,cache,checks):
    pre,after_seen,alt = {},set(),[]
    for verifier in verifiers:
        word = physical[verifier.name]
        algebra=get_algebra(cache,config,word)
        for d in range(2):
            if (word,d) not in pre:
                first,second = (reduced_cq(algebra,cq_ensemble(states[d,name])) for name in ('honest','crossed'))
                pre[word,d]=cq_distance(first,second)
            theta=verifier.angles[d]
            signature=(word,d,theta,verifier.outcome_independent)
            if signature in after_seen:
                continue
            after_seen.add(signature)
            B=config.parts.operators[record[f'B{d}']].matrix
            n=states[d,'honest'][0][1].shape[1]
            ix=np.unique([0,n//4,n-1])
            after=[reduced_cq(algebra,cq_ensemble(rotated(states[d,name],B,theta,verifier.outcome_independent),ix))
                   for name in ('honest','crossed')]
            merge(checks, cq_accessible_unitary_invariance=np.max(abs(cq_distance(*after)-pre[word,d][ix])))
            if verifier.name not in ('full_energy','best_TV_subset','subset_theta_zero'):
                continue
            # Enumerate physically accessible even degree-2/4 words on the declared physical algebra.
            for subset,op in algebra.basis:
                if len(subset) not in (2,4):
                    continue
                eig=op.toarray()
                results=[]
                for state in after:
                    rho=sum(state.values())[0]
                    expected=np.trace(rho @ eig).real
                    results.append(np.asarray([(1-expected)/2,(1+expected)/2]))
                distance=float(tv(*results))
                merge(checks, alternative_below_helstrom=max(0.,distance-pre[word,d][0]))
                mark=[f'B{i}' for i in range(2) if tuple(config.parts.n+j for j in config.parts.operators[record[f'B{i}']].indices)==subset]
                alt.append({'config':'','Jt':0.,'declared_bit':d,'strategy':'honest_vs_crossed','measurement':verifier.name+'_even_monomial',
                            'support':list(subset),'physical_sites':accessible_word(config,subset),'levels':[-1,1],
                            'joint_m_minus_plus':None,'summed_levels':None,'summed_joint_m_minus_plus':None,
                            'sum_TV_vs_honest':distance,'P_honest':results[0].tolist(),'P_crossed':results[1].tolist(),'Bob_operator':mark})
    return pre,alt


def evaluation(tag,config,record,states,tape,meter,shifted,times,eval_times,log_times,verifiers,cache,checks):
    physical={v.name:physical_region(config,record,v) for v in verifiers}
    readout={v.name:paired_region(config,tuple(sorted({i for r in v.readouts for i in r.indices}))) for v in verifiers}
    right_full=tuple(range(config.parts.n,2*config.parts.n))
    right_only=tuple(range(config.parts.n+config.parts.a,2*config.parts.n))
    words={**{name+'_fixed_physical':word for name,word in physical.items()},
           **{name+'_trusted_interface':word for name,word in readout.items()},'full_right_control':right_full,
           'restricted_right_control':right_only}
    hiding,hiding_rows=summarize_hiding(tag,config,record,states,words,cache,times,len(eval_times),log_times,checks)
    upper,alternatives=cq_upper_bounds(config,record,states,verifiers,physical,cache,checks)
    for row in alternatives:
        row['config']=tag
    positions=np.searchsorted(times,eval_times)
    temporal,tradeoff,experiments=[],[],{}
    levels=shifted.sum(axis=1)
    for verifier in verifiers:
        by_bit=[]
        pword=physical[verifier.name]
        for d in range(2):
            ro=verifier.readouts[d]
            x=np.tile(ro.levels,2) if verifier.augmented else ro.levels
            probs={name:readout_distribution(tape,verifier,d,name) for name in tape[d]}
            h,c=probs['honest'],probs['crossed']
            mh,mc,vh,vc,S=separation(h,c,x)
            V=tv(h,c)
            merge(checks, measured_below_cq=max(0.,float(np.max(V-upper[pword,d]))))
            before=[tape[d][name]['E_pre'] for name in ('honest','crossed')]
            after=[angle_distribution(tape[d][name]['table'],verifier.angles[d],verifier.outcome_independent).sum(axis=1)@levels
                   for name in ('honest','crossed')]
            W_h,W_c=(e-f for e,f in zip(before,after))
            alternatives_by_strategy={name:tv(h,p) for name,p in probs.items() if name not in ('honest','crossed')}
            V_adv=np.min(list(alternatives_by_strategy.values()),axis=0)
            match_names=[name for name,p in alternatives_by_strategy.items() if p[0] <= 1e-12]
            by_bit.append((V,V_adv,W_h))
            experiments[verifier.name,d]={'verifier':verifier,'p':h,'q':c,'levels':x,'H':hiding[pword],
                                         'matches_at_zero':match_names,'angles':verifier.angles,'empty_access':not pword}
            for i in positions:
                for name,p in probs.items():
                    var=float(p[i]@(x-p[i]@x)**2)
                    coef=tape[d][name]['table'][:,i:i+1]
                    physical_post=float(angle_distribution(coef,verifier.angles[d],verifier.outcome_independent).sum(axis=1)[0]@levels)
                    physical_pre=float(coef[0,0].sum(axis=0)@levels)
                    temporal.append({'config':tag,'Jt':times[i],'verifier':verifier.name,'declared_bit':d,'strategy':name,
                                     'physical_E_pre':physical_pre,'physical_E_post':physical_post,'physical_W':physical_pre-physical_post,
                                     'observable_mean':float(p[i]@x),'observable_variance':var,'S_honest_crossed':S[i],
                                     'TV_vs_honest':float(tv(h[i],p[i])),'cq_helstrom_upper':upper[pword,d][i],
                                     'public_theta':verifier.angles[d],'outcome_augmented':verifier.augmented})
        V,V_adv,W=np.min(np.asarray(by_bit),axis=0)
        for access_name,word in [('fixed_physical',pword),('trusted_interface',readout[verifier.name])]:
            for i in positions:
                tradeoff.append({'config':tag,'Jt':times[i],'verifier':verifier.name,'access':access_name,
                                 'readout_support':accessible_word(config,readout[verifier.name]),'access_support':accessible_word(config,word),
                                 'accessible_majoranas':len(word),'measurement_cost_pair_terms':max(len(r.indices) for r in verifier.readouts),
                                 'D_hide':hiding[word]['D'][i],'L_sampled':hiding[word]['approximated_running_max'][i],
                                 'V_min':V[i],'V_adv_min':V_adv[i],'W_honest_min':W[i],'useful_extraction':bool(W[i]>1e-12)})
    check_residuals(checks,TOL)
    return temporal,tradeoff,hiding_rows,experiments,alternatives
