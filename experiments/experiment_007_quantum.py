"""Spectral states, explicit delayed instruments, and fermionic-access snapshots."""

import csv
from dataclasses import replace
import json
from itertools import product

import numpy as np
from scipy.linalg import block_diag
from scipy.sparse.linalg import expm_multiply

from experiment_001 import check_residuals
from experiments.experiment_004_access import region_indices, validate_expectations
from experiments.experiment_004_dynamics import merge, projectors
from experiments.experiment_006_local_observable_optimization import REFERENCES, RESULTS
from experiments.experiment_006_measurements import angle_distribution, distribution, energy_expectation, local_terms, projection, rotated
from experiments.experiment_006_optimization import (
    Verifier, accessible_word, build_tape, cq_distance, cq_ensemble, get_algebra, physical_region, reduced_cq,
)
from experiments.experiment_003_fermionic_access import fidelity, norm_distance, repeated_guessing
from experiments.experiment_006_statistics import leakage_bounds, tv
from experiments.experiment_007_protocol import TOL, product_exact


OUTCOMES=(-1,1)
OPENINGS=(0.,.0005,.002,.006,.01,.05,.1,.5,.95,1.,1.8,1.9,2.,7.9,27.5,50.)
SLACKS=(0.,.002,.01,.05)
LATENCIES=(0.,.002,.01,.05)


def archived():
    with (RESULTS/'experiment_006_metadata.json').open(encoding='utf-8') as f:
        reference=json.load(f)['references']
    weights={}
    with (RESULTS/'experiment_006_covariance_optimization.csv').open(newline='',encoding='utf-8') as f:
        for row in csv.DictReader(f):
            tag=row['config']
            if row['method']=='covariance' and float(row['Jt'])==0 and len(json.loads(row['support']))==REFERENCES[tag][0]//2:
                weights[tag,int(row['declared_bit'])]=json.loads(row['weights'])
    return reference,weights


def readouts(tag,config,meter,shifted,reference,weights,angles=None):
    angles=tuple(reference[tag]['energy_angles'] if angles is None else angles)
    full=tuple(range(len(meter.operators)))
    indices=tuple(reference[tag]['best_TV_region'])
    def observable(name,indices,weight=None,joint=False):
        return projection(meter.signs,shifted,indices,weight,name,joint)
    h=observable('full_energy',full)
    local=observable('local_energy',indices)
    covariance=tuple(observable('covariance',full,weights[tag,d]) for d in range(2))
    joint=observable('full_joint',full,joint=True)
    empty=observable('outcome_only',())
    return [Verifier('full_energy',(h,h),angles),Verifier('local_energy',(local,local),angles),
            Verifier('covariance',covariance,angles),Verifier('full_joint',(joint,joint),angles),
            Verifier('outcome_only',(empty,empty),(0.,0.),True),Verifier('joint_plus_m',(joint,joint),angles,True),
            Verifier('joint_plus_m_zero_QET',(joint,joint),(0.,0.),True),Verifier('energy_zero_QET',(h,h),(0.,0.))]


def propagator(config,t):
    if not t:
        return lambda ket: ket
    V=config.spectrum['eigenvectors']
    adjoint=V.conj().T.copy()
    phase=np.exp(-1j*t*config.spectrum['eigenvalues'])
    def evolve(ket):
        return V @ (phase[:,None]*(adjoint @ ket))
    return evolve


def q_round(t):
    return float(np.round(t,12))


def attack_grid():
    base=np.unique(np.round(np.r_[np.arange(0,.0101,.001),np.arange(.02,.101,.01),np.arange(.125,2.001,.025),
                                  [.00025,.0005,.002,.006,.015,.075,.95,.96,1.8,1.9]],12))
    verification=set(base.tolist())
    with (RESULTS/'experiment_002_discrimination_intervals.csv').open(newline='',encoding='utf-8') as handle:
        for row in csv.DictReader(handle):
            if row['criterion']=='W_signs' and int(row['interval'])>1:
                lo,hi=float(row['start_Jt']),float(row['end_Jt'])
                verification.update([lo,hi,q_round((lo+hi)/2)])
    pairs=[]
    for tb in sorted(verification):
        choices=base if tb<=2. else np.r_[base[::5],tb-.1,tb-.01,tb-.002,tb]
        pairs.extend((q_round(ta),q_round(tb),'initial_grid') for ta in choices)
    return pairs


def add_transition_refinement(rows):
    """Bisect adjacent samples bracketing an energy-sign or a TV threshold crossing."""
    by_time={}
    for row in rows:
        if row['causal']:
            by_time.setdefault((row['Jt_B'],row['declared_bit']),[]).append(row)
    extra=set()
    for (tb,_),cells in by_time.items():
        cells.sort(key=lambda r:r['Jt_A'])
        for first,last in zip(cells,cells[1:]):
            changed=(np.sign(first['delayed_W'])!=np.sign(last['delayed_W']) or
                     any((first['TV_joint_plus_m']<=th)!=(last['TV_joint_plus_m']<=th) for th in (1e-4,1e-3,.01)))
            if changed and last['Jt_A']-first['Jt_A']>1e-6:
                extra.add((q_round((last['Jt_A']+first['Jt_A'])/2),tb,'boundary_refinement'))
    return sorted(extra)


def timing_map(tag,config,record,meter,shifted,pairs,checks):
    full=projection(meter.signs,shifted,tuple(range(meter.signs.shape[1])))
    region=region_indices(config.parts.n,config.parts.a)['III']
    algebra=get_algebra({},config,region)
    seen=set((ta,tb) for ta,tb,_ in pairs)
    def evaluate(points):
        times=np.asarray(sorted({0.,*(tb for _,tb,_ in points),*(q_round(tb-ta) for ta,tb,_ in points if ta<=tb)}))
        tape,states,residuals=build_tape(config,record,meter,times,all_strategies=False)
        merge(checks,**residuals)
        lookup={t:i for i,t in enumerate(times)}
        rows=[]
        for d in range(2):
            item=tape[d]['honest']
            B=config.parts.operators[record[f'B{d}']].matrix
            cq=reduced_cq(algebra,cq_ensemble(rotated(states[d,'honest'],B,record[f'angle{d}'])))
            for ta,tb,stage in points:
                row={'config':tag,'declared_bit':d,'Jt_A':ta,'Jt_B':tb,'causal':ta<=tb,'grid_stage':stage}
                if ta>tb:
                    rows.append(row);continue
                tau=q_round(tb-ta)
                i,j=lookup[tb],lookup[tau]
                h,p=item['p'][i],item['p'][j]
                hs,ps=(full.apply(x).sum(axis=0) for x in (h,p))
                distance=float(sum(norm_distance(cq[m][i]-cq[m][j]) for m in OUTCOMES))
                merge(checks,map_measurement_below_access=max(0.,tv(h.reshape(-1),p.reshape(-1))-distance))
                for label,k,joint,energies in [('honest',i,h,hs),('delayed',j,p,ps)]:
                    pre=float(item['E_pre'][k]); post=float(item['E_post'][k])
                    row.update({f'{label}_E_pre':pre,f'{label}_E_post':post,f'{label}_W':pre-post,
                                f'{label}_m_probabilities':joint.sum(axis=1).tolist(),f'{label}_joint_m_pair_signs':joint.tolist(),
                                f'{label}_energy_probabilities':energies.tolist()})
                row.update(measurement_to_operation_Jt=tau,energy_levels=full.levels.tolist(),
                           TV_energy=float(tv(hs,ps)),TV_joint_plus_m=float(tv(h.ravel(),p.ravel())),D_accessible_cq=distance)
                if ta==tb:
                    merge(checks, waiting_zero_delay_distribution=np.max(abs(p-item['p'][0])))
                rows.append(row)
            # Independent matrix-exponential checks at an intermediate and a recurrence delay.
            for ta,tb in ((.006,.01),(.5,.95),(27.4,27.5)):
                tau=q_round(tb-ta)
                p=projectors(config.parts.unit,(config.parts.operators[record[f'A{d}']].matrix,))[0]
                g_at_A=expm_multiply(-1j*ta*config.H,config.ground)
                initial=np.column_stack([p[m] @ g_at_A for m in OUTCOMES])
                initial_ref=np.column_stack([p[m] @ config.ground for m in OUTCOMES])
                actual=expm_multiply(-1j*tau*config.H,initial)
                expected=propagator(config,tau)(initial_ref)
                phase=np.exp(-1j*ta*config.spectrum['eigenvalues'][0])
                merge(checks,direct_absolute_vs_elapsed=np.linalg.norm(actual-phase*expected),
                      free_energy_conservation=np.max(abs(np.sum(initial.conj()*(config.H@initial),axis=0)-
                                                           np.sum(actual.conj()*(config.H@actual),axis=0))))
                if tau in lookup:
                    branches=[(m,actual[:,k:k+1]) for k,m in enumerate(OUTCOMES)]
                    independent=distribution(meter,rotated(branches,B,record[f'angle{d}']))[0]
                    merge(checks,absolute_time_distribution=np.max(abs(independent-item['p'][lookup[tau]])))
        return rows
    result=evaluate(pairs)
    refined=[item for item in add_transition_refinement(result) if item[:2] not in seen]
    if refined:
        result.extend(evaluate(refined))
    return result


def family_probabilities(config,record,meter,tape,states,ts,tb,slack,angles,verifiers):
    """Return one shared commitment policy for each strategy, with two opening maps."""
    i,j,k=(ts.index(q_round(max(0.,t))) for t in (tb,tb-slack,slack))
    A=tuple(config.parts.operators[record[f'A{d}']].matrix for d in range(2))
    B=tuple(config.parts.operators[record[f'B{d}']].matrix for d in range(2))
    P=projectors(config.parts.unit,A)
    advance=propagator(config,slack)
    by_bit=[]
    for d in range(2):
        def prepare(branches):
            xy=np.column_stack([v[:,0] for _,v in branches])
            return [(m,phi[:,s:s+1]) for phi in [advance(xy)] for s,(m,_) in enumerate(branches)]
        def tape_probs(name,index=i,angle=angles[d]):
            return angle_distribution(tape[d][name]['table'][:,index:index+1],angle)[0]
        def computed(branches,theta=angles[d]):
            return distribution(meter,rotated(branches,B[d],theta))[0]
        def matching_template(angle):
            h=tape_probs('honest',i,angle); c=tape_probs('crossed',i,angle)
            fam={'measured_A0':h if d==0 else c,'measured_A1':h if d==1 else c,
                 'late_local':tape_probs('honest',k,angle),
                 'timed_identity_instrument_then_adapt':tape_probs('honest',k,angle),
                 'random_timing_early_or_late':.5*(tape_probs('honest',k,angle)+(h if d==0 else c)),
                 'random_declared_outcome':tape_probs('random_outcome',i,angle)}
            for name in ('sequential_0_then_1','sequential_1_then_0','commuting_joint','approx_symmetric','approx_favor_0','approx_favor_1'):
                if name in tape[d]:
                    fam[name]=tape_probs(name,i,angle)
            basis_0=states[0,'honest']
            kept={m:psi[:,j:j+1] for m,psi in basis_0}
            fam['coherent_Z_readout']=computed([(m,advance(x)) for m,x in kept.items()],angle)
            undone=[P[0][1] @ kept[1]+P[0][-1] @ kept[-1],P[0][-1] @ kept[1]+P[0][1] @ kept[-1]]
            fam['coherent_erase_choose']=computed(prepare([(m,P[d][m]@ket) for m,ket in product(OUTCOMES,undone)]),angle)
            relabeled=computed([(-m,psi[:,i:i+1]) for m,psi in basis_0],angle)
            fam['outcome_relabel_after_A0']=relabeled
            fam['early_relabel_at_send']=relabeled
            fam['certified_basis_0']=h if d==0 else np.zeros_like(h)
            fam['certified_basis_1']=h if d==1 else np.zeros_like(h)
            stationary=config.ground[:,None]
            for m in OUTCOMES:
                suffix='minus' if m<0 else 'plus'
                fam['early_fabricated_no_measurement_'+suffix]=computed([(m,stationary)],angle)
                adaptive=prepare([(m,P[d][outcome]@stationary) for outcome in OUTCOMES])
                fam['early_fabricated_adaptive_basis_'+suffix]=computed(adaptive,angle)
                fam['early_fabricated_selective_abort_'+suffix]=computed([adaptive[OUTCOMES.index(m)]],angle)
            fam['ancilla_record_A0_adapt']=computed(prepare([(m,P[d][outcome]@kept[m]) for m,outcome in product(OUTCOMES,repeat=2)]),angle)
            fam['ancilla_record_A0_selective_abort']=computed(prepare([(m,P[d][m]@kept[m]) for m in OUTCOMES]),angle)
            for name,family in fam.items():
                if family.min()<-TOL or family.sum()>1+TOL:
                    raise RuntimeError(f'Invalid subnormalized strategy {name}')
            return h,c,fam
        tables={theta:matching_template(theta) for theta in {v.angles[d] for v in verifiers}}
        by_bit.append(tables)
    output={}
    for verifier in verifiers:
        rows=[]
        for d in range(2):
            h,c,fam=by_bit[d][verifier.angles[d]]
            def map_bins(value):
                observed=verifier.readouts[d].apply(value)
                return observed.reshape(-1) if verifier.augmented else observed.sum(axis=0)
            rows.append((map_bins(h),map_bins(c),{name:map_bins(q) for name,q in fam.items()}))
        output[verifier.name]=rows
    return output


def observation_cq(algebra,states,indices,messages):
    reduced=[reduced_cq(algebra,cq_ensemble(states[0,name],indices)) for name in ('honest','crossed')]
    matrices=[np.stack([r[m] for m in OUTCOMES],axis=1) if messages else sum(r.values())[:,None] for r in reduced]
    distance,p0,p1,fid=0.,0.,0.,0.
    for k in range(matrices[0].shape[1]):
        rho0,rho1=(x[:,k] for x in matrices)
        fid=fid+np.sqrt(fidelity(rho0,rho1))
        for parity in np.unique(algebra.parity):
            s=np.flatnonzero(algebra.parity==parity)
            ix=(slice(None),s[:,None],s)
            e,v=np.linalg.eigh((rho0-rho1)[ix])
            distance=distance+.5*abs(e).sum(axis=-1)
            plus=(v*(e>0)[:,None,:])@v.conj().swapaxes(-1,-2)
            add=lambda rho: np.einsum('tij,tji->t',rho[ix],plus).real
            p0,p1=p0+add(rho0),p1+add(rho1)
    return distance,np.clip(fid**2,0,1),np.clip(p0,0,1),np.clip(p1,0,1),matrices


def hiding_bank(tag,config,record,verifiers,times,checks):
    from experiments.experiment_006_measurements import conditional_states
    _,nested,residuals=conditional_states(config,record,times,False)
    states={(d,name):branches for d,families in nested.items() for name,branches in families.items()}
    merge(checks,**residuals)
    words={**region_indices(config.parts.n,config.parts.a),
           **{ver.name:physical_region(config,record,ver) for ver in verifiers}}
    cache,bank,rows={}, {},[]
    refs=np.unique([0,len(times)//3,len(times)-1])
    majors=(*config.parts.joint['L'],*config.parts.joint['R'])
    for access,word in words.items():
        if word not in cache:
            algebra=get_algebra({},config,word)
            for name in ('honest','crossed'):
                branches=states[0,name]
                factors=np.stack([x[:,refs].T for _,x in branches],axis=-1)
                rho=algebra.ensemble(factors)
                merge(checks,fermi_even_expectations=validate_expectations(algebra,majors,factors,rho))
            idx=np.arange(len(times))
            bare=observation_cq(algebra,states,idx,False)
            transcript=observation_cq(algebra,states,idx,True)
            merge(checks,cq_to_quantum_contraction=max(0.,float(np.max(bare[0]-transcript[0]))),
                  hiding_zero=bare[0][0])
            for D,_,p0,p1,matrices in (bare,transcript):
                for m in matrices:
                    merge(checks,density_hermiticity=np.max(abs(m-m.conj().swapaxes(-1,-2))),
                          density_trace=np.max(abs(np.trace(m,axis1=-1,axis2=-2).sum(axis=1)-1)),
                          density_psd=max(0.,float(-np.linalg.eigvalsh(m).min())))
                merge(checks,helstrom_guess=np.max(abs(p0-p1-D)))
            if not word:
                bare=(np.zeros(len(times)),np.ones(len(times)),np.full(len(times),.5),np.full(len(times),.5),bare[-1])
            cache[word]=(bare,transcript)
        bank[access]=cache[word]
        for mode,signal in zip(('quantum_only','early_public_m'),cache[word]):
            D,F,p0,p1,matrices=signal
            for i,t in enumerate(times):
                exact=None
                if t in (0.,.01,.95):
                    first,second=(block_diag(*m[i]) for m in matrices)
                    exact=product_exact(first,second,2)
                rows.append({'record_type':'single_snapshot','config':tag,'Jt':t,'access':access,'public_information':mode,
                             'support':accessible_word(config,word),'D_single':D[i],'P_guess_single':.5*(1+D[i]),
                             'F_squared':F[i],'helstrom_p0':p0[i],'helstrom_p1':p1[i],'exact_two_copy_D':exact})
    return bank,rows


def leakage_before(signal,times,opening,receipt,copies):
    before=np.flatnonzero(times<=opening+TOL)
    D,F,p0,p1=(np.zeros(len(before)) for _ in range(4))
    for i,j in enumerate(before):
        active=1 if receipt is not None and times[j]>=receipt-TOL else 0
        data=signal[active]
        D[i],F[i],p0[i],p1[i]=(array[j] for array in data[:4])
        if not active and times[j]==0.:
            D[i],F[i],p0[i],p1[i]=0.,1.,.5,.5
    maximum=float(D.max()); minimum=float(F.min())
    if maximum==0. and minimum==1.:
        return {'D_single_max':maximum,'F_squared_min':minimum,'additive_D_upper':0.,'fidelity_D_lower':0.,
                'fidelity_D_upper':0.,'independent_measurement_P_guess':.5,'achievable_advantage':0.,'upper_advantage':0.}
    result=leakage_bounds(maximum,minimum,.5,.5,copies)
    # Exact best single-copy observable per snapshot, followed by the classical count rule.
    # The peak of a single-copy trace distance need not maximize this multi-copy attack.
    # Vectorization uses the same binomial likelihood test as Experiment 003.
    subset=np.unique(np.r_[0,len(before)-1,np.argmax(D),np.argmin(F)])
    best=max(repeated_guessing(p0[i],p1[i],copies) for i in subset)
    return {'D_single_max':maximum,'F_squared_min':minimum,**result,'independent_measurement_P_guess':best,
            'achievable_advantage':best-.5,'upper_advantage':.5*min(result['additive_D_upper'],result['fidelity_D_upper'])}
