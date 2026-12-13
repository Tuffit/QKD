"""Access ladders, passive bounds and physically valid direct effects."""

from itertools import combinations

import numpy as np

from experiments.experiment_003_fermionic_access import fidelity, norm_distance, repeated_guessing
from experiments.experiment_004_access import Algebra
from experiments.experiment_008_windows import fit_count_decision
from experiments.experiment_009_inference import conditionals, positive_effect
from experiments.experiment_012_operators import adjoint, effect_error, lift, propagator
from experiments.experiment_015_operator_growth import mask
from experiments.experiment_016_circuits import expand


def snapshot(a,b,budget):
    distance = float(norm_distance(a-b))
    E = positive_effect(a-b)
    p = probabilities(E,np.stack((a,b)))
    F = min(1.,float(fidelity(a[None],b[None])[0]))
    defect = -np.expm1(budget*np.log(F)) if F>0 else 1.
    lower = max(repeated_guessing(*p,budget),1.-.5*np.sqrt(1.-defect))
    upper = .5+.5*min(1.,budget*distance,np.sqrt(defect))
    return .5+.5*distance, lower, max(.5,min(1.,upper))


def probabilities(E,densities):
    return np.clip(np.einsum('ij,bji->b',E,densities).real,0.,1.)


def density(wave):
    return np.einsum('ib,jb->bij',wave,wave.conj())


def algebra_for(indices, n, cache):
    ix = tuple(sorted(indices))
    if ix not in cache:
        cache[ix] = Algebra.build('access ladder',ix,n//2)
    return cache[ix]


def restrict_pair(alg, wave):
    return np.array([alg.ensemble(wave[None,:,i:i+1])[0] for i in (0,1)])


def access_ladder(model, wave, budget, cache, exhaustive):
    n = len(model.majoranas)
    pad = model.regions['I'].indices
    left = tuple(range(model.config.parts.a))
    right = tuple(range(n//2,n))
    complement = tuple(sorted(set(range(n))-set(pad)))
    regions = [('encoder-first',tuple(sorted((*pad,*left[:k])))) for k in range(len(left)+1)]
    regions += [('right-first',tuple(sorted((*pad,*tuple(i for i in right if i not in pad)[:k]))))
                for k in range(1,len(right)-len(pad)+1)]
    regions += [('right + encoder',tuple(sorted((*right,*left[:k])))) for k in range(1,len(left)+1)]
    if exhaustive:
        regions += [('exhaustive small enlargements',tuple(sorted((*pad,*extra))))
                    for k in (1,2) for extra in combinations(complement,k)]
    result = []
    for route, ix in regions:
        alg = algebra_for(ix,n,cache)
        a,b = restrict_pair(alg,wave)
        one, feasible, upper = snapshot(a,b,budget)
        result.append(dict(route=route,indices=' '.join(map(str,ix)),accessible_majoranas=len(ix),
                           extra_majoranas=len(ix)-len(pad),one_copy=one,
                           budget_achievable=feasible,budget_upper=upper))
    overlap = np.clip(abs(np.vdot(*wave.T))**2,0.,1.)
    full = .5+.5*np.sqrt(1.-overlap**budget)
    result.append(dict(route='full',indices='all',accessible_majoranas=n,extra_majoranas=n-len(pad),
                       one_copy=.5+.5*np.sqrt(1.-overlap),budget_achievable=full,budget_upper=full))
    return result


def valid_effect(E):
    lo,hi = np.linalg.eigvalsh(E)[[0,-1]]
    a,b = min(0.,float(lo)),max(1.,float(hi))
    return (E-a*np.eye(len(E)))/(b-a)


def describe_effect(basis, coeff, region):
    w = abs(coeff)**2
    w[0] = 0.
    amount = w.sum()
    rel = w/amount if amount else w
    deg = np.bincount(basis.degree,weights=rel,minlength=basis.n+1)
    return dict(nonidentity_hs_weight=float(amount),odd_weight=float(deg[1::2].sum()),
                touching_pad=float(rel[(basis.words&region)!=0].sum()),
                entirely_in_pad=float(rel[(basis.words&region)==basis.words].sum()),
                **{f'degree_{i}':float(deg[i]) for i in range(1,basis.n+1)})


def native_word_scan(basis,wave,copies,reference_words):
    """Compare a reselected word with a detector supported on the seed-7 word."""
    rho = density(wave)
    contrast = basis.coefficients(rho[0]-rho[1])
    rows = []
    for degree in (2,4):
        w = int(np.argmax(np.where(basis.degree==degree,abs(contrast),-1.)))
        if degree not in reference_words:
            E = expand(basis,.5*((basis.words==0)|(basis.words==w)).astype(float))
            reference_words[degree] = (w,probabilities(E,rho))
        seed_word,seed_probs = reference_words[degree]
        for name,word in (('reselected native word',w),('seed-7 native word and decision',seed_word)):
            E = expand(basis,.5*((basis.words==0)|(basis.words==word)).astype(float))
            p = probabilities(E,rho)
            rule = None
            if name.startswith('seed-7'):
                rule = fit_count_decision(*seed_probs,copies)
            score = float(conditionals(p[:,None],copies,rule).mean()) if rule else repeated_guessing(*p,copies)
            rows.append(dict(strategy=name,word_degree=degree,success=score,
                native_word_measurements_per_copy=1,word_mask=word,
                observable_majoranas=' '.join(str(i) for i in range(basis.n) if word&(1<<i))))
    return rows


def qet_local_effect(basis, indices, rho, checks):
    """QET-style conditional rotations with both instruments inside the pad."""
    i,j,k,l = indices
    measure = basis.word((i,j))
    drive = basis.word((j,k))
    target = (np.eye(len(drive))+basis.word((k,l)))/2
    identity = np.eye(len(drive))
    projectors = ((identity+measure)/2,(identity-measure)/2)
    candidates = []
    for angle in np.linspace(0.,np.pi/2,13):
        us = [np.cos(angle)*identity-1j*s*np.sin(angle)*drive for s in (1,-1)]
        E = sum(P@adjoint(U)@target@U@P for P,U in zip(projectors,us))
        checks['qet_effect_valid'] = max(checks.get('qet_effect_valid',0.),effect_error(E))
        p = probabilities(E,rho)
        candidates.append((abs(p[0]-p[1]),E))
    return max(candidates,key=lambda x:x[0])[1]


def direct_readouts(model,basis,wave,t,T,policy,copies,checks):
    alg = model.regions['I']
    region = mask(alg.indices)
    F = lift(alg,policy.effects[0])
    U = propagator(model,T-t)
    pulled = adjoint(U)@F@U
    coeff = basis.coefficients(pulled)
    checks['clifford_roundtrip'] = max(checks.get('clifford_roundtrip',0.),
                                     float(np.max(abs(expand(basis,coeff)-pulled))))
    checks['pullback_parity'] = max(checks.get('pullback_parity',0.),
                                   float(np.max(abs(coeff[basis.degree%2==1]))))
    rho = density(wave)
    late = density(propagator(model,T-t)@wave)
    checks['pullback_probability'] = max(checks.get('pullback_probability',0.),
        float(np.max(abs(probabilities(pulled,rho)-probabilities(F,late)))))
    inside = (basis.words&region)==basis.words
    local_0,local_1 = restrict_pair(alg,wave)
    projections = [('fixed release at early time',F,8,4),
                   ('global pullback',pulled,int(np.sum(abs(coeff)>1e-12)),basis.n),
                   ('pad projection',expand(basis,coeff*inside),int(inside.sum()),4),
                   ('pad Helstrom',lift(alg,positive_effect(local_0-local_1)),8,4),
                   ('Bob-only QET-style feedback',qet_local_effect(basis,alg.indices,rho,checks),None,4)]
    D = basis.coefficients(rho[0]-rho[1])
    word_metadata = {}
    for name,selected,access_count in [('strongest pad word',inside,4),
        ('strongest global bilinear',basis.degree==2,basis.n),
        ('strongest global quartic',basis.degree==4,basis.n)]:
        w = int(np.argmax(np.where(selected&(basis.words!=0),abs(D),-1.)))
        projections.append((name,expand(basis,.5*((basis.words==0)+(basis.words==w)).astype(float)),2,access_count))
        word_metadata[name] = {'observable_majoranas':' '.join(str(i) for i in range(basis.n) if w&(1<<i)),
            'JW_Pauli_weight':int(basis.X[w]|basis.Z[w]).bit_count(),'native_word_measurements_per_copy':1}
    for name,selected,access_count in [('optimized pad pair',inside,4),
            ('optimized global pair',basis.degree<=4,basis.n)]:
        words = np.flatnonzero(selected&(basis.degree%2==0)&(basis.words!=0))
        highest = words[np.argsort(abs(D[words]))[-16:]]
        pairs = [(int(u),int(v)) for u,v in combinations(highest,2) if int(u&v).bit_count()%2]
        w,v = max(pairs,key=lambda pair: np.linalg.norm(D[list(pair)]))
        angle = -.5*np.arctan2(D[v].real,D[w].real)
        W,V = [expand(basis,(basis.words==i).astype(float)) for i in (w,v)]
        E = (np.eye(basis.d)+np.cos(2*angle)*W-np.sin(2*angle)*V)/2
        projections.append((name,E,3,access_count))
        word_metadata[name] = {'observable_majoranas':' '.join(str(i) for i in range(basis.n) if w&(1<<i)),
            'rotation_majoranas':' '.join(str(i) for i in range(basis.n) if (w^v)&(1<<i)),
            'rotation_angle':float(angle),'native_word_measurements_per_copy':1}
    for k in (2,4,6):
        selected = basis.degree<=k
        projections.append((f'degree at most {k}',expand(basis,coeff*selected),int(np.count_nonzero(abs(coeff[selected])>1e-12)),basis.n))
    for count in (4,16,64):
        words = np.argsort(abs(coeff[1:]))[-count:]+1
        keep = np.isin(basis.words,np.r_[0,words])
        projections.append((f'top {count} words',expand(basis,coeff*keep),int(keep.sum()),basis.n))
    results = []
    for name,E,terms,access_count in projections:
        E = valid_effect((E+adjoint(E))/2)
        checks['physical_effect'] = max(checks.get('physical_effect',0.),effect_error(E))
        p = probabilities(E,rho)
        if access_count==4:
            upper = .5+.5*float(norm_distance(local_0-local_1))
            checks['snapshot_contractivity'] = max(checks.get('snapshot_contractivity',0.),
                                                 max(0.,.5+.5*abs(p[0]-p[1])-upper))
        frozen = float(conditionals(p[:,None],copies,policy.rule).mean())
        results.append(dict(strategy=name,terms=terms,access_majoranas=access_count,single_copy=.5+.5*abs(p[0]-p[1]),
                            budget_refitted=repeated_guessing(*p,copies),budget_frozen=frozen,
                            p0=float(p[0]),p1=float(p[1]),**word_metadata.get(name,{})))
    return results, describe_effect(basis,coeff,region)
