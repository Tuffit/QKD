"""Numerically stable verification, covariance, and instance-budget calculations."""

from itertools import combinations, product
from math import comb

import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import gammaln, logsumexp, rel_entr, xlogy
from scipy.stats import beta, binom, norm

from experiments.experiment_003_fermionic_access import repeated_guessing


TOL = 1e-10
RANK_RTOL = 1e-11
ERROR_TARGETS = (.1, .05, .01, .001)


def probabilities(p):
    p = np.asarray(p, dtype=np.float64)
    if p.ndim != 1 or not np.isfinite(p).all() or p.min() < -TOL or abs(p.sum() - 1) > TOL:
        raise ValueError('Invalid probability vector')
    p = np.maximum(0., p)
    return p / p.sum()  # remove validated floating-point trace error; preserve exact zeros


def tv(p, q, axis=-1):
    return .5*np.sum(abs(p - q), axis=axis)


def chernoff(p, q):
    p, q = probabilities(p), probabilities(q)
    common = (p > 0) & (q > 0)
    if not np.any(common):
        return np.inf
    lp, lq = np.log(p[common]), np.log(q[common])
    def log_affinity(s):
        return float(logsumexp(s*lp + (1-s)*lq))
    value = minimize_scalar(log_affinity, bounds=(0., 1.), method='bounded', options={'xatol': 1e-7}).fun
    return max(0., -min(value, log_affinity(0.), log_affinity(1.)))


def separation(p, q, levels):
    mh, mc = p @ levels, q @ levels
    vh, vc = np.sum(p*(levels - np.expand_dims(mh, -1))**2, axis=-1), np.sum(q*(levels - np.expand_dims(mc, -1))**2, axis=-1)
    difference = abs(mh-mc)
    denominator = np.sqrt(.5*(vh+vc))
    ratio = np.divide(difference, denominator, out=np.zeros_like(denominator), where=denominator>0)
    ratio = np.where((denominator == 0) & (difference > 0), np.inf, ratio)
    return mh, mc, vh, vc, ratio


def information(p, q):
    p, q = probabilities(p), probabilities(q)
    distance = float(tv(p, q))
    return {'TV': distance, 'Chernoff': float(chernoff(p, q)), 'KL_honest_crossed': float(rel_entr(p, q).sum()),
            'KL_crossed_honest': float(rel_entr(q, p).sum()), 'P_guess': .5*(1+distance)}


def moments(prob, x):
    mean = prob @ x
    centered = x - mean
    return mean, (centered.T * prob) @ centered


def normalize(w):
    norm_w = np.linalg.norm(w)
    return w/norm_w if norm_w else w


def covariance_solution(delta, covariance):
    eigenvalues, vectors = np.linalg.eigh(covariance)
    scale = max(float(eigenvalues[-1]), np.finfo(float).tiny)
    if eigenvalues[0] < -TOL*max(1., scale):
        raise ValueError('Covariance is not positive semidefinite')
    good = eigenvalues > RANK_RTOL*scale
    components = vectors.T @ delta
    null = np.linalg.norm(components[~good])
    if null > TOL:
        w = vectors[:, ~good] @ components[~good]
        value = np.inf
    else:
        w = vectors[:, good] @ (components[good] / eigenvalues[good])
        value = float(np.sqrt(np.sum(components[good]**2/eigenvalues[good])))
    if not np.any(w):
        w = np.ones(len(delta))
    return normalize(w), value, {'covariance_eigenvalues': eigenvalues.tolist(), 'rank': int(good.sum()),
                                  'condition_positive_subspace': float(eigenvalues[-1]/eigenvalues[good][0]) if good.any() else None,
                                  'null_mean_component': float(null), 'deterministic_direction': bool(null > TOL),
                                  'covariance_symmetry_residual': float(np.max(abs(covariance-covariance.T)))}


def snr(w, delta, covariance):
    signal = abs(w @ delta)
    variance = float(w @ covariance @ w)
    return signal/np.sqrt(variance) if variance > 1e-24 else (np.inf if signal>TOL else 0.)


def restricted_solution(delta, covariance, maximum=None, nonnegative=False):
    n = len(delta)
    all_candidates = []
    for count in range(1, (maximum or n)+1):
        for indices in combinations(range(n), count):
            ix = list(indices)
            w, _, _ = covariance_solution(delta[ix], covariance[np.ix_(ix, ix)])
            if nonnegative and np.any(w < -TOL) and np.any(w > TOL):
                continue  # the optimum in this support must instead occur on its boundary
            expanded = np.zeros(n)
            expanded[ix] = abs(w) if nonnegative else w
            all_candidates.append((snr(expanded, delta, covariance), expanded))
    return max(all_candidates, key=lambda item: item[0])[1]


def common_solution(deltas, covariances, starts, nonnegative=False):
    """Deterministic multistart maximin over a unit sphere with an epigraph."""
    singles = [covariance_solution(d, cov)[1] for d, cov in zip(deltas, covariances)]
    scale = min(singles)
    score = lambda w: min(snr(w, d, c) for d, c in zip(deltas, covariances))
    best = max(starts, key=score)
    if not 0 < scale < np.inf:
        return best, float(score(best)), scale
    starts = sorted(starts, key=score, reverse=True)[:3]
    for signs in product((-1, 1), repeat=2):
        def constraints(x):
            w, z = x[:-1], x[-1]
            return [(s*(w @ d) / scale - z*np.sqrt(max(0., w @ c @ w))) / np.sqrt(max(np.trace(c), 1e-24))
                    for s,d,c in zip(signs,deltas,covariances)]
        for start in starts:
            guess = np.r_[start, min(1., score(start)/scale)]
            result = minimize(lambda x: -x[-1], guess, method='SLSQP',
                              bounds=[(0.,1.) if nonnegative else (-1.,1.)]*len(start) + [(0.,1.)],
                              constraints=[{'type':'eq','fun':lambda x: x[:-1]@x[:-1] - 1},
                                           {'type':'ineq','fun':constraints}],
                              options={'maxiter':80, 'ftol':1e-10})
            if result.success and score(result.x[:-1]) > score(best):
                best = normalize(result.x[:-1])
    return best, float(score(best)), scale


def likelihood(p, q):
    p, q = probabilities(p), probabilities(q)
    with np.errstate(divide='ignore', invalid='ignore'):
        odds = np.log(p) - np.log(q)
    return np.where((p==0)&(q==0), 0., odds)


def binary_errors(p, q, n):
    """Exact equal-prior likelihood-ratio test with fair randomization at ties."""
    if p == q:
        return .5, .5
    if p < q:
        return binary_errors(1-p, 1-q, n)
    if q == 0 and p == 1:
        return 0.,0.
    if q == 0:
        return 0., float(binom.pmf(0,n,p))
    if p == 1:
        return float(binom.pmf(n,n,q)), 0.
    yes = np.log1p((p-q)/q)
    no = np.log1p(-(p-q)/(1-q))
    threshold = -n*no/(yes-no)
    closest = int(np.rint(threshold))
    if abs(threshold-closest) < 1e-11:
        return (float(binom.sf(closest,n,q)+.5*binom.pmf(closest,n,q)),
                float(binom.cdf(closest-1,n,p)+.5*binom.pmf(closest,n,p)))
    count = int(np.ceil(threshold))
    return float(binom.sf(count-1,n,q)), float(binom.cdf(count-1,n,p))


def exact_count_errors(p, q, n, budget=50000):
    p, q = probabilities(p), probabilities(q)
    active = (p > 0) | (q > 0)
    p, q = p[active], q[active]
    if len(p) <= 1:
        return .5, .5
    if len(p) == 2:
        return binary_errors(p[0],q[0],n)
    if comb(n+len(p)-1,len(p)-1) > budget or n > 100:
        return None
    def counts(k, total):
        if k == 1:
            yield (total,)
        else:
            for i in range(total+1):
                yield from ((i,*rest) for rest in counts(k-1,total-i))
    c = np.asarray(list(counts(len(p),n)))
    multinomial = gammaln(n+1) - np.sum(gammaln(c+1),axis=1)
    lp = multinomial + np.sum(xlogy(c,p),axis=1)
    lq = multinomial + np.sum(xlogy(c,q),axis=1)
    ties = (lp==lq) | (np.isfinite(lp)&np.isfinite(lq)&np.isclose(lp,lq,atol=1e-13,rtol=0))
    accept = .5*ties + ((lp > lq) & ~ties)
    return float(np.exp(lq) @ accept),float(np.exp(lp) @ (1-accept))


def sufficient_binary(p,q,target,limit=10**12):
    if p == q:
        return None, None
    hi = 1
    while hi <= limit and max(binary_errors(p,q,hi)) > target:
        hi *= 2
    if hi > limit:
        return None,None
    lo = hi//2
    # Provides a checked feasible integer. Individual LR errors may have lattice oscillations.
    while hi-lo > 1:
        mid = (lo+hi)//2
        if max(binary_errors(p,q,mid)) <= target:
            hi = mid
        else:
            lo = mid
    return hi,binary_errors(p,q,hi)


def sample_requirements(p,q,levels,target):
    p,q = probabilities(p),probabilities(q)
    C = chernoff(p,q)
    bound = 1 if np.isinf(C) else int(np.ceil(-np.log(target)/C)) if C > 0 else None
    z = norm.isf(target)
    h,c,vh,vc,_ = separation(p,q,np.asarray(levels))
    gauss = int(np.ceil((z*(np.sqrt(vh)+np.sqrt(vc))/abs(h-c))**2)) if abs(h-c)>1e-15 else None
    rule = p > q
    ph,qh = p[rule].sum(),q[rule].sum()
    # LR positive region is itself a physically measurable binary coarse-graining.
    count, errors = sufficient_binary(float(np.clip(ph,0,1)),float(np.clip(qh,0,1)),target)
    ll = likelihood(p,q)
    normal_llr = None
    if np.isfinite(ll).all():
        means = np.array([p@ll,q@ll])
        var = np.array([p@(ll-means[0])**2,q@(ll-means[1])**2])
        if means[0]>0>means[1]:
            normal_llr = int(np.ceil(np.max(z*z*var/(means**2))))
    exact_n, exact = None,None
    if (p>0).sum() + (q>0).sum() <= 12:
        for n in (1,2,4,8,16,32,64):
            candidate = exact_count_errors(p,q,n)
            if candidate is not None and max(candidate) <= target:
                exact_n, exact = n,candidate
                break
    return {'target':target, 'TV':float(tv(p,q)), 'Chernoff':C, 'gaussian_physical_mean_N':gauss,
            'gaussian_LR_N':normal_llr, 'chernoff_sufficient_each_error_N':bound,
            'binary_LR_feasible_N':count, 'binary_false_accept':None if errors is None else errors[0],
            'binary_false_reject':None if errors is None else errors[1],
            'multinomial_exact_feasible_N_on_small_grid':exact_n,
            'multinomial_exact_errors':exact,
            'fixed_full_alphabet_errors_at_1':exact_count_errors(p,q,1),
            'fixed_full_alphabet_errors_at_8':exact_count_errors(p,q,8),
            'binary_LR_event':np.flatnonzero(rule).tolist()}


def sprt_trial(probs, increments, trials, cap, boundary, rng, block=64):
    active = np.arange(trials)
    log_weights = np.zeros(trials)
    counts = np.full(trials,cap,dtype=int)
    accepted = np.zeros(trials,dtype=bool)
    stopped = np.zeros(trials,dtype=bool)
    for start in range(0,cap,block):
        if not len(active):
            break
        width = min(block,cap-start)
        step = rng.choice(len(probs),size=(len(active),width),p=probs)
        running = log_weights[active,None] + np.cumsum(increments[step],axis=1)
        hit = np.abs(running) >= boundary
        crossed = hit.any(axis=1)
        first = np.argmax(hit[crossed],axis=1)
        ids = active[crossed]
        counts[ids] = start + first + 1
        accepted[ids] = running[crossed,first] > 0
        stopped[ids] = True
        active = active[~crossed]
        log_weights[active] = running[~crossed,-1]
    final = log_weights[active]
    accepted[active] = (final>0) | ((final==0)&(rng.random(len(active))<.5))
    return {'mean':float(counts.mean()), 'median':float(np.median(counts)), 'accepted':float(accepted.mean()),
            'cap_fraction':float((counts==cap).mean()), 'uncrossed_fraction':float((~stopped).mean())}


def sprt(p,q,alpha,trials,cap,seed):
    p,q = probabilities(p),probabilities(q)
    ll = likelihood(p,q)
    boundary = np.log((1-alpha)/alpha)
    rng = np.random.default_rng(seed)
    pilot = max(32,trials//4)
    trials_h,trials_c = [sprt_trial(dist,ll,pilot,cap,boundary,rng) for dist in (p,q)]
    factor = 1.25 if max(1-trials_h['accepted'],trials_c['accepted']) > alpha else 1.
    h,c = [sprt_trial(dist,ll,trials,cap,boundary*factor,rng) for dist in (p,q)]
    fixed = []
    for dist, is_honest in ((p,True),(q,False)):
        counts = rng.multinomial(cap,dist,size=trials)
        finite = np.isfinite(ll)
        pos,neg = (counts[:,ll==np.inf].sum(axis=1)>0, counts[:,ll==-np.inf].sum(axis=1)>0)
        running = counts[:,finite] @ ll[finite]
        decisions = (pos | ((running>0)&~neg)) | ((running==0)&~pos&~neg&(rng.random(trials)<.5))
        fixed.append(float((~decisions if is_honest else decisions).mean()))
    def interval(rate):
        k=int(round(rate*trials))
        return [float(beta.ppf(.025,k,trials-k+1)) if k else 0.,
                float(beta.ppf(.975,k+1,trials-k)) if k<trials else 1.]
    return {'target':alpha,'trials_per_hypothesis':trials,'cap':cap,'seed':seed,'boundary':float(boundary*factor),
            'pilot_boundary_factor':factor,'pilot_false_accept':trials_c['accepted'],'pilot_false_reject':1-trials_h['accepted'],
            'false_accept':c['accepted'],'false_reject':1-h['accepted'],'mean_N_honest':h['mean'],'mean_N_crossed':c['mean'],
            'median_N_honest':h['median'],'median_N_crossed':c['median'],'cap_fraction_honest':h['cap_fraction'],
            'cap_fraction_crossed':c['cap_fraction'],'uncrossed_fraction_honest':h['uncrossed_fraction'],
            'uncrossed_fraction_crossed':c['uncrossed_fraction'],'fixed_cap_false_reject':fixed[0], 'fixed_cap_false_accept':fixed[1],
            'false_accept_exact_binomial_95_CI':interval(c['accepted']), 'false_reject_exact_binomial_95_CI':interval(1-h['accepted'])}


def leakage_bounds(D,F,p0,p1,copies):
    if not (0<=D<=1+TOL and -TOL<=F<=1+TOL and copies>=1):
        raise ValueError('Invalid leakage arguments')
    F = float(np.clip(F,0,1))
    log_f = copies*np.log(F) if F else -np.inf
    return {'additive_D_upper':min(1.,copies*D), 'fidelity_D_lower':float(-np.expm1(log_f/2)),
            'fidelity_D_upper':float(np.sqrt(-np.expm1(log_f))),
            'independent_measurement_P_guess':repeated_guessing(p0,p1,copies)}
