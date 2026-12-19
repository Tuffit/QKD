"""Systematic syndrome code, conditional channel reconstruction and dephasing errata."""
from collections import Counter, defaultdict
from decimal import Decimal as D, localcontext
from functools import lru_cache
from itertools import product
from math import comb, fsum
import numpy as np
from scipy.linalg import eigh
from experiments.experiment_023b_physics import CODES, high_precision, reliable, T


@lru_cache(None)
def enumerate_block(width):
    # Columns of a binary parity check in systematic order, using four-bit integers.
    columns = (14,13,11,7)[:width]+(8,4,2,1)
    n = len(columns)
    def syndrome(word):
        value = 0
        for bit,column in zip(word,columns):
            if bit:
                value ^= column
        return value
    words = [w for w in product((0,1),repeat=n) if syndrome(w)==0]
    weights = [sum(w) for w in words[1:]]
    minimum = min(weights)
    if len(words)!=2**width or len({w[:width] for w in words})!=2**width:
        raise AssertionError('Invalid systematic projection')
    counts = Counter()
    for obs in product((0,1,-1),repeat=n):
        s = obs.count(-1)
        candidates = [word for word in words if
                      2*sum(v!=-1 and v!=b for v,b in zip(obs,word))+s<minimum]
        if len(candidates)>1:
            raise AssertionError('Overlapping error and erasure balls')
        category = 2 if not candidates else int(any(candidates[0]))
        if 2*obs.count(1)+s<minimum and category!=0:
            raise AssertionError('A correctable observation failed')
        counts[category,obs.count(0),obs.count(1),s] += 1
    return counts,dict(width=width,length=n,dimension=len(words).bit_length()-1,
                       minimum=minimum,diameter=max(weights),observations=3**n)


def block_law(width,channel):
    c,b,s = channel
    terms = [[],[],[]]
    for (status,i,j,k),multiplicity in enumerate_block(width)[0].items():
        terms[status].append(multiplicity*c**i*b**j*s**k)
    return tuple(fsum(x) for x in terms)


def combine(groups):
    good,wrong,fail = 1.,0.,0.
    for (g,w,f),n in groups:
        for _ in range(n):
            good,wrong,fail = good*g,wrong*(g+w)+good*w,fail+(good+wrong)*f
    return good,wrong,fail


def whole(code,channel):
    if code=='uncoded':
        return combine([(channel,257)])
    return combine([(block_law(4,channel),64),(block_law(1,channel),1)])


def disorder(seed):
    # Recover frozen inputs with the archived seed and diagonalize a fresh dense path.
    rng = np.random.default_rng([seed,20020])
    j = np.arange(1,64)
    edges = np.sqrt(j*(64-j))/64*(1+.01*rng.uniform(-1,1,63))
    edges /= max(1.,2*max(edges))
    e,V = eigh(np.diag(edges,1)+np.diag(edges,-1),driver='evd')
    p = abs((V[-1]*V[0])@np.exp(-1j*T*e))**2
    return float(p),0.,1.-float(p)


def channels(data,check,read):
    for width in range(1,5):
        data['blocks'].append(enumerate_block(width)[1])
    full,tail = [enumerate_block(w)[1] for w in (4,1)]
    dimensions = {'uncoded':(257,257),'hamming4':tuple(64*full[x]+tail[x] for x in ('length','diameter'))}
    draws = []
    for r in read('020_channel_draws'):
        if (r['length'],r['scenario'],float(r['level']))!=('64','links',.01):
            continue
        seed = int(r['draw'])
        law = disorder(seed)
        expected = [float(r[x]) for x in ('P0_given_0','P1_given_0','erasure')]
        check('conditional_channel',max(abs(v-u) for v,u in zip(expected,law)))
        c,b,s = law
        draws.append((float(r['weight']),law))
        G = block_law(4,law)[0]
        exact = reliable('hamming4',c)
        check('binomial_decoder',abs(exact-whole('hamming4',law)[0]))
        data['disorder'].append(dict(seed=seed,weight=r['weight'],correct=c,wrong=b,erasure=s,
            uncoded=c**257,hamming4=exact,full_blocks_only=G**64,padded_full_520=G**65,
            unprotected_last_513=G**64*c,shortening_gain_vs_padded=exact-G**65,
            shortening_gain_vs_raw=exact-G**64*c,shortened_tail_success=block_law(1,law)[0]))
    check('draws',abs(len(draws)-24)+abs(fsum(w for w,_ in draws)-1))
    archive = {(r['scenario'],r['code'],r['correlation']):r for r in read('020_robust')
               if r['length']=='64' and r['k']=='257' and float(r['level'])==.01}
    for name,model,shared in (
            ('A erasures',[(1.,(.99,0.,.01))],False),
            ('B flips',[(1.,(.99,.01,0.))],False),
            ('C mixed',[(1.,(.99,.005,.005))],False),
            ('D shared links',draws,True),('E independent links',draws,False),
            ('F common inversion',[(.99,(1.,0.,0.)),(.01,(0.,1.,0.))],True)):
        means = tuple(fsum(w*x[i] for w,x in model) for i in range(3))
        stats = {}
        for i,var in enumerate(('correct','wrong','erasure')):
            stats[var+'_mean'] = means[i]
            stats[var+'_min'] = min(x[i] for _,x in model)
            stats[var+'_max'] = max(x[i] for _,x in model)
        for code in CODES:
            outcomes = [(w,whole(code,law)) for w,law in model]
            conditional = [fsum(w*y[i] for w,y in outcomes) for i in range(3)]
            marginal = whole(code,means)
            result = conditional if shared else marginal
            check('channel_mass',abs(fsum(result)-1.))
            if name[0] in 'BDEF':
                scenario = {'B':'detector','D':'links','E':'links','F':'shared detector fault'}[name[0]]
                ref = archive[scenario,code,'shared' if shared else 'independent']
                for key,v in zip(('complete','undetected','failure'),result):
                    check('020_recovery',abs(float(ref[key])-v))
            data['channels'].append(dict(channel=name,code=code,**stats,
                complete=result[0],undetected=result[1],declared_failure=result[2],
                decode_before_average=conditional[0],average_before_decode=marginal[0]))
    return dimensions


def dephasing_decimal(rate,digits=55):
    """L=8. Rephase rho[j,k] by i**(j-k) so its generator is real and sparse."""
    with localcontext() as ctx:
        ctx.prec = digits
        gamma = D(rate)
        edges = [D(j*(8-j)).sqrt()/8 for j in range(9)]
        dt = high_precision(1)[1]/1600
        # Real nearest-neighbor couplings on the two density indices.
        stencil = []
        for j,k in product(range(8),repeat=2):
            terms = []
            q = 8*j+k
            for idx,stride in ((j,8),(k,1)):
                if idx:
                    terms.append((q-stride,edges[idx]*dt))
                if idx<7:
                    terms.append((q+stride,-edges[idx+1]*dt))
            if j!=k:
                terms.append((q,-gamma*dt))
            stencil.append(terms)
        v = [D(1)]+[D(0)]*63
        curve = []
        for tick in range(1,231):
            term = v
            for m in range(1,100):
                term = [sum(c*term[i] for i,c in entries)/m for entries in stencil]
                v = [x+y for x,y in zip(v,term)]
                if max(map(abs,term))<D(10)**(3-digits):
                    break
            else:
                raise ArithmeticError('Exponential series failed to settle')
            if tick>=170:
                curve.append(v[-1])
        return curve


def erasure_metrics(code,k,p):
    # Only the declared erasure rule is needed for the phase-noise channel.
    one = D(1)
    if code.startswith('repeat') or code=='uncoded':
        r = 1 if code=='uncoded' else int(code[-1])
        groups = [(r,one-(one-p)**r,k)]
    else:
        width,extra,limit = (4,4,3) if code=='hamming4' else (8,1,1)
        groups = []
        for m,count in ((width,k//width),(k%width,int(k%width!=0))):
            if count:
                n = m+extra
                success = sum(comb(n,s)*(one-p)**s*p**(n-s) for s in range(limit+1))
                groups.append((n,success,count))
    good = one
    for _,value,count in groups:
        good *= value**count
    return dict(complete=good,failure=one-good,undetected=D(0),
                union_lower=max(D(0),one-sum((one-g)*c for _,g,c in groups)),
                symbol_union_lower=max(D(0),one-(one-p)*sum(n*c for n,_,c in groups)))


def corrections(data,check,read):
    """Trace each discrepant field through its physical channel and decoder."""
    audit = {(r['source'],r['case'],r['metric']):r for r in read('023_independent_reproduction')
             if r['absolute_pass']=='False'}
    covered = set()
    grid_ref = read('023_dephasing_grid')
    def add(source,case,key,original,new,via_original,reason):
        old = D(original)
        diff = abs(new-old)
        id_ = (source,case,key)
        if id_ in audit:
            check('023_discrepancy_reference',abs(float(new)-float(audit[id_]['reference'])))
            check('023_original',abs(float(old)-float(audit[id_]['archived'])))
            covered.add(id_)
        residual = abs(old-via_original) if via_original is not None else None
        if residual is not None:
            check('phase_propagation',float(residual))
        data['phase_corrections'].append(dict(source=source,affected_configuration=case,metric=key,
            original_value=old,corrected_value=new,absolute_difference=diff,
            relative_difference=diff/abs(new) if new else (0 if not old else 'undefined'),
            flagged_in_023=id_ in audit,old_input_reconstruction_error=residual,correction_reason=reason))
    with localcontext() as ctx:
        ctx.prec = 60
        for rate in ('0.001','0.005'):
            curve = dephasing_decimal(rate)
            coarse = dephasing_decimal(rate,35)
            prior = [x for x in grid_ref if x['rate']==rate]
            for i,(p,q,r) in enumerate(zip(curve,coarse,prior,strict=True)):
                check('decimal_repeat',float(abs(p-q)))
                check('023_dense',abs(float(p)-float(r['dense'])))
                data['phase_grid'].append(dict(rate=rate,step=i+170,fraction=D(i+170)/200,
                    corrected=p,precision_difference=abs(p-q),old_grid=r['archived_routine_replay'],
                    absolute_difference=abs(p-D(r['archived_routine_replay']))))
            p = curve[30]
            peak = max(curve)
            raw = next(r for r in read('020_channel_draws') if r['scenario']=='dephasing' and r['level']==rate)
            pold = D(raw['P0_given_0'])
            for field,v in [('P0_given_0',p),('P1_given_1',p),('erasure',1-p)]:
                add('020_channel_draws',f'L8 dephasing {rate} draw 0',field,raw[field],v,None,
                    'From-zero generator evolution for the terminal population' if field!='erasure'
                    else 'Complement of corrected terminal population')
            rankings = defaultdict(list)
            for r in read('020_robust'):
                if r['scenario']!='dephasing' or r['level']!=rate:
                    continue
                code,k,mode = r['code'],int(r['k']),r['correlation']
                case = f'L8 dephasing {rate} k{k} {code} {mode}'
                corrected = erasure_metrics(code,k,p)
                old_law = erasure_metrics(code,k,pold)
                rankings[k,mode].append((code,D(r['complete']),corrected['complete']))
                for metrics in (corrected,old_law):
                    metrics['recalibrated_at_nominal'] = metrics['complete']
                    if mode=='shared':
                        metrics['worst_tested_conditional_complete'] = metrics['complete']
                corrected['rescheduled_frozen_decoder'] = erasure_metrics(code,k,peak)['complete']
                corrected['rescheduled_clock_factor'] = D(170+curve.index(peak))/200
                for key,v in corrected.items():
                    if key.startswith('rescheduled'):
                        reason = 'Re-evaluate all 61 transfer clocks for a monotone erasure decoder'
                    elif key=='undetected':
                        reason = 'Control, pure erasures cannot decode to a wrong word'
                    else:
                        reason = 'Propagate terminal erasure through '+code+' at fixed decoder and clock'
                    add('020_robust',case,key,r[key],v,old_law.get(key),reason)
            for (k,mode),items in rankings.items():
                order = lambda i: [x[0] for x in sorted(items,key=lambda item:-item[i])]
                before,after = order(1),order(2)
                data['phase_rankings'].append(dict(rate=rate,k=k,correlation=mode,
                    old_order=' > '.join(before),new_order=' > '.join(after),changed=before!=after))
    check('unexplained_023_flags',len(set(audit)-covered))
    check('audit_inventory',abs(len(covered)-222))
