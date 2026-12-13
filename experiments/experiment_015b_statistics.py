"""Paired disorder comparisons and grouped predictive validation."""

import numpy as np
from scipy.stats import spearmanr


FEATURES=('pilot_mean_degree','pilot_accessible_state_weight','pilot_weight_touching_Bob',
          'pilot_weight_inside_Bob','rms_energy','pilot_spectral_coherence','pilot_decoder_alignment')
TARGETS=('frozen_R_lock','frozen_T_lock','frozen_T_unlock','optimal_local_then_count_T_unlock')


def paired_interval(differences,seed=1502):
    values=np.asarray(differences)
    if not len(values):
        return None,None,None
    mean=float(values.mean())
    if len(values)==1:
        return mean,None,None
    rng=np.random.default_rng(seed)
    draws=rng.choice(values,size=(4000,len(values)),replace=True).mean(axis=1)
    a,b=np.quantile(draws,[.025,.975])
    return mean,float(a),float(b)


def pair_record(a,b,normalization,fields):
    pairs=sorted(a.keys()&b.keys())
    rows=[]
    for metric in fields:
        valid=[i for i in pairs if a[i].get(metric) is not None and b[i].get(metric) is not None]
        values=[a[i][metric]-b[i][metric] for i in valid]
        point,lo,hi=paired_interval(values)
        rows.append({'normalization':normalization,'metric':metric,'paired_seeds':len(valid),'total_seeds':len(pairs),
                     'quadratic_defined':sum(a[i].get(metric) is not None for i in pairs),
                     'SYK_defined':sum(b[i].get(metric) is not None for i in pairs),
                     'quadratic_minus_SYK_mean':point,'bootstrap_lo':lo,'bootstrap_hi':hi,
                     'quadratic_above_SYK':sum(x>1e-12 for x in values),
                     'quadratic_below_SYK':sum(x< -1e-12 for x in values)})
    return rows


def paired_results(rows,clock_rows):
    out=[]
    for profile in sorted({r['profile'] for r in rows}):
        for norm in ('native','fixed_link_rms','global_clock_only'):
            source=clock_rows if norm=='global_clock_only' else rows
            group=[r for r in source if r['profile']==profile and r['seed']!=7 and
                   (norm=='global_clock_only' or r['normalization']==norm)]
            a,b=({r['seed']:r for r in group if r['g']==g} for g in (0.,1.))
            fields=('scalar_T_lock','scalar_T_unlock','R_invariant','scalar_refit_T_unlock','scalar_refit_R_lock') if norm=='global_clock_only' else TARGETS
            out.extend({'profile':profile,**r} for r in pair_record(a,b,norm,fields))
        endpoints={}
        for g in (0.,1.):
            native={r['seed']:r for r in rows if r['profile']==profile and r['seed']!=7 and
                    r['normalization']=='native' and r['g']==g}
            matched={r['seed']:r for r in rows if r['profile']==profile and r['seed']!=7 and
                     r['normalization']=='fixed_link_rms' and r['g']==g}
            endpoints[g]={i:{k:matched[i][k]-native[i][k] if matched[i][k] is not None and native[i][k] is not None else None
                             for k in TARGETS} for i in native.keys()&matched.keys()}
        out.extend({'profile':profile,**r} for r in pair_record(endpoints[0.],endpoints[1.],'fixed_link_change',TARGETS))
    return out


def grouped_regression(feature,target,seeds):
    expected=np.empty(len(target))
    baseline=np.empty(len(target))
    for seed in np.unique(seeds):
        test=seeds==seed
        x=feature[~test]
        y=target[~test]
        mean_x=x.mean()
        mean_y=y.mean()
        variance=np.sum((x-mean_x)**2)
        slope=float(np.sum((x-mean_x)*(y-mean_y))/variance) if variance>1e-16 else 0.
        expected[test]=mean_y+slope*(feature[test]-mean_x)
        baseline[test]=mean_y
    return float(np.sqrt(np.mean((target-expected)**2))),float(np.sqrt(np.mean((target-baseline)**2)))


def predictors(rows):
    results=[]
    for profile in sorted({r['profile'] for r in rows}):
        for metric in TARGETS:
            eligible=[r for r in rows if r['profile']==profile and r['seed']!=7 and
                      (r['g']!=1. or r['normalization']=='native')]
            # Use the same rows for every feature to avoid ranking by coverage.
            data=[r for r in eligible if r[metric] is not None and all(r[k] is not None for k in FEATURES)]
            y=np.array([r[metric] for r in data])
            seeds=np.array([r['seed'] for r in data])
            if len(set(seeds))<2:
                continue
            for name in FEATURES:
                x=np.array([r[name] for r in data])
                if name not in ('pilot_mean_degree','pilot_decoder_alignment'):
                    x=np.log10(np.maximum(x,1e-18))
                error,baseline=grouped_regression(x,y,seeds)
                rho=float(spearmanr(x,y).statistic) if np.ptp(x)>1e-14 and np.ptp(y)>1e-14 else None
                results.append({'profile':profile,'target':metric,'feature':name,'rows':len(data),
                    'eligible_rows':len(eligible),'seeds':len(set(seeds)),'grouped_CV_RMSE':error,
                    'mean_baseline_RMSE':baseline,'fractional_RMSE_reduction':1.-error/baseline if baseline>0. else None,
                    'pooled_Spearman_descriptive':rho})
    return results
