"""Conditional physical channels and held-out reliability experiments."""

import numpy as np
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import expm_multiply

from experiments.experiment_018_physics import Path, engineered, transfer
from experiments.experiment_020_codes import channel_of, parameters, reliability


SEEDS = tuple(range(2001,2025))
ROBUST_LENGTHS = (8,32,64,128)
ROBUST_K = (32,128,256,257,512)
LINK_LEVELS = (.001,.005,.01,.02,.05,.10)
SCENARIOS = (
    ('links',LINK_LEVELS),('onsite',(.01,.05)),('clock',(.001,.005,.01,.02)),
    ('calibration',(.005,.02)),('preparation',(.001,.01)),('detector',(.001,.01)),
    ('particle loss',(.001,.005)),('dephasing',(.001,.005)),('parasitic',(.0001,.001,.005)),
    ('shared preparation fault',(.001,.01)),('shared detector fault',(.001,.01)),
)
GRID = np.linspace(.85,1.15,61)
NOMINAL_INDEX = 30


def dephasing(links,times,strength):
    n = len(links)+1
    h = diags((links,links),(-1,1),shape=(n,n),format='csr')
    I = eye(n,format='csr')
    diagonal = np.ones(n*n)
    diagonal[::n+1] = 0.
    G = -1j*(kron(h,I,format='csr')-kron(I,h.T,format='csr'))-strength*diags(diagonal,format='csr')
    x = np.zeros(n*n,complex)
    x[0] = 1.
    z = expm_multiply(G,x,start=times[0],stop=times[-1],num=len(times),traceA=-strength*diagonal.sum())
    probabilities = z[:,::n+1].real
    residual = max(float(np.max(abs(probabilities.sum(axis=1)-1.))),max(0.,-float(probabilities.min())))
    return np.clip(probabilities[:,-1],0.,1.),residual


def conditional(length,name,level):
    w,J = engineered(length)
    T = np.pi/(2*w)
    times = GRID*T
    ideal = transfer(times,w,length-1)
    weights = np.full(len(SEEDS),1/len(SEEDS))
    probabilities = []
    max_actual_link = 1.
    bounds = 2*J
    validation = 0.
    if name=='links':
        bounds = np.minimum(1.,2*J*(1+level))
    if name.startswith('shared'):
        return (np.stack((channel_of(ideal),channel_of(ideal,1.))),np.array([1-level,level]),T,bounds,
                max_actual_link,validation)
    if name=='particle loss':
        return channel_of(np.exp(-level*times)*ideal)[None],np.array([1.]),T,bounds,max_actual_link,validation
    if name=='dephasing':
        p,validation = dephasing(J,times,level)
        return channel_of(p)[None],np.array([1.]),T,bounds,max_actual_link,validation
    if name in ('preparation','detector'):
        return channel_of(ideal,level)[None],np.array([1.]),T,bounds,max_actual_link,validation
    max_actual_link = 0.
    for seed in SEEDS:
        rng = np.random.default_rng(np.random.SeedSequence([seed,20020]))
        edge = J.copy()
        onsite,shortcut,clock = None,0.,times
        if name=='links':
            edge *= 1+level*rng.uniform(-1.,1.,len(J))
            edge /= max(1.,2*np.max(edge))
        elif name=='onsite':
            onsite = level*rng.uniform(-1.,1.,length)
        elif name=='parasitic':
            shortcut = level*rng.uniform(-1.,1.)/2
        elif name=='clock':
            clock = times+T*level*rng.uniform(-1.,1.)
        elif name=='calibration':
            # Safe-sided systematic rate drift. The maximum link remains within budget.
            edge *= 1.-level*rng.uniform(0.,1.)
        p = (transfer(clock,w,length-1) if name=='clock' else Path(edge,onsite,shortcut).probability(clock))
        max_actual_link = max(max_actual_link,float(2*max(edge)))
        validation = max(validation,float(np.max(2*edge-bounds)))
        probabilities.append(channel_of(p))
    return np.stack(probabilities),weights,T,bounds,max_actual_link,validation


def aggregate(channels,weights,k,code,correlation,name):
    """Condition first for common disturbances. Average channels only for independent draws."""
    if correlation=='independent':
        c = np.tensordot(weights,channels,axes=1)
        p = reliability(c,k,code)
        by_draw = None
    else:
        by_draw = reliability(channels,k,code)
        p = {metric:np.tensordot(weights,v,axes=1) for metric,v in by_draw.items()}
    i = NOMINAL_INDEX
    result = {k_:float(v[i]) for k_,v in p.items()}
    marginal_good = float(weights@channels[:,i,0])
    result['symbol_union_lower'] = max(0.,1.-parameters(k,code)['n']*(1.-marginal_good))
    result['rescheduled_frozen_decoder'] = float(np.max(p['complete']))
    result['rescheduled_clock_factor'] = float(GRID[np.argmax(p['complete'])])
    oriented = channels.copy()
    if name in ('links','onsite','parasitic','calibration','preparation','detector','particle loss','dephasing'):
        # A public, static calibration can reverse rail labels when its measured
        # contrast is reversed. Dynamic clock or shared hidden fault flags are unavailable.
        reverse = oriented[:,i,1]>oriented[:,i,0]
        oriented[reverse,:,:2] = oriented[reverse,:,:2][:,:,::-1]
    calibration = (float(np.tensordot(weights,reliability(oriented[:,i],k,code)['complete'],axes=1))
                   if correlation=='shared' else
                   float(reliability(np.tensordot(weights,oriented[:,i],axes=1),k,code)['complete']))
    result['recalibrated_at_nominal'] = calibration
    if by_draw is not None:
        result['worst_tested_conditional_complete'] = float(min(by_draw['complete'][:,i]))
        if name in ('links','onsite','parasitic','calibration'):
            result['rescheduled_known_static_draw'] = float(weights@np.max(by_draw['complete'],axis=1))
    return result
