"""Boundary interventions using the Experiment 017 instruments and tester."""

import numpy as np

from experiments.experiment_003_fermionic_access import repeated_guessing
from experiments.experiment_009_inference import positive_effect
from experiments.experiment_017_locality_bound import delta, endpoint as endpoint_017
from experiments.experiment_017_models import embed, spin_chain
from experiments.experiment_017_strategies import (
    Evolution, coherent_pair, finite_attacks, fixed_axes, one_slot, permute_boundary_first, project,
    state_pair, two_registers,
)
from experiments.experiment_018_physics import BUDGETS, HIDE, crossing, endpoint, rail_bound


def helstrom_probabilities(blocks):
    a,b = (np.stack(s) for s in zip(*blocks))
    E = np.array([positive_effect(x) for x in a-b])
    return np.clip([np.einsum('tij,tji->',r,E).real for r in (a,b)],0.,1.)


def instrument_states(chain,engine,t):
    z,x = (embed(A,chain.dims,chain.boundary) for A in fixed_axes(chain.dims[-1]))
    h,p = engine.at(t/2),engine.at(t/3)
    half,third = h@chain.initial,p@chain.initial
    single = tuple(h@v for v in project(half,z))
    branches = lambda states: [state_pair(v,chain.dims,chain.boundary) for v in states]
    yield 'single projective',branches(single)
    yield 'coherent parity probe',[coherent_pair(single,chain.dims,chain.boundary)]
    for name,choices in (('two fixed interventions',(x,x)),('two adaptive interventions',(x,z))):
        yield name,branches([p@y for q,A in zip(project(third,z),choices) for y in project(p@q,A)])
    rotation = np.cos(.71)*np.eye(len(x))-1j*np.sin(.71)*x
    yield 'midpoint unitary',branches((h@rotation@half,))


def tested(chain,links,omega,out,joint,checks,record):
    engine = Evolution.build(chain.H)
    length = chain.length
    d = length-1
    T = np.pi/(2*omega)
    exact = np.array([crossing(HIDE,b,omega,d) for b in BUDGETS])
    t = np.unique(np.r_[0.,np.linspace(0.,T,57),np.outer(np.linspace(.65,1.45,17),exact).ravel()])
    earliest = {m:None for m in BUDGETS}
    for clock in t:
        for name,blocks in instrument_states(chain,engine,clock):
            for h in (0,1):
                norm = sum(np.trace(p[h]).real for p in blocks)
                record(checks,'instrument_probability',abs(norm-1.))
            p = helstrom_probabilities(blocks)
            for copies in BUDGETS:
                g = repeated_guessing(*p,copies)
                uniform = float(delta(clock,np.ones(d),copies))
                edge = float(delta(clock,2*links,copies))
                improved = float(rail_bound(clock,links,copies))
                record(checks,'target_active_bound',2*g-1-min(uniform,edge,improved))
                if g>HIDE+1e-10 and earliest[copies] is None:
                    earliest[copies] = (clock,name,g)
                out.append(dict(model='engineered PST',length=length,clock=clock,copies=copies,strategy=name,
                    p_outcome_bit0=p[0],p_outcome_bit1=p[1],guess=g,
                    uniform_upper=.5+.5*uniform,edge_upper=.5+.5*edge,quadratic_bulk_upper=.5+.5*improved))
    if length==2:
        for clock in np.unique(np.r_[np.linspace(0.,T,21),endpoint(links,2,True)]):
            bound = float(rail_bound(clock,links,2))
            for row in two_registers(chain,engine,clock):
                record(checks,'joint_active_bound',row['trace_distance']-bound)
                joint.append(dict(length=length,copies=2,clock=clock,quadratic_bulk_upper=.5+.5*bound,
                                  guess=.5+.5*row['trace_distance'],**row))
    return earliest


def spin_sdp(out,checks,record):
    """Exact 2-level interface baseline. The target pad has dimension four."""
    for length in (2,3,4):
        chain = spin_chain(length)
        engine = Evolution.build(chain.H)
        d = length-1
        cert = endpoint_017(d,1)
        for clock in (cert/2,cert,.65):
            U,initial = permute_boundary_first(engine.at(clock/2),engine.at(clock/2)@chain.initial,chain.dims)
            r = one_slot(U,initial)
            bound = float(delta(clock,(1.,)*d))
            finite = finite_attacks(chain.dims,chain.initial,engine.at,clock)
            single = max(x['trace_distance'] for x in finite if x['strategy'] in
                         ('passive','single projective','coherent parity probe','midpoint unitary'))
            record(checks,'spin_sdp_order',max(-r['duality_gap'],r['primal_lower']-bound,single-r['dual_upper']))
            record(checks,'spin_sdp_normalization',max(r['primal_normalization'],r['process_normalization']))
            record(checks,'spin_sdp_feasibility',max(-r['primal_min_slack'],-r['dual_min_slack']))
            out.append(dict(model='uniform spin',length=length,clock=clock,slot=clock/2.,
                finite_D=single,generic_D_bound=bound,**r))
