"""Independent many-body, certificate and readout checks."""

import unittest

import numpy as np
from scipy.linalg import expm

from experiments.experiment_017_locality_bound import delta, endpoint as endpoint_017, perturbation_bound
from experiments.experiment_017_models import distance, spectral_norm, validate_fermion_marginal
from experiments.experiment_017_strategies import Evolution, finite_attacks
from experiments.experiment_018_physics import (
    Path, car_error, clean_channel, crossing, endpoint, engineered, guessing, honest_decoding,
    occupation, physical_chain, rail_bound, transfer,
)
from experiments.experiment_018_robustness import capture, onsite_states


class PerfectTransferTests(unittest.TestCase):
    def test_full_operator_norm_and_encoding(self):
        _,J = engineered(4)
        c = physical_chain(J)
        self.assertLess(car_error(8),1e-12)
        self.assertAlmostEqual(distance(c.marginals(c.initial,(1,2,3))),0.)
        self.assertAlmostEqual(max(spectral_norm(v) for v in c.links),1.)
        for v,j in zip(c.links,J):
            self.assertAlmostEqual(spectral_norm(v),2*j)
        self.assertEqual(int(np.flatnonzero(c.initial[:,0])[0]).bit_count()%2,1)
        self.assertEqual(int(np.flatnonzero(c.initial[:,1])[0]).bit_count()%2,1)

    def test_independent_pst_and_raw_outcomes(self):
        w,J = engineered(3)
        c = physical_chain(J)
        path = Path(J)
        for t in (.27,1.4,np.pi/(2*w)):
            p = transfer(t,w,2)
            wave = expm(-1j*t*c.H)@c.initial
            r = c.marginals(wave)
            self.assertAlmostEqual(distance(r),p)
            self.assertAlmostEqual(path.probability(t),p)
            self.assertLess(validate_fermion_marginal(c,wave,c.boundary),1e-12)
            result = honest_decoding(occupation(r),7)
            self.assertAlmostEqual(result['guess'],guessing(p,7))
            self.assertAlmostEqual(result['conditional_correct'],1.)
            self.assertAlmostEqual(result['unconditional_correct'],result['conclusive'])

    def test_thresholds_and_stability(self):
        w,J = engineered(64)
        for m in (1,10,1000,100000):
            for q in (.51,.95):
                clock = crossing(q,m,w,63)
                self.assertAlmostEqual(float(guessing(transfer(clock,w,63),m)),q,places=10)
            self.assertAlmostEqual(float(delta(endpoint_017(63,m),np.ones(63),m)),.02)
            self.assertAlmostEqual(float(delta(endpoint(2*J,m),2*J,m)),.02)
            self.assertAlmostEqual(float(rail_bound(endpoint(J,m,True),J,m)),.02)
        stats = honest_decoding(clean_channel(1e-12,1e-12),100000)
        self.assertAlmostEqual(float(stats['guess']),.50000005,places=12)

    def test_active_and_parasite_certificate(self):
        _,J = engineered(3)
        c = physical_chain(J)
        e = Evolution.build(c.H)
        for t in (.1,.3,.6):
            values = finite_attacks(c.dims,c.initial,e.at,t)
            self.assertLessEqual(max(x['trace_distance'] for x in values),rail_bound(t,J)+1e-10)
            p = Path(J,shortcut=.005).probability(t)
            self.assertLessEqual(float(p),float(perturbation_bound(t,rail_bound(t,J),.01))+1e-10)

    def test_onsite_reduction_and_capture(self):
        _,J = engineered(4)
        t = 1.6
        rho = onsite_states(J,np.zeros((4,2,2)),[t])[0]
        self.assertAlmostEqual(distance(rho),Path(J).probability(t))
        out,errors = [],[]
        capture(4,out,{},lambda _,key,error:errors.append(error))
        ideal = [r for r in out if r['offset_fraction']==0.]
        self.assertLess(max(errors),1e-12)
        self.assertTrue(all(abs(r['fixed_capture']-1)<1e-12 for r in ideal))
        self.assertLess(min(r['evolving'] for r in ideal),.51)


if __name__=='__main__':
    unittest.main()
