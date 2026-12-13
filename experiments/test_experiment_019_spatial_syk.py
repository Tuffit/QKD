"""Matched local scales, sparse dynamics, parity and security checks."""

import unittest

import numpy as np
from scipy.linalg import expm

from experiments.experiment_018_physics import clean_channel, guessing, honest_decoding, transfer, engineered
from experiments.experiment_019_cells import (
    Spec, bond, evolve, independent_marginal, local_disorder, make_device, occupations, regions, rms, size,
)
from experiments.experiment_019_metrics import active, likelihood, sector_structure
from experiments.experiment_019_spatial_syk import check, propagation, archives


class SpatialSYKTests(unittest.TestCase):
    def test_complete_link_and_matched_onsite(self):
        for p in (2,3,4):
            self.assertAlmostEqual(max(abs(np.linalg.eigvalsh(bond(p).toarray()))),2.)
            H4,H2,H2norm,_,_ = local_disorder(p,7,0)
            self.assertAlmostEqual(rms(H4),rms(H2))
            a,b = (max(abs(np.linalg.eigvalsh(h.toarray()))) for h in (H4,H2norm))
            self.assertAlmostEqual(a,b)
            for _,r,_ in sector_structure(H4,2*p):
                self.assertAlmostEqual(r,1. if p==4 else 0.)

    def test_lambda_zero_and_signed_reductions(self):
        base = make_device(Spec('a',3,6,'none','engineered',0.))
        zero = make_device(Spec('b',3,6,'SYK','engineered',0.))
        self.assertLess(size(base.H-zero.H),1e-12)
        prep = base.initial('vacuum')
        omega,_ = engineered(3)
        t = np.linspace(0.,base.clock,11)
        wave = evolve(base.H,prep,t)
        local = regions(wave,base,(2,))
        self.assertLess(np.max(abs(local-independent_marginal(wave,3,3,(2,)))),1e-12)
        prob = occupations(local,3)
        self.assertTrue(np.allclose(honest_decoding(prob,1)['guess'],guessing(transfer(t,omega,2),1)))
        self.assertTrue(np.allclose(wave[3],expm(-1j*t[3]*base.H.toarray())@prep))
        self.assertTrue(np.allclose(regions(base.initial('filled')[None],base,(1,2))[0,0],
                                    regions(base.initial('filled')[None],base,(1,2))[0,1]))

    def test_distinct_count_rules_with_wrong_outcomes(self):
        p = clean_channel(.16,.16)
        self.assertAlmostEqual(likelihood(p,10),guessing(.16,10))
        swapped = np.array([[0.,1.,0.],[1.,0.,0.]])
        self.assertAlmostEqual(honest_decoding(swapped,1)['guess'],0.)
        self.assertAlmostEqual(likelihood(swapped,10),1.)

    def test_active_and_parasite_continuous_bounds(self):
        spec = Spec('test',2,4,'SYK','uniform',.25)
        device = make_device(spec)
        data,checks = [],{}
        active(device,device.initial('vacuum'),[0.,.06,.23,.52],'vacuum',{},data,check,checks)
        self.assertTrue(all(r['guess']<=r['rigorous_upper']+1e-9 for r in data))
        extended = make_device(Spec('test',3,6,'none','engineered',0.),7,'shortcut',.005)
        propagation(extended,'vacuum',np.linspace(0.,.4,12),checks,True)
        self.assertGreater(extended.security_clock('vacuum',worst=True)[-1],0.)

    def test_regression_of_017_and_018_archives(self):
        rows,checks = [],{}
        archives(rows,checks)
        self.assertEqual(len(rows),3)
        self.assertLess(max(checks.values()),1e-12)


if __name__=='__main__':
    unittest.main()
