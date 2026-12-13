"""Independent checks for scale matching, classification and held-out scoring."""

import unittest

import numpy as np
from scipy.sparse import csr_matrix

from majorana_algebra import majorana_operators
from experiments.experiment_015_operator_growth import CliffordBasis, mask
from experiments.experiment_015b_dynamics import Components, centered_rms, exact_two_copy
from experiments.experiment_015b_interaction_sweep import scalar_clock
from experiments.experiment_015b_statistics import grouped_regression, paired_interval


class SweepTests(unittest.TestCase):
    def test_rms_matching_keeps_link_and_scales_intra(self):
        basis=CliffordBasis(majorana_operators(3))
        link=.2*basis.word((0,4))
        second=.3*basis.word((0,1))
        fourth=.9*basis.word((0,1,2,3))
        parts=Components(*(csr_matrix(x) for x in (link,second,fourth)))
        a=mask((0,4))
        for g in (0.,.3,1.):
            original,s=parts.mix(g,'native')
            matched,z=parts.mix(g,'fixed_link_rms')
            self.assertEqual(s,1.)
            self.assertGreater(z,0.)
            self.assertAlmostEqual(basis.coefficients(original.toarray())[a],.2)
            self.assertAlmostEqual(basis.coefficients(matched.toarray())[a],.2)
            self.assertAlmostEqual(centered_rms(matched),centered_rms(link+fourth))
        self.assertAlmostEqual(centered_rms(link+2*np.eye(8)),.2)

    def test_uniform_energy_rescale_preserves_ratio_on_mapped_interval(self):
        row={'profile':'p','seed':7,'g':0.,'copies':1000,'rms_energy':.25,
             'frozen_T_lock':1.,'frozen_T_unlock':4.,'frozen_T_end':4.8,'frozen_R_lock':.25}
        data=scalar_clock(row,.5)
        self.assertEqual(data['scalar_T_lock'],.5)
        self.assertEqual(data['scalar_T_unlock'],2.)
        self.assertEqual(data['R_invariant'],.25)
        self.assertFalse(data['mapped_window_meets_common_dwell'])

    def test_grouped_prediction_and_paired_interval(self):
        x=np.array([0.,1.,2.,3.,4.,5.])
        seed=np.repeat([1,2,3],2)
        err,base=grouped_regression(x,4.*x+2.,seed)
        self.assertLess(err,1e-12)
        self.assertGreater(base,1.)
        np.testing.assert_allclose(paired_interval([.1]*20),(.1,)*3)

    def test_exact_two_copy_commuting_optimum(self):
        a=np.diag([.8,.2])[None]
        b=np.diag([.3,.7])[None]
        independent=[.64,.16,.16,.04]
        other=[.09,.21,.21,.49]
        expected=.5+.25*np.abs(np.array(independent)-other).sum()
        self.assertAlmostEqual(exact_two_copy(((a,),(b,)),0),expected)


if __name__=='__main__':
    unittest.main()
