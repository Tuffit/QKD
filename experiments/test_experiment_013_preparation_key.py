"""Independent checks of keyed preparation and escrow verification."""

import unittest

import numpy as np

from experiments.experiment_012_operators import effect_error, trace
from experiments.experiment_013_keyed import Bank, commit, encode_opening, np_effect, product_distance, spectral_pad, verify
from experiments.experiment_013_preparation_key import calibrated, expect, force_window


class PreparationKeyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bank=Bank('SYK')

    def test_reference_release_and_conditional_key_accounting(self):
        b=self.bank
        result=force_window(b,'reference',b.force('reference'))
        self.assertAlmostEqual(result['worst_bit_time_iid_keys'],.9522998043570667,places=10)
        self.assertLessEqual(result['worst_key_bit_time'],result['worst_j_bit_time']+1e-13)
        self.assertIn(result['worst_outcome_key'],(0,1))

    def test_preparation_key_flip_and_secret_flip_preserve_pad_record(self):
        b=self.bank
        for suite in ('reference','local_keys','masked_keys'):
            methods=calibrated(b,suite,.575)
            for state,tests in methods.items():
                bit,m,j=state
                alternate=methods[bit^1,m^1,j]['direct']
                np.testing.assert_allclose(tests['direct'][1],alternate[1],atol=1e-11)
                self.assertAlmostEqual(expect(b,suite,.575,state,alternate),.95,places=8)
                self.assertLess(b.checks['pad_density'],1e-10)

    def test_fractional_force_spectrum_matches_full_matrix(self):
        q=np.diag([.14,.73])
        p=np.array([[.71,.12j],[-.12j,.22]])
        E=np.array([[.48,.17j],[-.17j,.91]])
        # Use two complete parity-mode sectors so off-diagonal entries of
        # both pad effects lie within a fixed fermionic parity sector.
        indices=[0,3]
        Pf=np.zeros((4,4),complex)
        A=np.zeros((4,4),complex)
        Pf[np.ix_(indices,indices)]=p
        A[np.ix_(indices,indices)]=E
        I=np.eye(4)
        forced=np.kron(q,Pf)+np.kron(np.eye(2)-q,I-Pf)
        expected=np.linalg.eigvalsh(np.kron(np.eye(2),A)-forced)[-1]
        value,pv,qv,u,v=spectral_pad(Pf,q,A,0)
        self.assertAlmostEqual(value,expected,places=13)
        self.assertAlmostEqual(pv-qv,expected,places=13)
        ket=np.kron(u,v)
        np.testing.assert_allclose((np.kron(np.eye(2),A)-forced)@ket,expected*ket,atol=1e-13)

    def test_np_certificate_on_near_tied_likelihood_ratios(self):
        h=np.diag([.61,.20,.19])
        x=np.diag([.60,.20,.20])
        A,lower=np_effect(h,x)
        self.assertLess(effect_error(A),1e-12)
        self.assertAlmostEqual(trace(A,h),.95,places=10)
        self.assertAlmostEqual(trace(A,x),.8+.20*(.95-.81)/.19,places=9)
        self.assertAlmostEqual(trace(A,x),lower,places=8)

    def test_product_upper_special_cases(self):
        self.assertEqual(product_distance(0.,0.,1000),0.)
        self.assertEqual(product_distance(1.,1.,1000),1.)
        self.assertAlmostEqual(product_distance(.43,.002,2),np.sqrt(1-.998**4))

    def test_salted_hash_commitment_encoding_and_no_classical_equivocation(self):
        salt=bytes(range(32))
        digest,u=commit(0,[1,2],salt)
        self.assertEqual(u,salt)
        self.assertTrue(verify(digest,0,[1,2],salt))
        self.assertFalse(verify(digest,1,[1,2],salt))
        self.assertFalse(verify(digest,0,[2,1],salt))
        self.assertFalse(verify(digest,0,[1,2],b'\0'*32))
        self.assertNotEqual(encode_opening(0,[1],salt),encode_opening(0,[0,1],salt))


if __name__=='__main__':
    unittest.main()
