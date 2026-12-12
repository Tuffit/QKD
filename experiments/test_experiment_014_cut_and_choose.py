"""Regression tests for admission normalization, sampling and quantum witnesses."""

import unittest
from itertools import combinations

import numpy as np

from experiments.experiment_014_admission import (
    audit_count, authentic, certified_gate, classical_checks, intersection, make_batch, marginals, p_miss, pass_map,
)


class AdmissionTests(unittest.TestCase):
    def test_classical_sampling_matches_exact_enumeration(self):
        for K in range(2,8):
            for a in range(K+1):
                subsets=list(combinations(range(K),a))
                for d in range(K+1):
                    expected=sum(not any(j<d for j in s) for s in subsets)/len(subsets)
                    self.assertAlmostEqual(p_miss(K,d,a),expected,places=13)
        self.assertEqual(p_miss(9,1,3),2/3)

    def test_audit_count_preserves_honest_target_and_accepts_certain_yes(self):
        for n in (1,2,10,100,500):
            self.assertAlmostEqual(audit_count(n,.95),.95,places=12)
            self.assertEqual(audit_count(n,1.),1.)

    def test_luders_discard_on_bell_pair_retains_subnormalized_state(self):
        phi=np.array([1.,0.,0.,1.])/np.sqrt(2.)
        rho=np.outer(phi,phi)
        A=np.array([[.64,.15j],[-.15j,.12]])
        admitted=pass_map(rho,A,(0,),2,2)
        rejected=pass_map(rho,np.eye(2)-A,(0,),2,2)
        np.testing.assert_allclose(admitted,A.T/2.,atol=1e-13)
        np.testing.assert_allclose(admitted+rejected,np.eye(2)/2.,atol=1e-13)
        r=marginals(admitted,np.eye(2),np.diag([0.,1.]))
        self.assertAlmostEqual(r['joint_forced_claim']+r['joint_forced_opposite'],r['admit'])
        self.assertAlmostEqual(r['unconditional_gap'],.32)
        self.assertAlmostEqual(r['conditional_gap'],.64/.76)

    def test_pair_measurement_on_unsorted_indices(self):
        ket=np.zeros(8)
        ket[1]=1.  # |001>
        effect=np.diag([0.,0.,1.,0.])  # |10> in the audit order
        yes=pass_map(np.outer(ket,ket),effect,(2,0),2,3)
        np.testing.assert_allclose(yes,np.diag([1.,0.]))

    def test_exact_entangled_attack_in_two_dimensional_nullspace(self):
        E=np.diag([1.,0.,0.,1.])
        F=np.diag([0.,1.,1.,0.])
        V=intersection(E,F)
        self.assertEqual(V.shape,(4,2))
        psi=(np.kron(V[:,0],V[:,0])+np.kron(V[:,1],V[:,1]))/np.sqrt(2.)
        rho=np.outer(psi,psi.conj())
        for site in (0,1):
            yes=pass_map(rho,E,(site,),4,2)
            row=marginals(yes,E,F)
            self.assertAlmostEqual(row['joint_voluntary'],1.)
            self.assertAlmostEqual(row['joint_forced_opposite'],1.)

    def test_masked_digests_authenticate_bytes_without_global_link(self):
        valid=make_batch(0,(1,0,1,0))
        label_swap=make_batch(0,(1,0,1,0),opposite_labels=True)
        self.assertTrue(classical_checks(valid,(0,2))['early_retained_relation'])
        scores=classical_checks(label_swap,(0,2))
        self.assertTrue(scores['audit_digests'])
        self.assertTrue(scores['global_digest'])
        self.assertFalse(scores['early_retained_relation'])
        session,bit,labels,_=label_swap
        self.assertFalse(authentic(bit,session,0,0,1))
        self.assertFalse(authentic(labels[0],session,2,0))
        self.assertFalse(authentic(labels[0],session,1,1))

    def test_ideal_provenance_leaves_valid_source_unchanged(self):
        rho=np.diag([.96,.04])
        np.testing.assert_allclose(certified_gate(True,0,0,rho),rho)
        np.testing.assert_allclose(certified_gate(False,0,0,rho),np.zeros((2,2)))
        self.assertIsNone(marginals(certified_gate(True,1,0,rho),np.eye(2),np.eye(2))['conditional_gap'])

    def test_coupled_postselection_preserves_probability_mass(self):
        from experiments.experiment_013_keyed import Bank
        from experiments.experiment_014_cut_and_choose import (
            SUITE, T, calibrated, full_witnesses, postselection, relation_measurements,
        )
        bank=Bank('SYK')
        force=bank.force(SUITE)
        effects=calibrated(bank,SUITE,T)
        tables={k:[] for k in ('admission','controls','spectral','postselection','steering')}
        checks,archive={},{}
        relation_measurements(bank,tables,checks,archive)
        spectra=full_witnesses(bank,force,effects,tables,checks,archive,SUITE)
        postselection(bank,force,effects,spectra,tables,checks,archive)
        self.assertLess(checks['pair_instrument_normalization'],1e-10)
        self.assertIn('parity_cat_admitted',archive)
        self.assertLess(tables['steering'][0]['gap'],1e-4)


if __name__=='__main__':
    unittest.main()
