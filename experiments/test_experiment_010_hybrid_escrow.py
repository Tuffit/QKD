import unittest
from itertools import product

import numpy as np

from experiments.experiment_003_fermionic_access import norm_distance
from experiments.experiment_009_physics import controlled_model, matched_hamiltonians
from experiments.experiment_010_hybrid_escrow import (
    DEMO, REFERENCE, delayed_choice, likelihood_effect, mask_metrics, message_secret, optimal_outcome,
    parity_signal, qet_model, voluntary,
)


class EncodingTests(unittest.TestCase):
    def test_recovery_in_both_paths_and_pad_substitution(self):
        for secret,m,pad in product((0,1),repeat=3):
            mask=secret^m^pad
            self.assertEqual(message_secret(mask,m,pad),secret)
            self.assertEqual(message_secret(mask,m,pad^1),secret^1)
            only=secret^m
            self.assertEqual(message_secret(only,m),secret)

    def test_weighted_helstrom_includes_classical_bias(self):
        first=.8*np.diag([.25,.75])
        second=.2*np.diag([.25,.75])
        self.assertAlmostEqual(float(optimal_outcome(first,second)),.8)
        self.assertAlmostEqual(float(optimal_outcome(np.diag([.4,0.]),np.diag([0.,.6]))),1.)

    def test_binary_parity_distance_and_public_mask_blocks(self):
        first=np.diag([.43,.17]); second=np.diag([.03,.37])
        state0=np.diag([.85,.15]); state1=np.diag([.25,.75])
        b0=np.kron(first,state0)/2+np.kron(second,state1)/2
        b1=np.kron(first,state1)/2+np.kron(second,state0)/2
        # Interchanging the public c block has the opposite signed difference.
        self.assertAlmostEqual(2*norm_distance(b0-b1),2*norm_distance(first-second)*norm_distance(state0-state1))
        test=parity_signal({'D':np.asarray([2*norm_distance(first-second)])},
                           {'D':np.asarray([norm_distance(state0-state1)]),'F':np.ones(1),'fidelity_root_gap':np.zeros(1)})
        self.assertAlmostEqual(test['p0'][0],.5+norm_distance(b0-b1))

    def test_verifier_does_not_confuse_equal_energy_with_equal_states(self):
        probs=np.array([.2,.3,.5])
        same=likelihood_effect(probs,probs)
        self.assertAlmostEqual(same@probs,.95)
        distinct=likelihood_effect(np.array([1.,0.]),np.array([0.,1.]))
        self.assertAlmostEqual(distinct[0],.95)
        self.assertEqual(distinct[1],0.)

    def test_fractional_threshold_does_not_admit_roundoff_bins(self):
        genuine=np.array([.8423889559955109,.012956922055907734,.006280248021047399,.1383738739275341,1e-30])
        switched=np.array([2.4e-28,7e-32,1.6e-31,8e-29,1.])
        weights=likelihood_effect(genuine,switched)
        self.assertAlmostEqual(float(weights@genuine),.95)
        self.assertLess(weights@switched,1e-20)


class PhysicalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model,cls.enc,cls.P,cls.B,cls.theta,cls.config=qet_model(DEMO)

    def test_no_signalling_with_large_conditional_leakage(self):
        checks={}
        signal,_=mask_metrics(self.model.regions['II'],self.model.evolve([0.,.5]),self.model.config.ground,checks)
        self.assertGreater(signal['p0'][0],.98)
        self.assertLess(checks['no_signalling_at_preparation'],1e-12)

    def test_decoupled_full_right_preserves_conditional_resource(self):
        H=dict((a,b) for a,b,_ in matched_hamiltonians(self.model,'I'))['decoupled_SYK']
        test=controlled_model(self.model,H)
        times=[0.,.1,2.,4.]
        signal,_=mask_metrics(test.regions['II'],test.evolve(times),self.model.config.ground,{})
        np.testing.assert_allclose(signal['D'],signal['D'][0],atol=1e-12)

    def test_same_strategy_and_coherent_reversal(self):
        checks={}
        energy,decoders=voluntary('demo',self.model,self.enc,self.B,self.theta,[0.],checks)
        rows=delayed_choice('demo',self.model,self.enc,self.P,self.B,decoders,[0.],[0.,1.],checks)
        row=next(x for x in rows if x['policy']=='stationary_defer_measurement_always_announce' and x['forced_Jt']==0.)
        expected=max(0.,row['voluntary_accept_0']+row['voluntary_accept_1']-1.)
        self.assertAlmostEqual(row['tested_binding_violation'],expected)
        honest=next(x for x in rows if x['policy']=='early_measure_adaptive_announcement' and x['forced_Jt']==0.)
        for field in ('voluntary_accept_0','voluntary_accept_1','counterfactual_force_support_0','counterfactual_force_support_1'):
            self.assertAlmostEqual(row[field],honest[field])
        self.assertLess(checks['coherent_preparation_reversal'],1e-12)
        self.assertAlmostEqual(row['counterfactual_force_sum'],1.)
        blind=next(x for x in energy if x['verifier']=='blind_pi_over_8')
        self.assertLess(blind['work_mean'],0.)

    def test_positive_work_control_separate_from_energy_verification(self):
        model,enc,_,B,theta,_=qet_model(REFERENCE)
        results,_=voluntary('reference',model,enc,B,theta,[0.],{})
        feedback=[r for r in results if r['verifier']=='feedback']
        self.assertGreater(feedback[0]['work_mean'],0.)
        self.assertAlmostEqual(feedback[0]['honest_acceptance'],.95)


if __name__=='__main__':
    unittest.main()
