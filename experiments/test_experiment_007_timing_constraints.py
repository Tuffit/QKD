import unittest

import numpy as np

from experiments.experiment_004_static import build_parts, configuration, precompute, screen_one
from experiments.experiment_006_local_observable_optimization import REFERENCES
from experiments.experiment_006_measurements import JointBasis, local_terms
from experiments.experiment_006_optimization import build_tape
from experiments.experiment_006_statistics import leakage_bounds
from experiments.experiment_007_protocol import (
    abort_tv, causal_graph, count_budget, count_rule, evaluate_count, fixed_transcript_bound,
    minimax_one_copy, product_exact, timeline, violation,
)
from experiments.experiment_007_quantum import archived, family_probabilities, hiding_bank, leakage_before, readouts, timing_map
from experiments.experiment_007_timing_constraints import attack_set, reference_validations, score


class DecisionTests(unittest.TestCase):
    def test_distinct_clocks_and_causal_challenge(self):
        early=timeline(.03,.02,.015,'early_message',measurement=.01)
        self.assertEqual(early.t_send,0.)
        self.assertLess(early.t_open,early.t_receive)
        self.assertFalse(early.causal())
        valid=timeline(.03,.018,.01,'early_message',measurement=.012)
        self.assertTrue(valid.causal())
        self.assertFalse(timeline(.03,.018,.02,'unrestricted').causal())
        self.assertFalse(timeline(.03,.018,.01,'unrestricted',deadline_margin=-.001).causal())
        _,edges=causal_graph(.01)
        can_reach={(r['source'],r['destination']):r['causally_allowed'] for r in edges}
        self.assertTrue(can_reach['challenge_B1','commit_response_A1'])
        self.assertFalse(can_reach['challenge_B1','commit_response_A2'])
        self.assertTrue(can_reach['opening_A1','verify_B2'])

    def test_count_calibration_and_abort_mass(self):
        for ph in (0.,.01,.4,.99,1.):
            rule=count_rule(ph,37,.05)
            self.assertAlmostEqual(evaluate_count(rule,37,1.,ph),.95,places=13)
            self.assertAlmostEqual(evaluate_count(rule,37,.5,.5*ph),.95*.5**37,places=20)
            self.assertEqual(evaluate_count(rule,37,0.,0.),0.)
        self.assertAlmostEqual(abort_tv(np.array([.3,.7]),np.array([.15,.35])),.5)
        copies=2_000_000
        rule=count_rule(.4,copies,.01)
        roundoff=2*np.finfo(float).eps
        self.assertAlmostEqual(evaluate_count(rule,copies,1-roundoff,.4*(1-roundoff)),.99,places=12)
        self.assertLess(evaluate_count(rule,copies,.999999,.4*.999999),.14)

    def test_same_strategy_violation_and_classical_bounds(self):
        values={'first':(.95,.04),'second':(.04,.95)}
        self.assertEqual(violation(values),0.)
        values['third']=(.95,.95)
        self.assertAlmostEqual(violation(values),.9)
        h=(np.array([.7,.3]),np.array([.3,.7]))
        self.assertAlmostEqual(minimax_one_copy(h,{'delayed':h},.05),1.9)
        decoders=[(np.array([True,False]),(6,.6)),(np.array([False,True]),(5,.7))]
        def openings(plus):
            cold=12-plus
            return (1. if cold>6 else .6 if cold==6 else 0.,1. if plus>5 else .7 if plus==5 else 0.)
        self.assertAlmostEqual(sum(fixed_transcript_bound(decoders,12)),max(sum(openings(i)) for i in range(13)))

    def test_fixed_budget_is_minimal_for_the_chosen_count(self):
        h,c,alpha=.62,.48,.05
        n=count_budget(h,c,alpha,500)
        self.assertLessEqual(evaluate_count(count_rule(h,n,alpha),n,1.,c),alpha)
        self.assertGreater(evaluate_count(count_rule(h,n-1,alpha),n-1,1.,c),alpha)
        self.assertIsNone(count_budget(h,c,alpha,n-1))
        self.assertIsNone(count_budget(h,h,alpha,1000))

    def test_exact_product_distance_bracketed_by_bounds(self):
        first,second=np.diag([.8,.2]),np.diag([.5,.5])
        fidelity=(np.sqrt(.8*.5)+np.sqrt(.2*.5))**2
        exact=product_exact(first,second,2)
        bounds=leakage_bounds(.3,fidelity,.8,.5,2)
        self.assertAlmostEqual(exact,.39)
        self.assertAlmostEqual(bounds['independent_measurement_P_guess'],.5+.5*exact)
        self.assertLessEqual(bounds['fidelity_D_lower'],exact)
        self.assertLessEqual(exact,min(bounds['additive_D_upper'],bounds['fidelity_D_upper']))
        self.assertIsNone(product_exact(first,second,9))


class PhysicalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        n,a,names=REFERENCES['B']
        cls.config=configuration(build_parts(n,a))
        cls.record=screen_one(cls.config.parts,names,precompute(cls.config))
        cls.meter=JointBasis.build(cls.config.parts)
        alice=tuple(cls.config.parts.operators[cls.record[f'A{d}']].matrix for d in range(2))
        cls.shifted,_,_=local_terms(cls.config,cls.meter,'B',alice)
        cls.verifiers=readouts('B',cls.config,cls.meter,cls.shifted,*archived())
        cls.times=[0.,.002,.008,.01]
        cls.tape,cls.states,_=build_tape(cls.config,cls.record,cls.meter,np.asarray(cls.times))

    def test_archive_stationarity_and_zero_qet(self):
        residuals={}
        reference_validations('B',self.config,self.record,self.meter,self.shifted,self.verifiers,residuals)
        self.assertLess(max(residuals.values()),1e-10)
        self.assertIn('zero_QET_energy_no_signal',residuals)
        self.assertIn('unrestricted_zero_delay_attack',residuals)

    def test_late_and_coherent_openings_and_postselection(self):
        angles=tuple(self.record[f'angle{d}'] for d in range(2))
        data=family_probabilities(self.config,self.record,self.meter,self.tape,self.states,self.times,0.,0.,angles,self.verifiers)
        for h,_,fam in data['joint_plus_m']:
            np.testing.assert_allclose(h,fam['late_local'],atol=1e-10)
            np.testing.assert_allclose(h,fam['coherent_erase_choose'],atol=1e-10)
            self.assertLess(fam['early_fabricated_selective_abort_plus'].sum(),1.)
        h,c=(tuple(row[i] for row in data['joint_plus_m']) for i in range(2))
        for mode in ('unrestricted','certified_private_basis'):
            policies=attack_set('joint_plus_m',data['joint_plus_m'],mode)
            answer=score(h,c,policies,3,.05,mode,'joint_plus_m')
            if mode=='unrestricted':
                self.assertGreaterEqual(answer['binding'],.9-1e-10)
            else:
                self.assertEqual(answer['binding'],0.)

    def test_finite_wait_map_and_transcript_leakage(self):
        points=[(0.,0.,'test'),(0.,.01,'test'),(.01,.01,'test'),(.02,.01,'test')]
        checks={}
        rows=timing_map('B',self.config,self.record,self.meter,self.shifted,points,checks)
        for d in range(2):
            records={(r['Jt_A'],r['Jt_B']):r for r in rows if r['declared_bit']==d}
            self.assertFalse(records[.02,.01]['causal'])
            np.testing.assert_allclose(records[0.,0.]['honest_joint_m_pair_signs'],
                                       records[.01,.01]['delayed_joint_m_pair_signs'],atol=1e-10)
            self.assertAlmostEqual(records[0.,.01]['TV_energy'],0.)
        times=np.asarray(self.times)
        bank,_=hiding_bank('B',self.config,self.record,self.verifiers,times,checks)
        no_message=leakage_before(bank['outcome_only'],times,.008,None,100)
        with_message=leakage_before(bank['outcome_only'],times,.008,.002,100)
        self.assertEqual(no_message['upper_advantage'],0.)
        self.assertGreater(with_message['achievable_advantage'],0.)
        self.assertLess(max(checks.values()),1e-10)


if __name__=='__main__':
    unittest.main()
