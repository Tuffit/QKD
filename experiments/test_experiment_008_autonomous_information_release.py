import unittest

import numpy as np
from scipy.sparse.linalg import expm_multiply

from experiments.experiment_003_fermionic_access import fidelity, repeated_guessing
from experiments.experiment_004_static import build_parts, configuration
from experiments.experiment_006_local_observable_optimization import REFERENCES
from experiments.experiment_007_protocol import product_exact
from experiments.experiment_008_decoders import attack_probabilities, branch_guess, decoder_columns, effect_probabilities
from experiments.experiment_008_states import (
    ReleaseModel, check_evolution, cq_observation, local_effect, reduce, scaling, validated,
)
from experiments.experiment_008_windows import amplification, fit_count_decision, fixed_count_guess, independent_guess, unlocking


class ReleaseDecisionTests(unittest.TestCase):
    def test_amplified_probability_and_product_state_bounds(self):
        p,q=.55,.44
        d=abs(p-q)
        rho,sigma=np.diag([p,1-p]),np.diag([q,1-q])
        f=float(fidelity(rho[None],sigma[None])[0])
        signal={'D':np.array([d]),'F':np.array([f]),'fidelity_root_gap':np.array([1-f**.5]),
                'p0':np.array([p]),'p1':np.array([q])}
        for copies in (1,2,11,100,1000000):
            power=amplification(signal,copies)
            self.assertAlmostEqual(power['independent_P_guess'][0],repeated_guessing(p,q,copies),places=12)
            self.assertAlmostEqual(power['product_F_squared'][0],f**copies,places=12)
            if copies in (1,2):
                exact=product_exact(rho,sigma,copies)
                self.assertLessEqual(power['fidelity_D_lower'][0],exact+1e-12)
                self.assertLessEqual(.5+.5*exact,power['snapshot_P_guess_upper'][0]+1e-12)
        self.assertAlmostEqual(float(independent_guess(.5,.5,1000000)),.5)
        self.assertAlmostEqual(float(independent_guess(1.,0.,100)),1.)

    def test_requires_contiguous_late_run_and_positive_hidden_prefix(self):
        times=np.array([0.,.01,.04,.08,.1,.14,.21])
        upper=np.array([.5,.509,.52,.96,.98,.85,.96])
        outcome=unlocking(times,upper,upper,upper,.01,.05)
        self.assertTrue(outcome['qualifies'])
        self.assertEqual(outcome['T_lock'],.01)
        self.assertEqual(outcome['T_unlock'],.08)
        self.assertEqual(outcome['T_end'],.1)
        self.assertTrue(outcome['later_loss'])
        self.assertFalse(outcome['later_recurrence'])
        isolated=upper.copy()
        isolated[3]=.8
        self.assertFalse(unlocking(times,upper,isolated,upper,.01,.05)['qualifies'])

    def test_frozen_decoder_keeps_its_calibrated_bit_labels(self):
        p0,p1,copies=.8,.2,10
        frozen=fit_count_decision(p0,p1,copies)
        match=float(fixed_count_guess(p0,p1,copies,frozen))
        self.assertAlmostEqual(match,independent_guess(p0,p1,copies))
        self.assertAlmostEqual(float(fixed_count_guess(p1,p0,copies,frozen)),1-match)


class ReleasePhysicsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        n,a,words=REFERENCES['B']
        cls.model=ReleaseModel(configuration(build_parts(n,a)),words)
        cls.encs={e.name:e for e in cls.model.encodings()}
        cls.times=np.array([0.,.002,.2,1.,5.])
        cls.wave=cls.model.evolve(cls.times)

    def test_fermionic_reduction_stationarity_and_global_invariance(self):
        enc=self.encs['I_nonselective']
        checks={}
        check_evolution(self.model,enc,self.wave,self.times,self.model.describe(enc),checks)
        for algebra in self.model.regions.values():
            m=cq_observation(algebra,reduce(algebra,enc.states(self.wave)),checks)
            self.assertLess(m['D'][0],1e-12)
            self.assertGreater(m['D'][-1],1e-4)
            self.assertIn('cq_normalization',checks)
            self.assertIn('density_psd',checks)
        validated(checks)
        self.assertIn('global_distance_invariance',checks)
        self.assertIn('fermionic_reduction',checks)
        self.assertIn('ground_stationarity',checks)

    def test_opposite_rotation_overlap_depends_on_expectation(self):
        quartic=self.model.describe(self.encs['III_opposite_A0'])
        bilinear=self.model.describe(self.encs['III_opposite_A1'])
        self.assertAlmostEqual(quartic['global_overlap_squared'],quartic['analytical_overlap_squared'],places=13)
        self.assertGreater(quartic['global_overlap_squared'],.01)
        self.assertLess(bilinear['global_overlap_squared'],1e-20)
        self.assertAlmostEqual(bilinear['global_physical_D'],1.)

    def test_local_encodings_hide_and_public_transcript_is_available_at_preparation(self):
        for enc in self.encs.values():
            desc=self.model.describe(enc)
            self.assertEqual(desc['post_preparation_messages'],0)
            self.assertTrue(desc['even_local'])
            factors=enc.states(self.wave[:1])
            for algebra in self.model.regions.values():
                m=cq_observation(algebra,reduce(algebra,factors),{})
                if enc.family=='IV':
                    self.assertGreater(m['public_D'][0],.1)
                    self.assertGreaterEqual(m['D'][0]+1e-12,m['public_D'][0])
                else:
                    self.assertLess(m['D'][0],1e-12)
                    self.assertEqual(enc.public,('none',))

    def test_squared_fidelity_near_one_retains_a_resolvable_root_gap(self):
        alma=self.model.regions['I']
        p=.5+1e-9
        rho=np.diag([p,1-p,0.,0.])
        sigma=np.diag([1-p,p,0.,0.])
        states=((rho[None],),(sigma[None],))
        checks={}
        m=cq_observation(alma,states,checks)
        self.assertEqual(m['F'][0],1.)
        self.assertGreater(m['fidelity_root_gap'][0],1e-19)
        power=amplification(m,1000000)
        self.assertGreater(power['snapshot_P_guess_upper'][0],.5)
        self.assertGreaterEqual(power['snapshot_P_guess_upper'][0]+1e-10,power['independent_P_guess'][0])
        validated(checks)

    def test_fixed_decoder_and_unitary_invariance(self):
        enc=self.encs['II_unitary']
        alma=self.model.regions['III']
        factors=enc.states(self.wave)
        states=reduce(alma,factors)
        checks={}
        m=cq_observation(alma,states,checks)
        compare,frozen,_,_,word=decoder_columns(self.model,alma,states,factors,m,4,checks)
        for name,d in compare.items():
            self.assertTrue(np.all(d<=.5+.5*m['D']+1e-12))
            self.assertAlmostEqual(frozen[name][-1],d[-1])
        p=effect_probabilities(states[0][0][-1],states[1][0][-1])
        self.assertAlmostEqual(.5+.5*(p[0]-p[1]),.5+.5*m['D'][-1])
        self.assertTrue(set(word)<=set(alma.indices))
        self.assertLess(checks['fixed_rotation_invariance'],1e-12)
        validated(checks)

    def test_mixed_short_time_terms_and_decoupled_control(self):
        enc=self.encs['II_unitary']
        cfg=self.model.config
        checks={}
        first=next(x for x in scaling(self.model,enc,'B',checks) if x['access']=='I')
        self.assertEqual(first['leading_order'],2)
        self.assertGreater(first['mixed_commutators'][2],.001)
        self.assertLess(first['interaction'][2],1e-12)
        self.assertLess(checks['taylor_vs_expm'],1e-10)
        inputs=[x[0] for x in enc.states(self.model.basis)]
        decoupled=(1+cfg.eta)*cfg.parts.left+(1-cfg.eta)*cfg.parts.right
        outputs=[expm_multiply(-2j*decoupled,x) for x in inputs]
        self.assertLess(branch_guess(self.model.regions['II'],outputs),1e-12)

    def test_coherent_flag_is_a_physical_even_instrument(self):
        alma=self.model.regions['III']
        checks={}
        for name in ('II_unitary','IV_public_outcome'):
            p=attack_probabilities(self.model,alma,self.encs[name],1.,'coherent_memory',checks)
            self.assertGreater(p[0],p[1])
        lifted=local_effect(alma,alma.basis[0][1].toarray())
        np.testing.assert_allclose(lifted@lifted,np.eye(len(lifted)),atol=1e-12)
        validated(checks)


if __name__=='__main__':
    unittest.main()
