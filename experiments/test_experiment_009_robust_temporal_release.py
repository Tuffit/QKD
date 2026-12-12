import unittest

import numpy as np
from scipy.sparse.linalg import expm_multiply

from experiments.experiment_007_protocol import product_exact
from experiments.experiment_008_states import coefficients, local_effect, reduce
from experiments.experiment_008_windows import amplification, independent_guess
from experiments.experiment_009_controls import comb_bounds
from experiments.experiment_009_inference import (
    HELD_OUT, TRAINING, assert_seed_split, calibrate_decoders, conditionals, effect_probs, quality,
    time_calibrated_conditionals,
)
from experiments.experiment_009_physics import (
    Recipe, certified_prefix, controlled_model, fidelity_interval_upper, global_derivative_norm, matched_hamiltonians, spectral, trajectory,
)
from experiments.experiment_009_robust_temporal_release import Study


class InferenceTests(unittest.TestCase):
    def test_temporal_ratio_and_contiguous_requirements(self):
        t=np.array([0.,.2,.4,.7,1.0,1.4,1.7,2.0,2.1])
        early=np.array([.5,.505,.508,.52,.53,.54,.56,.6,.7])
        late=np.array([.5,.5,.58,.65,.96,.7,.96,.96,.96])
        r=quality(t,early,late,.01,.05,.4,.2)
        self.assertTrue(r['feasible'])
        self.assertEqual(r['T_unlock'],1.7)
        self.assertEqual(r['T_lock'],.4)
        self.assertAlmostEqual(r['R_lock'],.4/1.7)
        self.assertAlmostEqual(r['normalized_transition'],1-.4/1.7)
        self.assertAlmostEqual(r['relative_read'],.4/1.7)
        self.assertFalse(quality(t,early,late,.01,.05,.5,0.)['feasible'])
        self.assertIsNone(quality(t,early,late,.01,.05,.4,.4)['R_lock'])

    def test_conditional_frozen_orientation_and_composite_calibration(self):
        truth=np.array([[.75,.9,.68],[.2,.1,.31]])
        optimal=time_calibrated_conditionals(truth,10)
        np.testing.assert_allclose(optimal.mean(axis=0),independent_guess(*truth,10),atol=1e-12)
        quiet=conditionals(truth,10,(5,1))
        flipped=conditionals(truth[::-1],10,(5,1))
        np.testing.assert_allclose(quiet.mean(axis=0)+flipped.mean(axis=0),1.,atol=1e-12)
        first=np.array([np.diag([.88,.12]),np.diag([.12,.88])])
        second=first[::-1].copy()
        states=((first,),(second,))
        policies=calibrate_decoders(states,1,np.arange(2))
        E,decision=policies['fixed_interval']
        actual=conditionals(effect_probs(states,E),1,decision)
        self.assertLessEqual(actual.mean(axis=0).min(),.5+1e-12)

    def test_training_seed_separation(self):
        assert_seed_split(TRAINING,HELD_OUT)
        self.assertEqual(len(TRAINING),8)
        self.assertEqual(len(HELD_OUT),20)
        with self.assertRaises(ValueError):
            assert_seed_split([7,11],[7,13])

    def test_fidelity_certificate_with_positive_spectral_floor(self):
        a=np.diag([.51,.49])
        b=np.diag([.49,.51])
        exact=product_exact(a,b,5)
        bound=fidelity_interval_upper(np.linalg.norm(a-b),[.49,.49],5)
        self.assertGreaterEqual(bound,.5+.5*exact)
        self.assertLess(bound,.54)
        self.assertEqual(fidelity_interval_upper(.1,[0.,0.],5),1.)


class PhysicsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.study=Study()
        recipe=Recipe('reference_bilinear',archive='III_opposite_A1')
        cls.model,cls.enc,cls.prop=cls.study.get('A',recipe)

    def test_noninvolution_is_normalized_and_local(self):
        model,enc,p=self.study.get('A',Recipe('commuting',('b01','b23'),(1.,1.)))
        self.assertFalse(p['generator_involution'])
        self.assertEqual(p['operator_norm'],1.)
        self.assertTrue(p['even_alice_local'])
        self.assertEqual(p['theta_signs'],[-1])
        for algebra in model.regions.values():
            pair=reduce(algebra,enc.states(model.evolve([0.])))
            np.testing.assert_allclose(pair[0][0],pair[1][0],atol=1e-12)

    def test_commutator_sign_and_convergence(self):
        model=self.model
        H=model.config.H
        inputs=self.enc.states(model.basis)
        alg=model.regions['III']
        series=coefficients(alg,inputs,H)
        a,b=(x[0] for x in inputs)
        difference=a@a.conj().T-b@b.conj().T
        nested=difference
        factors=(1, -1j, -.5)
        for k in range(3):
            np.testing.assert_allclose(series[0,k],factors[k]*alg.restriction(nested),atol=1e-12)
            nested=H@nested-(H.T@nested.T).T
        errors=[]
        for t in (.006,.003):
            p,q=(expm_multiply(-1j*t*H,k) for k in (a,b))
            true=alg.restriction(p@p.conj().T-q@q.conj().T)
            predicted=np.sum(series[0]*(t**np.arange(5))[:,None,None],axis=0)
            errors.append(np.max(abs(true-predicted)))
        self.assertLess(errors[1],errors[0]/10)
        self.assertGreater(global_derivative_norm(model,self.enc,1),0.)

    def test_continuous_product_upper_against_between_sample_values(self):
        t=np.array([0.,.01,.04,.09])
        checks={}
        prefix,rows=certified_prefix(self.model,self.enc,'I',t,10,.01,checks)
        self.assertGreaterEqual(prefix,.04)
        for row in rows:
            points=np.linspace(row['start'],row['end'],9)
            states,signal=trajectory(self.model,self.enc,'I',points,checks)
            self.assertLessEqual(signal['D'].max(),row['upper_D']+1e-11)
            actual=product_exact(states[0][0][-1],states[1][0][-1],2)
            amp=amplification(signal,2)
            self.assertLessEqual(.5+.5*actual,amp['snapshot_P_guess_upper'][-1]+1e-10)

    def test_spectral_reconstruction_and_unitary_invariance(self):
        checks={}
        times=np.array([0.,.03,.1,.5,1.])
        states,signal=trajectory(self.model,self.enc,'III',times,checks)
        alg=self.model.regions['III']
        E=alg.basis[0][1].toarray()
        V=np.eye(alg.dimension)*np.cos(.2)+1j*E*np.sin(.2)
        rotated=tuple(tuple(V@x@V.conj().T for x in bit) for bit in states)
        from experiments.experiment_008_states import cq_observation
        np.testing.assert_allclose(cq_observation(alg,rotated,checks)['D'],signal['D'],atol=1e-12)
        self.assertEqual(local_effect(alg,E).shape,(alg.padded.dimension,)*2)
        reconstructed=spectral(self.model,self.enc,'III',E,times,checks)
        self.assertEqual(len(reconstructed['curve']),len(times))
        self.assertLess(checks['spectral_reconstruction'],1e-12)

    def test_matched_resources_and_decoupled_right(self):
        models=matched_hamiltonians(self.model,'I')
        self.assertEqual(len(models),5)
        for name,H,edges in models:
            self.assertEqual(H.shape,self.model.config.H.shape)
            if name=='interacting_SYK':
                continue
            active=controlled_model(self.model,H)
            np.testing.assert_allclose(active.basis,self.model.basis)
            self.assertEqual(active.regions['I'].indices,self.model.regions['I'].indices)
            _,at_zero=trajectory(active,self.enc,'I',np.array([0.,.5]),{})
            self.assertLess(at_zero['D'][0],1e-12)
            if name=='decoupled_SYK':
                self.assertLess(at_zero['D'].max(),1e-12)
            else:
                self.assertGreater(len(edges),0)

    def test_reduced_comb_bounds_and_identity_wiring(self):
        checks={}
        out=comb_bounds(.3,checks)
        self.assertLessEqual(out['achievable_P_lower'],out['strategy_P_upper'])
        self.assertAlmostEqual(out['identity_tester_P'],.5+.5*np.sin(.3)**2,places=12)
        self.assertLess(max(checks.values()),1e-11)


if __name__=='__main__':
    unittest.main()
