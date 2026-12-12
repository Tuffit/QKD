import unittest

import numpy as np
from scipy.optimize import minimize_scalar

from experiments.experiment_004_static import EnergyMeter, build_parts, configuration, precompute, screen_one
from experiments.experiment_006_local_observable_optimization import REFERENCES, regress
from experiments.experiment_006_measurements import JointBasis, local_terms, projection
from experiments.experiment_006_optimization import (
    Verifier, build_tape, cq_distance, cq_ensemble, get_algebra, physical_region, readout_distribution, reduced_cq,
)
from experiments.experiment_006_measurements import rotated
from experiments.experiment_006_statistics import (
    binary_errors, chernoff, covariance_solution, exact_count_errors, leakage_bounds, moments, snr, sprt, tv,
)


class StatisticsTests(unittest.TestCase):
    def test_covariance_matches_spectral_variance_and_numerical_optimum(self):
        p=np.array([.1,.4,.3,.2]); q=np.array([.25,.2,.15,.4]); x=np.array([[-1,-1],[-1,1],[1,-1],[1,1.]])
        (m,a),(n,b)=moments(p,x),moments(q,x)
        covariance=(a+b)/2
        w,value,info=covariance_solution(m-n,covariance)
        self.assertEqual(info['rank'],2)
        self.assertGreater(np.linalg.eigvalsh(covariance).min(),0.)
        self.assertAlmostEqual(w@a@w,p@(x@w-m@w)**2)
        angles=np.linspace(-np.pi,np.pi,361)
        f=lambda t:-snr(np.array([np.cos(t),np.sin(t)]),m-n,covariance)
        best=angles[np.argmin([f(t) for t in angles])]
        estimate=minimize_scalar(f,bounds=(best-.1,best+.1),method='bounded')
        self.assertAlmostEqual(-estimate.fun,value,places=10)

    def test_singular_with_and_without_deterministic_direction(self):
        cov=np.diag([1.,0.])
        _,value,info=covariance_solution(np.array([1.,0.]),cov)
        self.assertEqual(value,1.)
        self.assertEqual(info['rank'],1)
        w,value,info=covariance_solution(np.array([0.,2.]),cov)
        self.assertTrue(info['deterministic_direction'])
        self.assertTrue(np.isinf(value))
        self.assertEqual(w@cov@w,0.)

    def test_exact_probabilities_zero_support_and_likelihood(self):
        self.assertTrue(np.isinf(chernoff([1,0],[0,1])))
        self.assertEqual(binary_errors(1.,0.,30),(0.,0.))
        self.assertEqual(binary_errors(.5,.5,30),(.5,.5))
        p,q=np.array([.25,.25,.5]),np.array([.4,.3,.3])
        self.assertTrue(np.allclose(exact_count_errors(p,q,1),(.3,.5)))
        fa,fr=exact_count_errors(np.array([1.,0.,0.]),np.array([0.,.5,.5]),5)
        self.assertTrue(np.allclose([fa,fr],[0.,0.]))

    def test_sprt_tracks_truth_and_censored_trials(self):
        row=sprt([1,0],[0,1],.01,64,25,400)
        self.assertEqual(row['mean_N_honest'],1.)
        self.assertEqual(row['mean_N_crossed'],1.)
        self.assertEqual(row['false_accept'],0.)
        self.assertEqual(row['false_reject'],0.)
        self.assertGreater(row['false_accept_exact_binomial_95_CI'][1],0.)
        row=sprt([.5,.5],[.5,.5],.01,128,50,401)
        self.assertEqual(row['cap_fraction_honest'],1.)
        self.assertEqual(row['cap_fraction_crossed'],1.)

    def test_leakage_bounds(self):
        out=leakage_bounds(0.,1.,.5,.5,10**9)
        self.assertTrue(np.allclose(list(out.values()),[0.,0.,0.,.5]))
        pure=leakage_bounds(.6,.64,.8,.2,1)
        self.assertAlmostEqual(pure['fidelity_D_upper'],.6)
        self.assertAlmostEqual(pure['independent_measurement_P_guess'],.8)


class PhysicalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        n,a,ops=REFERENCES['B']
        cls.config=configuration(build_parts(n,a))
        cls.record=screen_one(cls.config.parts,ops,precompute(cls.config))
        cls.meter=JointBasis.build(cls.config.parts)
        alice=[cls.config.parts.operators[cls.record[f'A{d}']].matrix for d in range(2)]
        cls.shifted,_,cls.checks=local_terms(cls.config,cls.meter,'B',alice)
        cls.times=np.array([0.,.01,.1,.95])
        cls.tape,cls.states,_=build_tape(cls.config,cls.record,cls.meter,cls.times)

    def test_decomposition_joint_spectral_distribution_and_coarse_graining(self):
        self.assertLess(max(self.checks.values()),1e-12)
        self.assertLess(max(regress('B',self.record,self.tape,self.times).values()),1e-12)
        reference=EnergyMeter.build(self.config.H_B)
        ro=projection(self.meter.signs,self.shifted,tuple(range(len(self.meter.operators))))
        for d in range(2):
            B=self.config.parts.operators[self.record[f'B{d}']].matrix
            hs,cs=(self.tape[d][key]['p'][0].sum(axis=0) for key in ('honest','crossed'))
            self.assertLessEqual(tv(ro.apply(hs),ro.apply(cs)),tv(hs,cs)+1e-13)
            direct=sum(reference.distribution(psi)[:,0] for _,psi in rotated(self.states[d,'honest'],B,self.record[f'angle{d}']))
            np.testing.assert_allclose(reference.levels,ro.levels,atol=1e-12,rtol=0)
            np.testing.assert_allclose(direct,ro.apply(hs),atol=1e-12,rtol=0)

    def test_injective_weights_preserve_full_joint_information(self):
        labels=tuple(range(len(self.meter.operators)))
        weights=2.**np.arange(len(labels))
        ro=projection(self.meter.signs,self.shifted,labels,weights/np.linalg.norm(weights))
        self.assertEqual(len(ro.levels),len(self.meter.signs))
        for d in range(2):
            h,c=(self.tape[d][s]['p'][0].sum(axis=0) for s in ('honest','crossed'))
            self.assertAlmostEqual(tv(h,c),tv(ro.apply(h),ro.apply(c)),places=13)

    def test_accessible_cq_contractivity_and_public_decoder(self):
        ro=projection(self.meter.signs,self.shifted,(0,))
        v=Verifier('single',(ro,ro),tuple(self.record[f'angle{d}'] for d in range(2)),True)
        word=physical_region(self.config,self.record,v)
        self.assertGreater(len(word),2)
        algebra=get_algebra({},self.config,word)
        for d in range(2):
            first,second=[reduced_cq(algebra,cq_ensemble(self.states[d,name])) for name in ('honest','crossed')]
            self.assertLess(np.max(abs(sum(first.values())[0]-sum(second.values())[0])),1e-12)
            B=self.config.parts.operators[self.record[f'B{d}']].matrix
            after=[reduced_cq(algebra,cq_ensemble(rotated(self.states[d,name],B,v.angles[d]))) for name in ('honest','crossed')]
            np.testing.assert_allclose(cq_distance(*after),cq_distance(first,second),atol=1e-12,rtol=0)
            h,c=(readout_distribution(self.tape,v,d,s) for s in ('honest','crossed'))
            self.assertLessEqual(float(np.max(tv(h,c)-cq_distance(*after))),1e-12)
            self.assertEqual(v.angles[d],self.record[f'angle{d}'])

    def test_outcome_only_control_and_angle_periodicity(self):
        ro=projection(self.meter.signs,self.shifted,())
        control=Verifier('classical',(ro,ro),(0.,0.),True)
        self.assertEqual(physical_region(self.config,self.record,control),())
        for d in range(2):
            observed=readout_distribution(self.tape,control,d,'honest')
            np.testing.assert_allclose(observed,self.tape[d]['honest']['p'].sum(axis=-1),atol=1e-12,rtol=0)
            B=self.config.parts.operators[self.record[f'B{d}']].matrix
            original=rotated(self.states[d,'honest'],B,self.record[f'angle{d}'])
            shifted=rotated(self.states[d,'honest'],B,self.record[f'angle{d}']+np.pi)
            for (_,a),(_,b) in zip(original,shifted):
                np.testing.assert_allclose(a,-b,atol=1e-12,rtol=0)


if __name__=='__main__':
    unittest.main()
