import unittest

import numpy as np

from experiments.experiment_011_escrow_consistency import (
    FILES, Meter, authorized_pad, display_secret, force_pair, opening, reproduction,
)
from experiments.experiment_011_physics import M, PhysicalModel
from experiments.experiment_011_verification import (
    P,Q,accepted_trial,classical_minimax,consistency,majority,pedersen_commit,pedersen_verify,probability,quantum_np,
)


class VerificationTests(unittest.TestCase):
    def test_exact_quantum_hypothesis_sdp(self):
        v=np.array([1.,0.]);w=np.array([1.,1.])/np.sqrt(2)
        true=(np.outer(v,v),);other=(np.outer(w,w),)
        effect,lower=quantum_np(true,other)
        self.assertAlmostEqual(probability(effect,true),.95,places=11)
        self.assertAlmostEqual(probability(effect,other),lower,places=10)
        self.assertAlmostEqual(probability(effect,other),.5-np.sqrt(.95*.05),places=10)
        same,lower=quantum_np(true,true)
        self.assertAlmostEqual(probability(same,true),.95)
        self.assertAlmostEqual(lower,.95)

    def test_minimax_includes_abort_as_no_acceptance(self):
        h=np.array([.5,.5])
        effect,optimum=classical_minimax(h,(np.array([1.,0.]),np.array([0.,1.]),np.array([.05,0.])))
        np.testing.assert_allclose(effect,[.95,.95],atol=1e-12)
        self.assertAlmostEqual(optimum,.95)
        self.assertAlmostEqual(accepted_trial(.95,.475,.5,1),.475)
        self.assertLess(accepted_trial(.95,.475,.5,1000),1e-100)

    def test_branch_marginals_and_declared_mask(self):
        self.assertEqual(display_secret(1,0),1)
        self.assertEqual(display_secret(1,1),0)
        self.assertAlmostEqual(float(majority(.5,M)),.5)
        self.assertLess(float(majority(.4,M)),.01)
        out=consistency((.95,0.),(.048,.952,0.))
        self.assertEqual(out['binding_violation'],0.)
        self.assertAlmostEqual(out['inconsistency_gap'],.902)
        self.assertAlmostEqual(out['forced_opposite_witness'],.902)
        blocked=consistency((0.,0.),(0.,0.,1.))
        self.assertEqual(blocked['forced_opposite_witness'],0.)

    def test_external_binding_needs_correct_physical_encoding(self):
        self.assertEqual(P.bit_length(),2048)
        c,u=pedersen_commit(0)
        self.assertTrue(0<=u<Q and pedersen_verify(c,0,u))
        self.assertFalse(pedersen_verify(c,1,u))
        self.assertFalse(pedersen_verify(c,0,Q))
        self.assertTrue(authorized_pad(0,0,0))
        self.assertFalse(authorized_pad(0,0,1))


class PhysicsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model=PhysicalModel('SYK',{})

    def test_reproduces_archived_pad_window_and_attacks(self):
        table={name:[] for name in FILES}
        reproduction(self.model,table)
        row=table['reproduction'][0]
        self.assertAlmostEqual(row['T_lock'],.575)
        self.assertAlmostEqual(row['T_unlock'],4.475)
        self.assertAlmostEqual(row['T_end'],5.575)
        self.assertAlmostEqual(row['late_minimum'],.9522998043570667,places=10)
        self.assertAlmostEqual(row['active_at_lock'],.5055873298350019,places=10)

    def test_independent_architecture_has_exact_energy_obstruction(self):
        mdl=self.model
        true,switched=[mdl.honest('D',r,.575) for r in (0,1)]
        for h,a in zip(true,switched):
            np.testing.assert_array_equal(h.qet,a.qet)
        meter=Meter(mdl,.575,False,(true,switched),0)
        for operation in ('zero','qet','pulse','covariance','messages'):
            np.testing.assert_allclose(meter.classical(true,operation),meter.classical(switched,operation),atol=1e-12)

    def test_ancilla_mismatch_and_immutable_tag_across_branches(self):
        mdl=self.model
        fixed=[]
        for claim in (0,1):
            result=opening(mdl,'B',1,claim,.575,'uncorrelated_registers')
            self.assertTrue(all(x.tag==0 for x in result))
            fixed.append(result)
        np.testing.assert_allclose(fixed[0][0].pad,fixed[1][0].pad,atol=1e-12)
        effects,t,_,_,_,_=mdl.forced_decoder('B')
        q=float(majority(force_pair(mdl,'B',t,effects,'uncorrelated_registers'),M))
        self.assertLess(q,.05)

    def test_single_register_is_hidden_before_reveal_and_steering_aborts(self):
        mdl=self.model
        a,b=mdl.Astates
        np.testing.assert_allclose(a[0],b[0],atol=1e-12)
        records=opening(mdl,'D',0,1,.575,'retained_purification_steer')
        norm=sum(np.trace(r.matrix).real for r in records)
        self.assertGreater(norm,0.)
        self.assertLess(norm,1.)


if __name__=='__main__':
    unittest.main()
