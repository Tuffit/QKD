"""Independent checks of measurements and protected-custody certificates."""

import unittest

import numpy as np
from scipy.linalg import expm

from experiments.experiment_004_access import Algebra
from experiments.experiment_012_operators import (
    CountOperator, Deposited, apply_terms, effect_error, expectation, extreme, lift,
    pullback, trace, two_copy_gap,
)
from experiments.experiment_012_sdp import ConsistencySDP, dual_lower, process_sdp, steering_binding


class OperatorTests(unittest.TestCase):
    def test_fermionic_pullback_matches_forward_born_probability(self):
        algebra=Algebra.build('noncontiguous',(0,1,4,5),3)
        # Pair creation couples the two accessible modes across an omitted mode.
        A=np.diag([.8,.4,.3,.2]).astype(complex)
        A[0,3]=.2j
        A[3,0]=-.2j
        H=np.zeros((8,8),complex)
        H[3,6]=H[6,3]=2.
        U=expm(-.4j*H)
        ket=np.zeros(8,complex)
        ket[[0,3,6]]=[.6,.8j,.4]
        ket/=np.linalg.norm(ket)
        F=pullback(algebra,U,A)
        evolved=U@ket
        compact=algebra.restriction(np.outer(evolved,evolved.conj()))
        self.assertAlmostEqual(np.vdot(ket,F@ket).real,trace(A,compact),places=13)
        self.assertLess(effect_error(F),1e-13)
        self.assertGreater(np.linalg.norm(lift(algebra,A)-np.kron(A,np.eye(2))),.1)

    def test_forced_parity_sum_and_factorized_witness(self):
        Q=np.diag([1.,0.])
        P=np.array([[.5,.5],[.5,.5]])
        I=np.eye(2)
        E=np.array([[.75,.18j],[-.18j,.62]])
        F0=np.kron(Q,P)+np.kron(I-Q,I-P)
        F1=np.kron(I-Q,P)+np.kron(Q,I-P)
        np.testing.assert_allclose(F0+F1,np.eye(4))
        self.assertLess(effect_error(F0),1e-13)
        base,v=extreme(E-(I-Q))
        other,_=extreme(E-Q)
        self.assertGreaterEqual(base,other)
        z=np.array([1.,-1.])/np.sqrt(2)
        w=np.kron(v,z)
        self.assertAlmostEqual(base,extreme(np.kron(E,I)-F0)[0],places=13)
        np.testing.assert_allclose((np.kron(E,I)-F0)@w,base*w,atol=1e-13)
        self.assertAlmostEqual(expectation(((Q,P),(I-Q,I-P)),(v,z)),np.vdot(w,F0@w).real)
        np.testing.assert_allclose(apply_terms(((Q,P),(I-Q,I-P)),w[:,None])[:,0],F0@w)

    def test_count_works_on_entangled_states_and_for_non_half_tie(self):
        a=np.diag([.28,.93]);b=np.diag([.73,.2]);I=np.eye(2)
        bell=np.array([1,0,0,1.])/np.sqrt(2)
        exact=(np.kron(a,I)+np.kron(I,b))/2
        coin=CountOperator((a,b),1,.5)
        np.testing.assert_allclose(coin@bell,exact@bell)
        other=CountOperator((a,b),1,.17)
        expected=np.kron(a,b)+.17*(np.kron(a,I-b)+np.kron(I-a,b))
        np.testing.assert_allclose(other@bell,expected@bell)
        self.assertAlmostEqual(two_copy_gap(.2,.8),.5)

    def test_empty_pad_sector_cannot_supply_a_witness(self):
        deposit=Deposited.__new__(Deposited)
        deposit.qF=np.diag([1.,0.])
        deposit.qI=np.eye(2)
        deposit.q_parity=np.array([0,1])
        deposit.P=object()
        deposit.pF=np.zeros((2,2))
        deposit.pI=np.eye(2)
        deposit.pad_sectors={1:np.array([1.,0.])}
        E=np.diag([.1,.9])
        value,witness=deposit.spectral(0,E)
        self.assertAlmostEqual(value,.1)
        self.assertAlmostEqual(value,extreme(np.kron(E,deposit.pI)-np.kron(deposit.qI-deposit.qF,deposit.pI))[0])
        p=np.vdot(witness[0],E@witness[0]).real
        self.assertAlmostEqual(value,p-expectation(deposit.forced(0),witness))


class OptimizationTests(unittest.TestCase):
    def test_primal_and_dual_certify_impossible_incompatible_support(self):
        algebra=Algebra.build('whole',(0,1),1)
        states=(np.diag([.64,0]),np.diag([.36,0]))
        F=np.diag([0.,1.])
        primal,row,(y,Z)=ConsistencySDP(algebra,states,(F,)).fit(.95)
        self.assertAlmostEqual(row['epsilon_upper'],.95,places=5)
        self.assertAlmostEqual(row['epsilon_lower'],.95,places=4)
        self.assertAlmostEqual(row['epsilon_lower'],dual_lower(algebra,states,(F,),.95,y,Z))
        self.assertGreaterEqual(sum(trace(E,x) for E,x in zip(primal,states)),.95-1e-12)
        self.assertLessEqual(np.trace(Z,axis1=2,axis2=3).real.sum(),1.+1e-10)
        self.assertGreaterEqual(np.linalg.eigvalsh(Z).min(),-1e-12)

    def test_steering_binding_uses_same_density_and_explicit_abort(self):
        P=np.diag([1.,0.]);Q=np.eye(2)-P
        plus=np.ones((2,2))/2
        minus=np.eye(2)-plus
        row,(rho,sigmas,dual)=steering_binding(((P,Q),(plus,minus)))
        self.assertGreater(row['lower'],.9999)
        self.assertLess(row['gap'],1e-4)
        for group in sigmas:
            self.assertEqual(len(group),3)
            np.testing.assert_allclose(sum(group),rho,atol=1e-10)
        for Y,effects in zip(dual,((P,Q),(plus,minus))):
            self.assertGreaterEqual(min(np.linalg.eigvalsh(Y-E)[0] for E in effects),-1e-10)

    def test_process_sdp_bounds_perfect_classical_probe(self):
        row,_=process_sdp((np.diag([1.,0.]),np.diag([-1.,0.])))
        self.assertGreater(row['P_guess_lower'],.9999)
        self.assertEqual(row['P_guess_upper_restricted'],1.)


if __name__=='__main__':
    unittest.main()
