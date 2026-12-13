"""Independent controls for circuits, readouts and the causal tester."""

import unittest

import numpy as np
from scipy.linalg import expm

from majorana_algebra import majorana_operators
from experiments.experiment_012_operators import adjoint, effect_error
from experiments.experiment_015_operator_growth import CliffordBasis
from experiments.experiment_016_active import binary_summary, process_bound
from experiments.experiment_016_circuits import (
    apply_circuit, expand, generator, matched_generator, quadratic_circuit, terms, trotter,
    validate_exterior, word_action,
)
from experiments.experiment_016_readout import native_word_scan, snapshot, valid_effect


class Experiment016Tests(unittest.TestCase):
    def setUp(self):
        self.basis = CliffordBasis(majorana_operators(3))

    def test_clifford_and_pulse_actions(self):
        A = .47*self.basis.word((0,2))-.23*self.basis.word((1,2,4,5))
        self.assertTrue(np.allclose(expand(self.basis,self.basis.coefficients(A)),A))
        self.assertTrue(np.allclose(word_action(self.basis,5,np.eye(8)),self.basis.word((0,2))))

    def test_quadratic_gates_and_wedge(self):
        B = self.basis
        A = .63*B.word((0,5))-.32*B.word((2,4))+.2*B.word((1,3))
        R,gates,residual = quadratic_circuit(B,A,1.3)
        self.assertLess(residual,1e-12)
        U = expm(-1.3j*A)
        G = apply_circuit(B,gates,np.eye(B.d))
        self.assertTrue(np.allclose(G,np.trace(adjoint(U)@G)/B.d*U))
        self.assertLess(validate_exterior(B,R,U,[(0,),(1,4),(0,1,3,5)]),1e-12)
        self.assertTrue(all(j==i+1 for i,j,_ in gates))

    def test_product_formula_improves_noncommuting_example(self):
        B = self.basis
        A = .28*B.word((0,1))+.32*B.word((1,2,4,5))
        U = expm(-2j*A)
        e1 = np.linalg.norm(trotter(B,terms(B,A),np.eye(8),2.,1)-U)
        e8 = np.linalg.norm(trotter(B,terms(B,A),np.eye(8),2.,8)-U)
        self.assertLess(e8,e1/4)

    def test_effect_repair_and_collective_enclosure(self):
        E = valid_effect(np.diag([-1.,.3,1.4]))
        self.assertLess(effect_error(E),1e-12)
        one,lower,upper = snapshot(np.diag([.3,.7]),np.diag([.6,.4]),11)
        self.assertAlmostEqual(one,.65)
        self.assertAlmostEqual(binary_summary(np.array([[.3,.7],[.6,.4]]),11)[1],lower)
        self.assertLessEqual(lower,upper+1e-12)

    def test_declared_generator_and_transferred_readout(self):
        B = self.basis
        strength = .14
        intra = .73
        H = strength/2*(sum(B.word((i,i+3)) for i in range(3))+
                        intra*sum(B.word(pair) for pair in ((0,1),(1,2),(3,4),(4,5))))
        self.assertTrue(np.allclose(generator(B,H),matched_generator(3,strength,intra)))
        references = {}
        wave = np.eye(8)[:,[0,3]]
        trained = native_word_scan(B,wave,1,references)
        flipped = native_word_scan(B,wave[:,::-1],1,references)
        self.assertEqual(trained[1]['success'],1.)
        self.assertAlmostEqual(flipped[1]['success'],0.)

    def test_causal_tester_limits(self):
        initial = np.eye(4)[:,[0,1]]
        optimum,bound,repair,norm = process_bound(np.eye(4),initial)
        self.assertAlmostEqual(optimum,.5,places=7)
        self.assertAlmostEqual(bound,.5,places=6)
        self.assertLess(norm,1e-12)
        swap = np.eye(4)[[0,2,1,3]]
        optimum,bound,_,norm = process_bound(swap,initial)
        self.assertAlmostEqual(optimum,1.,places=7)
        self.assertAlmostEqual(bound,1.,places=6)
        self.assertLess(norm,1e-12)


if __name__=='__main__':
    unittest.main()
