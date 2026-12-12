"""Independent checks for the Clifford transform and quadratic evolution."""

from itertools import combinations
import unittest

import numpy as np
from scipy.linalg import expm

from majorana_algebra import majorana_operators
from experiments.experiment_015_operator_growth import (
    CliffordBasis, check_wedge, commutator_weight, hs2, mask, one_body,
)


class GrowthTests(unittest.TestCase):
    def test_walsh_coefficients_match_explicit_all_word_traces(self):
        gs=majorana_operators(3)
        basis=CliffordBasis(gs)
        rng=np.random.default_rng(15015)
        M=rng.normal(size=(8,8))+1j*rng.normal(size=(8,8))
        coeff=basis.coefficients(M)
        for k in range(7):
            for S in combinations(range(6),k):
                W=np.eye(8,dtype=complex)
                for i in S:
                    W=W@(np.sqrt(2)*gs[i].toarray())
                W*=1j**(k*(k-1)//2)
                self.assertAlmostEqual(coeff[mask(S)],np.trace(W@M)/8,places=13)
        self.assertAlmostEqual(np.sum(abs(coeff)**2),hs2(M),places=13)

    def test_quadratic_propagates_bob_support_without_changing_degree(self):
        basis=CliffordBasis(majorana_operators(3))
        h=.43*basis.word((0,4))+.31*basis.word((1,5))
        M=basis.word((0,1))
        G,error=one_body(basis,h)
        self.assertLess(error,1e-13)
        U=expm(-.7j*h)
        evolved=U@M@U.conj().T
        c=basis.coefficients(evolved)
        self.assertLess(np.linalg.norm(c[basis.degree!=2]),1e-13)
        self.assertLess(check_wedge(basis,G,c,(0,1),.7,basis.coefficients(M)),1e-13)
        probe=basis.word((4,5))
        weight=np.sum(abs(c[((basis.words>>4)^(basis.words>>5))&1==1])**2)
        self.assertGreater(weight,.1)
        self.assertAlmostEqual(commutator_weight(evolved,probe),weight,places=13)

    def test_quartic_term_can_change_degree(self):
        basis=CliffordBasis(majorana_operators(3))
        M=basis.word((0,1))
        H=basis.word((0,2,3,4))
        U=expm(-.38j*H)
        c=basis.coefficients(U@M@U.conj().T)
        self.assertAlmostEqual(np.sum(abs(c[basis.degree==4])**2),np.sin(.76)**2,places=13)
        self.assertLess(np.linalg.norm(c[basis.degree%2==1]),1e-13)


if __name__=='__main__':
    unittest.main()
