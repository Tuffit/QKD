"""Validation of the locality-bound numerics and archive regression."""

import unittest

import numpy as np
from scipy.linalg import expm

from experiments.experiment_017_locality_bound import delta, endpoint, perturbation_bound, replay_016
from experiments.experiment_017_models import (
    direct_shortcut, distance, fermion_chain, path_transfer, spin_chain,
    validate_chain, validate_fermion_marginal,
)
from experiments.experiment_017_strategies import (
    Evolution, coherent_pair, finite_attacks, one_slot, record_distance, state_pair, two_registers,
)


class LocalityBoundTests(unittest.TestCase):
    def test_coefficients_units_and_budget(self):
        self.assertAlmostEqual(float(delta(.1,(1.,2.,.5),hbar=2.)),.001/6.)
        self.assertEqual(float(delta(100.,(2.,0.))),0.)
        self.assertAlmostEqual(float(delta(endpoint(4,100000),(1.,)*4,100000)),.02)
        self.assertAlmostEqual(float(perturbation_bound(.4,.04,.05,hbar=2.)),.06)

    def test_uniform_spin_and_fermion_reduction(self):
        for builder,native_rate in ((spin_chain,1.),(fermion_chain,.5)):
            model = builder(3)
            self.assertLess(max(validate_chain(model,1.,1e-9).values()),1e-10)
            for t in (.19,.55,1.7):
                wave = expm(-1j*t*model.H)@model.initial
                self.assertAlmostEqual(distance(model.marginals(wave)),path_transfer(3,t,native_rate))
                if model.majoranas:
                    self.assertLess(validate_fermion_marginal(model,wave,model.boundary),1e-10)

    def test_records_and_coherent_memory(self):
        branches = (np.array([[1.,0.],[0.,0.]]),np.array([[0.,1.],[0.,0.]]))
        full,residual = record_distance(branches,(2,),(0,))
        self.assertAlmostEqual(full,1.)
        self.assertAlmostEqual(residual,0.)
        erased = tuple(sum(state_pair(x,(2,),(0,))[bit] for x in branches) for bit in (0,1))
        self.assertAlmostEqual(distance(erased),0.)
        self.assertAlmostEqual(distance(coherent_pair(branches,(2,),(0,))),1.)

    def test_admissible_and_two_register_controls(self):
        chain = spin_chain(3)
        eig = Evolution.build(chain.H)
        for t in (.1,.38,1.):
            active = finite_attacks(chain.dims,chain.initial,eig.at,t)
            self.assertLessEqual(max(r['trace_distance'] for r in active),delta(t,(1.,1.))+1e-10)
            paired = two_registers(chain,eig,t)
            self.assertLessEqual(max(r['trace_distance'] for r in paired),delta(t,(1.,1.),2)+1e-10)
        four = spin_chain(4)
        clock = .05
        fast = expm(-1j*clock*(four.H+direct_shortcut(four,.4)))@four.initial
        self.assertGreater(distance(four.marginals(fast)),delta(clock,(1.,)*3))

    def test_causal_enclosure_in_solvable_cases(self):
        initial = np.eye(4)[:,[0,1]]
        hidden = one_slot(np.eye(4),initial)
        self.assertLess(hidden['dual_upper'],1e-7)
        exposed = one_slot(np.eye(4)[[0,2,1,3]],initial)
        self.assertGreater(exposed['primal_lower'],1.-1e-7)
        for r in (hidden,exposed):
            self.assertLess(r['duality_gap'],1e-7)
            self.assertGreater(r['primal_min_slack'],-1e-10)
            self.assertGreater(r['dual_min_slack'],-1e-10)
            self.assertLess(r['primal_normalization'],1e-10)

    def test_archive_passive_does_not_bound_active(self):
        output,checks = {'archive':[]},{}
        replay_016(output,checks)
        r = output['archive'][0]
        self.assertAlmostEqual(r['reproduced_active'],.5378839267158416,places=10)
        self.assertLess(r['passive_collective_upper'],.51)
        self.assertLess(r['elapsed'],r['old_certified_endpoint'])


if __name__=='__main__':
    unittest.main()
