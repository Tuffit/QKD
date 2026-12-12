import unittest
from types import SimpleNamespace

import numpy as np
from scipy.sparse import csr_matrix, identity

from experiments.experiment_002_temporal_commitment import (
    CROSSED, DUAL, TOLERANCES, Strategy, evaluate_opening, prepare_branches,
    run_experiment, sampled_intervals, time_grid,
)


class GridAndBranchesTests(unittest.TestCase):
    def test_default_grid_and_shared_boundaries(self):
        grid = time_grid()
        self.assertEqual(len(grid), 611)
        np.testing.assert_array_equal(grid[[0, 1, 100, 101, 290, 291, -1]], [0, 0.01, 1, 1.1, 20, 20.25, 100])
        np.testing.assert_array_equal(time_grid(((0.1, 0.3, 0.1), (0.3, 0.55, 0.2))),
                                      [0, 0.1, 0.2, 0.3, 0.5, 0.55])
        with self.assertRaises(ValueError):
            time_grid(((0, 1, 0),))

    def test_exact_zero_probability_branches(self):
        unit = identity(2, dtype=complex, format='csr')
        Z = csr_matrix(np.diag([1, -1]), dtype=complex)
        gs = np.array([1.0, 0.0], dtype=complex)
        preparations, completeness = prepare_branches(unit, (Z, Z), gs)
        self.assertEqual(completeness, 0.0)
        self.assertEqual([b.probability for b in preparations['bit_0']], [0.0, 1.0])
        branches = preparations['dual']
        self.assertEqual([b.probability for b in branches], [0.0, 0.0, 0.0, 1.0])
        self.assertTrue(all(b.state is None for b in branches[:3]))
        np.testing.assert_array_equal(branches[3].state, gs)
        identity_strategy = Strategy('identity', 'dual', None, None)
        result, _ = evaluate_opening(SimpleNamespace(H_B=Z), identity_strategy, branches,
                                     (None, None, None, gs[:, None]), (), n_times=1)
        self.assertTrue(np.isnan(result.conditional['E_post'][:3]).all())
        self.assertEqual(result.average['E_post'][0], 1.0)

    def test_small_nonzero_probability_is_retained(self):
        Z = csr_matrix(np.diag([1, -1]), dtype=complex)
        unit = identity(2, dtype=complex, format='csr')
        gs = np.array([1, 1e-10j], dtype=complex)
        preparations, _ = prepare_branches(unit, (Z, Z), gs)
        rare = preparations['dual'][0]
        self.assertGreater(rare.probability, 0.0)
        self.assertAlmostEqual(rare.probability / 1e-20, 1.0)
        np.testing.assert_allclose(rare.state, [0, 1j])

    def test_sampled_interval_loss_and_recurrence(self):
        times = np.arange(6, dtype=float)
        rows, summary = sampled_intervals(times, {'passes': np.array([True, True, False, True, False, True])})
        self.assertEqual([(r['start_Jt'], r['end_Jt']) for r in rows], [(0, 1), (3, 3), (5, 5)])
        self.assertEqual(summary['passes']['first_loss_Jt'], 2)
        self.assertEqual(summary['passes']['last_passing_Jt_before_first_loss'], 1)
        self.assertEqual(len(summary['passes']['recurrences']), 2)
        self.assertIsNone(rows[-1]['following_failed_Jt'])


class PhysicalValidationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sim = run_experiment(np.array([0, 0.01, 1, 5, 20, 50, 100]))
        cls.residuals = cls.sim.validation['max_residuals']

    def test_experiment_001_baseline_and_bob_shift(self):
        self.assertLessEqual(self.residuals['static_baseline'], TOLERANCES['static_baseline'])
        self.assertLessEqual(self.residuals['energy_shift_convention'], TOLERANCES['energy'])
        self.assertLessEqual(self.residuals['ground_shifted_energy'], TOLERANCES['energy'])

    def test_free_evolution_conserves_state_and_full_energy(self):
        self.assertLessEqual(self.residuals['conditional_norm'], TOLERANCES['state'])
        self.assertLessEqual(self.residuals['free_full_energy'], TOLERANCES['energy'])
        self.assertLessEqual(self.residuals['ground_state_stationarity'], TOLERANCES['state'])

    def test_independent_exponential_agrees_at_multiple_times(self):
        checks = self.sim.validation['expm_multiply_state_residual_by_Jt']
        self.assertEqual(set(checks), {'0.0', '0.01', '1.0', '5.0', '20.0', '50.0', '100.0'})
        self.assertLessEqual(max(checks.values()), TOLERANCES['state'])

    def test_measurement_and_dual_outcome_disclosure(self):
        self.assertLessEqual(self.residuals['probability_normalization'], TOLERANCES['probability'])
        self.assertLessEqual(self.residuals['joint_projector_completeness'], TOLERANCES['state'])
        self.assertLessEqual(self.residuals['dual_marginal_probability'], TOLERANCES['probability'])
        for d, name in enumerate(DUAL):
            opening = self.sim.openings[name]
            for branch in opening.branches:
                self.assertEqual(opening.strategy.bob_outcome(branch), branch.outcomes[d])

    def test_identity_and_energy_formula(self):
        self.assertEqual(self.residuals['identity_operation'], 0.0)
        self.assertLessEqual(self.residuals['conditional_energy_formula'], TOLERANCES['energy'])
        for opening in self.sim.openings.values():
            average = opening.average
            np.testing.assert_allclose(average['W'], average['E_pre'] - average['E_post'], atol=1e-14, rtol=0)

    def test_crossed_kappa_suppression_is_lifted(self):
        for name in CROSSED:
            channel = self.sim.symmetry['crossed_channels'][name]
            self.assertLessEqual(abs(channel['kappa_at_zero']), TOLERANCES['energy'])
            self.assertGreater(channel['peak_abs_kappa'], TOLERANCES['energy'])
            self.assertLessEqual(self.sim.symmetry['time_reversal_residuals'][name], TOLERANCES['energy'])


if __name__ == '__main__':
    unittest.main()
