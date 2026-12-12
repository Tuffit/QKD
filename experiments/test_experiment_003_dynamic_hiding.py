import csv
import json
import unittest

import numpy as np
from scipy.stats import binom

from experiment_001 import run_experiment as run_static
from experiments.experiment_002_temporal_commitment import run_experiment as run_temporal
from experiments.experiment_003_dynamic_hiding import (
    SOURCE_RESULTS, early_grid, repeated_rows, run_experiment, windows,
)
from experiments.experiment_003_fermionic_access import FLOOR, REGIONS, TOL, Access, repeated_guessing
from majorana_algebra import majorana_operators
from symmetry import build_sigma_bilinear


class AlgebraAndRepeatedMeasurementTests(unittest.TestCase):
    def test_fermionic_embedding_includes_gap_string(self):
        access = Access.build('III', REGIONS['III'], 8)
        local = build_sigma_bilinear(majorana_operators(4), (0, 4)).toarray()
        expected = build_sigma_bilinear(majorana_operators(8), (4, 12)).toarray()
        np.testing.assert_array_equal(access.embed(local), expected)
        ordinary = np.empty_like(expected)
        ordinary[np.ix_(access.indices, access.indices)] = np.kron(local, np.eye(access.environment))
        self.assertGreater(np.max(np.abs(expected - ordinary)), 1.)

    def test_likelihood_ratio_matches_exact_binomial_enumeration(self):
        for p, q in ((0.5, 0.5), (0.7, 0.3), (0.51, 0.14), (0., 0.1), (0.9, 1.0), (0., 1.)):
            for copies in (1, 10, 100):
                counts = np.arange(copies + 1)
                exact = 0.5 * np.maximum(binom.pmf(counts, copies, p), binom.pmf(counts, copies, q)).sum()
                self.assertAlmostEqual(repeated_guessing(p, q, copies), exact, places=13)
        self.assertEqual(repeated_guessing(0.5, 0.5, 1000000), 0.5)

    def test_early_grid_is_signed_and_explicitly_includes_origin(self):
        grid = early_grid(1e-6, 1e-2, 5)
        self.assertEqual(len(grid), 11)
        self.assertEqual(grid[5], 0.)
        np.testing.assert_array_equal(grid, -grid[::-1])
        with self.assertRaises(ValueError):
            early_grid(0., 1., 10)


class DynamicHidingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = run_experiment(early_settings=(1e-6, 0.02, 49))
        cls.residuals = cls.result['residuals']

    def test_valid_densities_and_equivalent_commitment_preparations(self):
        for name in ('density_hermiticity', 'density_trace', 'density_negative_eigenvalue',
                     'equivalent_commitment_preparations'):
            self.assertLessEqual(self.residuals[name], TOL, name)

    def test_disjoint_no_signaling_and_stationary_controls(self):
        for name in ('no_signaling_at_zero', 'initial_disjoint_commutator', 'no_Alice_control',
                     'identical_observables_control', 'decoupled_right_no_signaling', 'reduced_ground_stationarity',
                     'ground_stationarity', 'independent_exponential'):
            self.assertLessEqual(self.residuals[name], TOL, name)
        # Removing the inter-side term still allows H_L to act across the left partition of model III.
        self.assertGreater(self.result['models']['III']['control_D']['decoupled'].max(), 0.01)

    def test_fermionic_access_and_nesting(self):
        for name in ('fermionic_embedding', 'even_monomial_expectation', 'ordinary_right_region_agreement',
                     'nested_algebra_monotonicity', 'accessible_exceeds_global', 'global_trace_distance_drift',
                     'distance_outside_unit_interval'):
            self.assertLessEqual(self.residuals[name], TOL, name)
        self.assertGreater(self.result['models']['III']['ordinary_state_D'].max(), 0.01)
        self.assertAlmostEqual(self.result['global_D'][0], 0.5)

    def test_helstrom_and_restricted_outcome_probabilities(self):
        for name in ('probability_normalization', 'measurement_hermiticity', 'measurement_idempotence',
                     'measurement_parity', 'measurement_completeness', 'optimal_guessing_probability',
                     'restricted_probability_sum', 'restricted_probability_bounds', 'restricted_exceeds_optimal',
                     'shifted_H_B_embedding', 'shifted_H_B_projector_completeness'):
            self.assertLessEqual(self.residuals[name], TOL, name)
        for region, expected in (('I', 7), ('II', 98), ('III', 99)):
            measurements = self.result['models'][region]['measurements']
            self.assertEqual(len(measurements), expected)
            self.assertEqual(any(m['name'] == 'H_B' for m in measurements), region == 'III')

    def test_taylor_scaling_and_time_symmetry(self):
        for label, expected in (('I', 2), ('II', 1), ('III', 1)):
            info = self.result['models'][label]['early']['summary']
            self.assertEqual(info['first_nonzero_order'], expected)
            self.assertAlmostEqual(info['exponent'], expected, places=3)
        self.assertLessEqual(self.residuals['taylor_second_order_bound'], TOL)
        self.assertLessEqual(self.residuals['distance_time_reversal'], TOL)

    def test_sampled_windows_and_single_copy_attack(self):
        detected = windows(self.result)
        extraction = [r for r in detected if r['model'] == 'I' and r['threshold_D'] is None]
        self.assertEqual(len(extraction), 8)
        self.assertEqual((extraction[0]['start_Jt'], extraction[0]['end_Jt']), (0, 0.95))
        for row in repeated_rows(self.result, (0, 0.95, 50), copies=(1,)):
            self.assertAlmostEqual(row['P_guess_independent'], 0.5 * (1 + row['single_copy_D']), places=13)
        self.assertTrue(all(model['D'][0] < FLOOR for model in self.result['models'].values()))


class EarlierExperimentTests(unittest.TestCase):
    def test_static_saved_outputs(self):
        fresh = run_static()
        saved = json.loads((SOURCE_RESULTS / 'experiment_001.json').read_text(encoding='utf-8'))
        for name in ('final_shifted_bob_energy', 'theta_radians_by_declared_bit'):
            np.testing.assert_allclose(fresh['verification'][name], saved['verification'][name], atol=1e-13, rtol=0)
        key = 'final_shifted_bob_energy_by_declared_bit'
        np.testing.assert_allclose(fresh['dual_commit'][key], saved['dual_commit'][key], atol=1e-13, rtol=0)

    def test_temporal_saved_outputs(self):
        times = np.array([0, 0.04, 0.96, 7.9, 50, 100])
        simulation = run_temporal(times)
        known = {}
        for name in ('verification', 'dual_commit'):
            with (SOURCE_RESULTS / f'experiment_002_temporal_{name}.csv').open(newline='', encoding='utf-8') as handle:
                for row in csv.DictReader(handle):
                    known[float(row['Jt']), row['strategy']] = row
        for label, opening in simulation.openings.items():
            for key in ('E_pre', 'E_post', 'delta_E', 'W'):
                np.testing.assert_allclose(opening.average[key], [float(known[t, label][key]) for t in times],
                                           atol=1e-13, rtol=0)


if __name__ == '__main__':
    unittest.main()
