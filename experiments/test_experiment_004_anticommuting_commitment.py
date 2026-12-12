import csv
import unittest

import numpy as np
from scipy.sparse import csr_matrix, identity

from experiments.experiment_002_temporal_commitment import ROOT, Branch, evolve_branches
from experiments.experiment_004_access import Algebra, reduced_distances, region_indices, validate_expectations
from experiments.experiment_004_dynamics import projectors, run_temporal, sequential, square_root_joint, kraus_residual
from experiments.experiment_004_static import (
    BASELINE, REFERENCE, TOL, EnergyMeter, build_parts, configuration, direct_residual, precompute, scan,
    screen_one, statistical_screen, stats_precompute,
)
from symmetry import _sparse_max_abs


class InstrumentTests(unittest.TestCase):
    def setUp(self):
        self.unit = identity(2, dtype=np.complex128, format='csr')
        self.Z = csr_matrix([[1, 0], [0, -1]], dtype=complex)
        self.X = csr_matrix([[0, 1], [1, 0]], dtype=complex)

    def test_ordered_projectors_are_sequential_kraus_maps(self):
        P = projectors(self.unit, (self.Z, self.X))
        vector = np.array([1., 0.])
        first = sequential(P, (0, 1))
        second = sequential(P, (1, 0))
        self.assertEqual(kraus_residual(self.unit, first.values()), 0.)
        self.assertEqual(kraus_residual(self.unit, second.values()), 0.)
        outcomes = sorted(first)
        np.testing.assert_allclose([np.linalg.norm(first[m] @ vector)**2 for m in outcomes], [0, 0, .5, .5], atol=TOL, rtol=0)
        np.testing.assert_allclose([np.linalg.norm(second[m] @ vector)**2 for m in outcomes], [.25]*4, atol=TOL, rtol=0)

    def test_square_root_joint_effects_are_positive_and_complete(self):
        for lambdas in ((0., 0.), (.2, .3), (2**-.5, 2**-.5), (.9, np.sqrt(.19))):
            K, G = square_root_joint(self.unit, (self.Z, self.X), lambdas)
            self.assertLessEqual(kraus_residual(self.unit, K.values()), TOL)
            self.assertLessEqual(_sparse_max_abs(sum(G.values()) - self.unit), TOL)
            for m in G:
                self.assertGreaterEqual(np.min(np.linalg.eigvalsh(G[m].toarray())), -TOL)
                self.assertLessEqual(_sparse_max_abs(K[m].getH() @ K[m] - G[m]), TOL)
        with self.assertRaises(ValueError):
            square_root_joint(self.unit, (self.Z, self.X), (.9, .9))


class Experiment004Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.parts = build_parts()
        cls.config = configuration(cls.parts)
        cls.correlators = precompute(cls.config)
        cls.rows = scan(cls.config, cls.correlators)
        cls.reference = screen_one(cls.parts, REFERENCE, cls.correlators)
        cls.meter = EnergyMeter.build(cls.config.H_B)

    def test_enumeration_and_anticommutation(self):
        self.assertEqual(len(self.parts.operators), 30)
        anti = [(overlap, r) for overlap, _, r in self.parts.pair_residuals.values() if overlap % 2]
        self.assertEqual(len(anti), 20)
        self.assertTrue(all(overlap == 1 and r == 0. for overlap, r in anti))
        self.assertEqual(sum(r['group'] == 'anticommuting' for r in self.rows), 1000)
        self.assertEqual(sum(r['group'] == 'commuting' for r in self.rows), 1500)

    def test_physics_checks_and_static_qet(self):
        self.assertEqual(self.reference['theta_parities'], [1, -1, -1, 1])
        self.assertGreater(self.config.spectrum['gap_global'], 1e-8)
        self.assertLessEqual(max(self.config.checks.values()), TOL)
        self.assertLessEqual(direct_residual(self.config, self.reference), TOL)
        tables = stats_precompute(self.config, self.meter, [self.reference])
        stats, distributions = statistical_screen(self.reference, self.meter, tables)
        for (label, d), p in distributions.items():
            self.assertAlmostEqual(float(p.sum()), 1., places=12)
            self.assertGreaterEqual(float(p.min()), -TOL)
            self.assertAlmostEqual(stats[f'{label}_mean{d}'], self.reference[f'E{d if label == "honest" else 1-d}{d}'], places=12)

    def test_odd_algebra_and_temporal_controls(self):
        algebras = {k: Algebra.build(k, word, 10) for k, word in region_indices(10, 5).items()}
        self.assertEqual(algebras['I'].dimension, 4)
        self.assertEqual(np.count_nonzero(algebras['I'].parity), 0)
        self.assertEqual(len(algebras['I'].basis), 15)
        result = run_temporal(self.config, self.reference, self.meter, np.array([0., .01, .95, 1.]),
                              np.geomspace(1e-5, .1, 17), algebras)
        self.assertLessEqual(max(result['validation'].values()), TOL)
        delayed = [r for r in result['adversarial'] if r['Jt'] == 0 and r['strategy'] == 'delayed_local_measurement']
        self.assertEqual(len(delayed), 2)
        self.assertTrue(all(r['distribution_matches_honest'] and r['global_conditional_ensemble_D_vs_honest'] < TOL for r in delayed))


class SavedHidingRegression(unittest.TestCase):
    def test_N8_model_distances_match_Experiment_003(self):
        parts = build_parts(n=8, a=4)
        config = configuration(parts)
        times = np.array([0., .01, .95, 50.])
        P = projectors(parts.unit, [parts.operators[key].matrix for key in BASELINE[:2]])
        initial = {str(b): tuple(Branch((None, None), 1., op @ config.ground) for op in P[b].values()) for b in range(2)}
        ket = evolve_branches(config, initial, times)
        factors = [np.stack(ket[str(b)], axis=-1).transpose(1, 0, 2) for b in range(2)]
        with (ROOT/'results/experiment_003_hiding.csv').open(newline='', encoding='utf-8') as stream:
            saved = {(row['model'], float(row['Jt'])): float(row['D']) for row in csv.DictReader(stream)}
        for label, indices in region_indices(8, 4).items():
            algebra = Algebra.build(label, indices, 8)
            rho0, _, D, _, _ = reduced_distances(algebra, *factors)
            np.testing.assert_allclose(D, [saved[label, t] for t in times], atol=TOL, rtol=0)
            self.assertLessEqual(validate_expectations(algebra, (*parts.joint['L'], *parts.joint['R']), factors[0], rho0), TOL)


if __name__ == '__main__':
    unittest.main()
