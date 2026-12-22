"""Regression checks on independent derivations, including malformed certificates."""
import ast
import csv
from fractions import Fraction as Q
import math
import unittest

import numpy as np
from scipy.linalg import expm

from experiments.experiment_024c_audit import ROOT, PREFIX, inventory, read
from experiments.experiment_024c_bounds import (PI_LO, PI_HI, certify, integral,
                                               passive, powers, directed)
from experiments.experiment_024c_checks import (device, joint_trial, lemma_samples,
    negative_controls, operator_checks, paths, pulse_limit, record_gate, isometry)
from experiments.experiment_024c_cones import (positive, dual_ok, process, spin_dual, GRID)


class Foundation(unittest.TestCase):
    def test_imports(self):
        for p in (ROOT/"experiments").glob("*experiment_024c_*.py"):
            for node in ast.walk(ast.parse(p.read_text())):
                if isinstance(node, ast.ImportFrom):
                    self.assertFalse((node.module or "").startswith(("experiments.experiment_024_",
                                                                  "experiments.experiment_024b_")))
        self.assertEqual(sum(r["prior_hash_checked"] for r in inventory()), 39)

    def test_random_fixed_columns(self):
        rows = list(lemma_samples(30))
        self.assertLess(max(r["max_excess"] for r in rows), 1e-12)
        self.assertTrue(any(r["spectator"] > 1 and r["rank"] > 1 and r["pieces"] > 1 for r in rows))

    def test_saturation_in_the_limit(self):
        # Swap a single excitation to an orthogonal spectator state.
        f = 1.e-4
        self.assertLess(math.sin(f)**2, f*f)
        self.assertGreater((math.sin(f)/f)**2, .99999999)

    def test_changes_of_hypotheses(self):
        a = {r["change"]: r for r in negative_controls()}
        self.assertTrue(all(r["extension_fails"] for r in a.values()))
        self.assertAlmostEqual(a["correlated"]["observed_est"], math.sin(.125), 14)
        self.assertAlmostEqual(a["interior_exchange"]["observed_est"],
                               math.sin(1/(16*math.sqrt(2)))**4, 15)

    def test_ordering_changes_only_high_sectors(self):
        for layout in ((3,), (2, 2)):
            x, y = [device(layout, model).toarray() for model in "SQ"]
            ix = sum(paths(layout), [])
            np.testing.assert_array_equal(x[np.ix_(ix, ix)], y[np.ix_(ix, ix)])
            self.assertGreater(np.linalg.norm(x-y), 1.)
            self.assertLess(np.max(abs(np.linalg.eigvalsh(x)-np.linalg.eigvalsh(y))), 1e-12)

    def test_compression_both_models(self):
        for n in (2, 3, 4):
            for model in "SQ":
                self.assertLess(operator_checks(n, model, .43)["max_excess"], 1e-11)

    def test_finite_approximation(self):
        rows = list(pulse_limit())
        for m in "SQ":
            part = [r for r in rows if r["model"] == m]
            self.assertLess(part[-1]["propagator_error"], part[0]["propagator_error"]/60)
            self.assertTrue(all(x["max_excess"] < 0 for x in part))

    def test_sign_frame_preserves_isometry(self):
        rng = np.random.default_rng(9937)
        v = isometry(rng, 16, 8)
        basis = np.eye(32).reshape(32, 8, 4)
        lift = record_gate(basis, 2)
        a = np.concatenate([lift(g).reshape(32, 32) for g in np.split(v, 2)], axis=1)
        np.testing.assert_allclose(a@a.conj().T, np.eye(32), atol=1e-14)

    def test_conditional_paths(self):
        for layout in ((2,), (2, 2), (2, 3)):
            for j in (1, 4):
                r = joint_trial(layout, j)
                self.assertLess(r["max_excess"], 1e-11)
                self.assertEqual(r["M"], 1 if j == 1 else len(layout))
                self.assertEqual(r["histories"], 4)


class Arithmetic(unittest.TestCase):
    def test_pi_and_rounding(self):
        pi = Q("3.1415926535897932384626433832795028841971693993751058209749445923078164")
        self.assertTrue(pi < PI_LO < PI_HI < pi+Q(1, 10**69))
        for x in (Q(1, 7), Q(-1, 7), Q(1, 2)):
            self.assertLessEqual(Q(directed(x, 12)), x)
            self.assertGreaterEqual(Q(directed(x, 12, True)), x)

    def test_two_and_four(self):
        for t in (Q(1, 8), Q(1), Q(2)):
            a, b = integral(2, t)
            self.assertTrue(a <= t/2 <= b)
            # L=4 closed form E=3/14 (t-sin(sqrt(7)t/4)/(sqrt(7)/4)).
            p = Q(3, 14)*sum((-1)**(i+1)*Q(7, 16)**i*t**(2*i+1)/math.factorial(2*i+1)
                             for i in range(1, 65))
            q = p+Q(3, 14)*Q(7, 16)**65*t**131/math.factorial(131)
            a, b = integral(4, t, 64)
            self.assertTrue(a <= p <= q <= b)
        with self.assertRaises(ValueError):
            integral(4, 7)
        with self.assertRaises(ValueError):
            integral(3, 1)

    def test_shortest_path(self):
        for n in (2, 4, 8, 64):
            coeff = powers(n)
            self.assertEqual(coeff[n-2], math.factorial(n-2))
            self.assertFalse(any(coeff[:n-2]))
            self.assertEqual(coeff[n-1], 0)

    def test_brackets(self):
        for row in certify(read("integrated.csv")):
            self.assertEqual(row["hi_tick"]-row["lo_tick"], 1)
            self.assertTrue(row["archive_tick_match"] and row["archive_E_directions_hold"])
            self.assertGreater(min(Q(row[k]) for k in ("pass_margin_lower", "fail_margin_lower")), 0)

    def test_passive(self):
        t = Q(3, 4)
        a, b = passive(4, t, 10)
        h = device((4,), "S").toarray()
        p = abs(expm(-1j*float(t)*h)[2, 128])**2
        self.assertAlmostEqual(float(a), -math.expm1(10*math.log1p(-p)), 14)
        self.assertLess(b-a, Q(1, 10**32))

    def test_exact_minors(self):
        for a, answer in (([[3, 1], [1, 1]], True), ([[3, 3], [3, 3]], False),
                          ([[3, 1], [2, 3]], False), ([[1, 2], [2, 1]], False)):
            self.assertEqual(positive(np.array(a, dtype=object)), answer)

    def test_duals_and_corruption(self):
        for w in read("duals.json"):
            z, y = (np.array(w[k], dtype=object) for k in ("z", "y"))
            for model in ("Q", "S"):
                a, b = (z, y) if model == "Q" else spin_dual(z, y)
                delta, err = process(w["t"], model)
                self.assertLess(err, 1.e-21)
                self.assertTrue(dual_ok(a, b, delta))
                self.assertFalse(dual_ok(a, b*0, delta))
                wire = np.kron(np.eye(4), np.eye(4).reshape(16, 1))
                returned = wire.T@delta.astype(float)@wire/GRID
                self.assertAlmostEqual(sum(abs(np.linalg.eigvalsh(returned)))/2,
                                       math.sin(w["t"]/2)**2, 10)

    def test_feasibility_results(self):
        with (ROOT/"results"/(PREFIX+"sdp.csv")).open(newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 6)
        for r in rows:
            self.assertEqual(r["affine_exact"], "True")
            self.assertTrue(0 < Q(r["dual_upper"])-Q(r["primal_lower"]) < Q(2, 10**6))
