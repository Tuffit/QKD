"""Independent spin identities and regression checks for Experiment 024B."""
import csv
from fractions import Fraction
import math
import unittest

import numpy as np
from scipy.linalg import expm

from experiments.experiment_024_enclosure import S, T
from experiments.experiment_024b_spin import (
    I, LOWER, N, X, Y, Z, chains, compression, couplings, decomposition,
    hopping, inputs, local, normalization, omega, reverse_lower, tensor)
from experiments.experiment_024b_controls import (
    circuits, DEVICES, TIMES, check_probe, simulate, haar)
from experiments.experiment_024b_equivalence import (
    dual_replay, equivalence, grade, parity_lift, spin_process)
from experiments.experiment_024b_spin_hiding import (
    OLD, PREFIX, archive, certification, outside_model)


def table(name):
    with (OLD/(PREFIX+name+".csv")).open() as f:
        return list(csv.DictReader(f))


class SourceLemma(unittest.TestCase):
    def test_generic_noncommuting_columns(self):
        rng = np.random.default_rng(2481)
        for a, r in ((2, 3), (3, 5), (5, 2)):
            b = np.eye(a*r)[:, :r]
            u = np.eye(a*r)
            f = 0.
            for dt in (.009, .007, .011):
                g = rng.normal(size=u.shape)+1j*rng.normal(size=u.shape)
                g = g+g.conj().T
                g[:r, :r] = 0.
                f += dt*np.linalg.norm(g@b, 2)
                u = expm(-1j*dt*g)@u
            k = b.T@u@b
            self.assertLessEqual(np.linalg.norm(k-np.eye(r), 2), f*f/2+1e-14)
            v = rng.normal(size=(r, r))+1j*rng.normal(size=(r, r))
            state = v@v.conj().T/np.linalg.norm(v)**2
            out = u@b@state@b.T@u.conj().T
            reduced = np.trace(out.reshape(a, r, a, r), axis1=0, axis2=2)
            self.assertLessEqual(sum(abs(np.linalg.eigvalsh(reduced-state)))/2, f*f+1e-14)

    def test_commuting_with_parity_does_not_imply_identity(self):
        extra = tensor(N, I, X)
        p = tensor(Z, Z, I)
        self.assertTrue(np.array_equal(p@extra, extra@p))
        self.assertGreater(np.linalg.norm(extra[4:6, 4:6]-extra[2:4, 2:4]), 1)


class SpinOperators(unittest.TestCase):
    def test_link_and_clock(self):
        np.testing.assert_array_equal(hopping(2, 0, 1), (tensor(X, X)+tensor(Y, Y))/2)
        for n in (2, 3, 4, 8, 64):
            row = normalization(n)
            self.assertAlmostEqual(2*max(couplings(n)), 1.)
            self.assertAlmostEqual(row["revival"], math.pi/omega(n))
        self.assertAlmostEqual(normalization(64)["mirror"], 100.53096491487338, 12)

    def test_independent_reverse_jw(self):
        np.testing.assert_array_equal(reverse_lower(3, 0, 0), tensor(LOWER, I, Z, I, I, I))
        np.testing.assert_array_equal(reverse_lower(3, 1, 1), tensor(I, I, I, LOWER, I, I))
        for n in (2, 3, 4):
            row, cols = decomposition(n, .6875)
            self.assertLess(row["reference_support"], 1e-12)
            self.assertLess(max(c["diagonal"] for c in cols), 1e-12)
            if n == 3:
                self.assertAlmostEqual(row["f_imag"], -math.sin(.6875/2), 14)

    def test_full_hilbert_space_mirror(self):
        for n in (2, 3, 4):
            h, v, _ = chains(n)
            u = expm(-1j*(h+v)*math.pi/(2*omega(n)))
            for r in (0, 1):
                end = local(2*n, {2*n-2+r: N})
                src = local(2*n, {r: N})
                np.testing.assert_allclose(u.conj().T@end@u, src, atol=2e-14)

    def test_driven_return_and_restore(self):
        for n in (2, 3, 4):
            for row in compression(n, .875):
                self.assertLessEqual(row["return_error"], row["E_plot"]**2+1e-11)
                self.assertLess(row["restore_lab"], 1e-11)
                self.assertLessEqual(row["D_lab"], row["D_reference"]+1e-11)

    def test_q_and_s_matrices_and_single_sector(self):
        for n, m in DEVICES:
            hs, vs, paths = chains(n, m)
            hq, vq, _ = chains(n, m, "Q")
            self.assertGreater(np.linalg.norm(hs+vs-hq-vq), 1.)
            ix = [1 << j for j in range(n*2*m)]
            np.testing.assert_array_equal((hs+vs)[np.ix_(ix, ix)], (hq+vq)[np.ix_(ix, ix)])
            self.assertEqual(len(paths), 2*m)


class ModelRelations(unittest.TestCase):
    def test_bilinear_history_phase(self):
        # Exhaust all two-rail histories with a nonzero initial lab input allowed.
        for p in range(4):
            for i in range(256):
                x, y, u, v = [(i >> j) & 3 for j in (0, 2, 4, 6)]
                q = x ^ y
                z = q ^ u ^ v
                true_sign = grade(x, p, 2)*grade(y, p ^ q, 2)*grade(u, p ^ q, 2)*grade(v, p ^ z, 2)
                simulated = grade(y, q, 2)*grade(u, q, 2)*grade(v, z, 2)
                self.assertEqual(true_sign, simulated*grade(z, p, 2))

    def test_multiround_equivalence(self):
        for n, m in DEVICES:
            row = equivalence(n, m, (.31, .49))
            self.assertLess(row["S_Q_lab"], 1e-11)
            self.assertLess(row["Q_F_decision"], 1e-11)

    def test_even_lift_multiplication(self):
        rng = np.random.default_rng(241)
        u, v = [haar(8, rng) for _ in range(2)]
        np.testing.assert_allclose(parity_lift(u@v), parity_lift(u)@parity_lift(v), atol=1e-14)
        p = tensor(Z, Z, I, Z)
        np.testing.assert_allclose(p@parity_lift(u), parity_lift(u)@p, atol=1e-14)

    def test_identity_wire_and_repaired_duals(self):
        for witness in archive("duals.json"):
            t = witness["t"]
            row = dual_replay(witness)
            d, _ = spin_process(t)
            c = np.kron(np.eye(4), np.eye(4).reshape(16, 1))
            dist = sum(abs(np.linalg.eigvalsh(c.T@d.astype(float)@c)))/(2*row["denominator"])
            self.assertAlmostEqual(dist, math.sin(t/2)**2, 10)
            self.assertLess(dist, row["finite_upper"])

    def test_fixed_probe_amplitude(self):
        for n, m in DEVICES:
            h, v, _ = chains(n, m)
            t = .9
            for r in (.375, 63/64):
                ds = {x: expm(-1j*(h+v)*x*t) for x in (r, 1-r)}
                row = check_probe(n, m, t, r, ds, m == 2)
                self.assertLess(row["residual"], 2e-13)

    def test_history_and_injection(self):
        h, v, _ = chains(2)
        for key, times, slots in circuits(1, 1):
            if key not in ("feedback", "initial_fill"):
                continue
            ds = {x: expm(-.25j*(h+v)*x) for x in (0., .125, .375, 1.)}
            row = simulate(ds, inputs(2), 1, times, slots)
            self.assertEqual(row["records"], 8 if key == "feedback" else 1)
            if key == "initial_fill":
                self.assertGreater(row["extra_device_mass_est"], .9999)

    def test_tables_and_replay(self):
        rows = table("controls")
        self.assertEqual(len(rows), 966+len(TIMES)*len(DEVICES)*26)
        self.assertGreater(max(abs(float(r["S_est"])-float(r["Q_est"])) for r in rows), .1)
        for r in rows:
            cap = min(1, 4*int(r["M"])*(int(r["E_hi_units"])/S)**2)
            self.assertLessEqual(max(float(r[k]) for k in ("S_est", "Q_est")), cap+2e-10)
            if r["family"] == "matched":
                self.assertAlmostEqual(float(r["F_archive_est"]), float(r["Q_est"]), 10)

    def test_outside_scope(self):
        rows = outside_model()
        self.assertEqual(sum(r["classification"] == "proof_gap_only" for r in rows), 2)
        for r in rows:
            if r["case"] == "global_parity_source_receiver":
                self.assertAlmostEqual(r["observed_est"], math.sin(r["t"]), 13)
            if r["case"] == "source_interior":
                z = r["t"]/math.sqrt(8)
                self.assertAlmostEqual(r["observed_est"], 2*math.sqrt(2)*math.sin(z)**3*math.cos(z), 13)
            if r["classification"] == "proof_gap_only":
                self.assertGreater(r["commutator_outside_span"], 1.)

    def test_verified_brackets(self):
        rows = certification()
        self.assertEqual(len(rows), 5)
        for r in rows:
            self.assertEqual(r["root_hi_ticks"]-r["root_lo_ticks"], 1)
            self.assertGreater(r["witness_lo_units"], S*Fraction(r["epsilon"]))
            self.assertLess(r["root_lo_ticks"]/T, r["witness_ticks"]/T)
        self.assertEqual(rows[-2]["root_lo_ticks"], 80242829076914)
        self.assertEqual(rows[-1]["root_lo_ticks"], 79414160062590)


if __name__ == "__main__":
    unittest.main()
