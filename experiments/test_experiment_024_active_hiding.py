"""Independent identities, end-to-end replay and negative controls for 024."""
import csv
from decimal import Decimal, localcontext
from fractions import Fraction
import json
import math
import unittest

import numpy as np
from scipy.linalg import expm

from experiments.experiment_024_active_hiding import (
    ROOT, PREFIX, LENGTHS, TARGETS, BUDGETS, baseline, references, shared_phase)
from experiments.experiment_024_enclosure import (
    T, S, Cut, absolute_integral, compare, coupling, METHODS, PI_LO, PI_HI)
from experiments.experiment_024_fock import check_parity, device, attacks
from experiments.experiment_024_comb import check_dual, GRID, processes, trace_first
from experiments.experiment_024_witness import phase_witness


def read(name):
    with (ROOT/"results"/(PREFIX+name+".csv")).open() as f:
        return list(csv.DictReader(f))


class EnclosureTests(unittest.TestCase):
    def test_archive(self):
        a, b = baseline()
        self.assertEqual([a["M"], b["M"]], [771, 1548])
        self.assertAlmostEqual(a["factorial_est"], 53.5312866851, 10)
        self.assertAlmostEqual(b["passive_est"], 73.8904618078, 10)
        self.assertAlmostEqual(b["release_est"], 100.53096491487338, 12)

    def test_coupling_and_pi(self):
        for n in (2, 3, *LENGTHS):
            for i in range(1, n):
                x = coupling(n, i)
                self.assertLessEqual(4*(n*n//4)*x*x, S*S*i*(n-i))
                self.assertGreater(4*(n*n//4)*(x+1)**2, S*S*i*(n-i))
        with localcontext() as ctx:
            ctx.prec = 88
            # Independent Gauss-Legendre iteration.
            a, b, t, p = Decimal(1), 1/Decimal(2).sqrt(), Decimal(".25"), 1
            for _ in range(8):
                a, b, t, p = (a+b)/2, (a*b).sqrt(), t-p*((a-b)/2)**2, 2*p
            pi = Fraction((a+b)**2/(4*t))
            self.assertLess(PI_LO, pi)
            self.assertGreater(PI_HI, pi)

    def test_absolute_polynomial(self):
        for c, exact in (([-S//2, S], Fraction(1, 4)), ([0, -S, S], Fraction(1, 6)),
                         ([-S, 3*S], Fraction(5, 6)), ([0, 0, 0], 0)):
            a, b, _ = absolute_integral(c, 0, T)
            self.assertLessEqual(a, exact*S)
            self.assertGreaterEqual(b, exact*S)
            self.assertLess(b-a, S//10**21)

    def test_closed_forms_through_a_zero(self):
        c, d = Cut(2, 8), Cut(3, 8)
        self.assertGreater(sum(d.splits), 0)
        with localcontext() as ctx:
            ctx.prec = 80
            for x in (0, 1, 3, 5, 12, 24, 26, 30):
                a, b = c.energy(x*T//4)
                self.assertTrue(a <= S*x//8 <= b)
                y = Decimal(x)/8
                cosine = 1+sum((-1)**k*y**(2*k)/math.factorial(2*k) for k in range(1, 65))
                exact = (1-cosine if x <= 25 else 3+cosine)*S
                a, b = d.energy(x*T//4)
                self.assertTrue(a <= exact <= b)

    def test_cut_amplitude(self):
        for n in (4, 8, 16):
            i = np.arange(1, n-1)
            v = np.sqrt(i*(n-i))/n
            h = np.diag(v, 1)+np.diag(v, -1)
            for step, (x, _) in enumerate(Cut(n, n).states):
                self.assertLess(abs(expm(-1j*step*h)[-1, 0]-(-1j)**(n-2)*x/S), 1e-13)

    def test_all_threshold_decisions(self):
        rows = read("thresholds")
        self.assertEqual(len(rows), len(LENGTHS)*len(BUDGETS)*len(TARGETS)*len(METHODS))
        seen = set()
        for n in LENGTHS:
            cut = Cut(n, math.ceil(n*math.pi/2))
            for row in rows:
                if int(row["L"]) != n:
                    continue
                k, m, eps = row["method"], int(row["M"]), Fraction(row["epsilon"])
                self.assertNotIn((n, k, m, eps), seen)
                seen.add((n, k, m, eps))
                a, b = int(row["lo_ticks"]), int(row["hi_ticks"])
                self.assertTrue(0 < b-a <= 2)
                self.assertEqual(compare(k, cut, m, eps, a), -1)
                self.assertEqual(compare(k, cut, m, eps, b), 1)
                self.assertLessEqual(Fraction(row["lo_pct"]), 200*a/(T*n*PI_HI))
                self.assertGreaterEqual(Fraction(row["hi_pct"]), 200*b/(T*n*PI_LO))
                if k in ("general", "factorial", "passive"):
                    self.assertLess(abs(a/T-references(n, m, float(eps))[k]), 2.1e-12)

    def test_integrated_duration(self):
        rows = read("integrated")
        for m, targets in ((771, (63.360219, 72.230890, 72.980428)),
                           (1548, (62.303263, 71.498951, 72.226758))):
            times = {r["method"]: float(r["lo_time"]) for r in rows if int(r["M"]) == m}
            for key, target in zip(("integral", "parity", "source"), targets):
                self.assertLess(abs(times[key]-target), 6e-7)
            self.assertLess(times["source"], times["passive"])


class AdversaryTests(unittest.TestCase):
    def test_full_fock(self):
        for n in (2, 3, 4):
            self.assertLess(check_parity(n, .8)["decomposition"], 2e-12)
        rows = attacks(2)
        self.assertGreater(max(r["excess_particle_mass_est"] for r in rows), .5)
        self.assertTrue(any(r["records"] == 8 for r in rows))
        self.assertTrue(any(r["D_est"] > r["passive_est"]+.001 for r in rows))
        for r in rows:
            if r["strategy"] == "shared_phase" and r["L"] != 3:
                value = shared_phase(r["L"], r["M"], r["t"], .5, math.pi/4)
                self.assertAlmostEqual(value, r["D_est"], 12)

    def test_parity_required_for_reduced_cancellation(self):
        # A correlated fixed-total-parity superposition can retain a first-order term.
        _, _, h, inputs, _ = device(2)
        x = np.eye(16, dtype=complex)[:, inputs[0]]
        y = np.eye(16, dtype=complex)[:, 2]
        u = expm(-1e-4j*h)
        p = [abs((u@(x+s*1j*y))[2])**2/2 for s in (-1, 1)]
        self.assertGreater(abs(p[0]-p[1]), 9e-5)

    def test_strategy_causality_and_identity_wire(self):
        # Contract the unnormalized identity channel on the open wire.
        v = np.eye(4).ravel()
        a = np.kron(np.eye(4), v[:, None])
        for t in (.5, 1., 2.):
            d, residual = processes(t)
            self.assertLess(residual, 1e-10)
            diff = a.T@d.astype(float)@a/GRID
            self.assertLess(abs(np.trace(diff)), 1e-10)
            self.assertAlmostEqual(sum(abs(np.linalg.eigvalsh(diff)))/2, math.sin(t/2)**2, 10)
        self.assertTrue(np.array_equal(trace_first(np.eye(16), 4), 4*np.eye(4)))

    def test_repaired_duals_and_tampering(self):
        duals = json.loads((ROOT/"results"/(PREFIX+"duals.json")).read_text())
        for r, witness in zip(read("strategy"), duals, strict=True):
            delta, _ = processes(witness["t"])
            z, y = [np.array(witness[k], dtype=object) for k in ("z", "y")]
            self.assertTrue(check_dual(delta, z, y, witness["margin"]))
            self.assertFalse(check_dual(delta, z, y*0, witness["margin"]))
            self.assertEqual(y.trace(), int(r["repaired_dual_numerator"]))
            self.assertLessEqual(float(r["achieved_D_est"]), y.trace()/GRID)
            self.assertLess(abs(float(r["signed_gap"])), 1e-6)

    def test_witnesses(self):
        rows = read("witnesses")
        self.assertEqual(len(rows), 147)
        for r in rows:
            n, m = int(r["L"]), int(r["M"])
            a, k = Fraction(r["pulse_ratio"]), int(r["phase_pi_over_16"])
            t = int(r["deadline_ticks"])
            lo, hi = phase_witness(n, m, t, a, k)
            self.assertTrue(lo > S*Fraction(r["epsilon"]))
            self.assertEqual(lo, int(r["D_lo_units"]))
            self.assertLess(hi-lo, S//10**31)
            val = shared_phase(n, m, t/T, float(a), k*math.pi/16)
            self.assertLess(abs(val-lo/S), 1e-11)


if __name__ == "__main__":
    unittest.main()
