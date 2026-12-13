"""Operator, transcript, fault, and archival controls for Experiment 021."""

from collections import Counter
from itertools import combinations, product
from math import comb
import unittest

import numpy as np

from experiments.experiment_018_physics import engineered, physical_chain
from experiments.experiment_017_strategies import Evolution
from experiments.experiment_020_codes import encode, parameters
from experiments.experiment_020_multibit_timelock import pair_active, record
from experiments.experiment_021_operators import (
    averaged, binomial_soundness, conditional_bound, fock_study, ket, noisy_bounds, projector,
)
from experiments.experiment_021_physical_admission import (
    CODES, TABLES, archive_study, budget, budget_sweep, protocol_study,
)
from experiments.experiment_021_protocol import (
    LockedAudit, PolicyError, Receipt, expected_codeword, fixture_relation, force_candidates,
    masks, tag, transcript_check,
)


class PhysicalAdmissionTests(unittest.TestCase):
    def test_exact_codeword_preparation_and_mirror(self):
        omega,links = engineered(2)
        chain = physical_chain(links)
        U = Evolution.build(chain.H).at(np.pi/(2*omega))
        outputs = chain.marginals(U@chain.initial)
        for code in CODES:
            bits = np.array([0,1,0,1],dtype=np.int8)
            for bit in set(encode(bits,code)):
                prepared = chain.initial[:,bit]
                P = projector(prepared)
                Q = np.eye(len(P))-P
                self.assertAlmostEqual(np.trace(P),1.)
                np.testing.assert_allclose(P@P,P,atol=1e-12)
                np.testing.assert_allclose(P@Q,0.,atol=1e-12)
                self.assertGreaterEqual(np.linalg.eigvalsh(Q)[0],-1e-12)
                self.assertAlmostEqual(float(outputs[bit][2-bit,2-bit].real),1.)

    def test_orthogonal_patterns_and_exact_quantum_saturator(self):
        P = np.diag([1.,0.])
        Q = np.eye(2)-P
        for K,a in ((2,1),(4,1),(4,2),(5,3)):
            subsets = list(combinations(range(K),a))
            effects = []
            for S in subsets:
                term = np.ones((1,1))
                for j in range(K):
                    term = np.kron(term,P if j in S else Q)
                effects.append(term)
            for E,F in combinations(effects,2):
                np.testing.assert_array_equal(E@F,np.zeros_like(E))
            A = averaged(K,a,P,Q)
            self.assertAlmostEqual(np.linalg.eigvalsh(A)[-1],1/comb(K,a))
            self.assertAlmostEqual(binomial_soundness(K,a),1/comb(K,a))
        a = averaged(4,2,P,Q)
        accepting = averaged(4,2,P,np.eye(2))
        v = (ket([0,0,1,1])+1j*ket([1,1,0,0]))/np.sqrt(2)
        p = float(np.vdot(v,accepting@v).real)
        q = float(np.vdot(v,a@v).real)
        self.assertAlmostEqual(q,1/6)
        self.assertAlmostEqual(q/p,1.)
        self.assertEqual(conditional_bound(1/6,0.),None)
        self.assertEqual(conditional_bound(1/6,1/6),1.)
        self.assertAlmostEqual(conditional_bound(1/6,1/2),1/3)
        u,w = ket([0,0,0,0]),ket([1,1,1,1])
        ghz = (u+w)/np.sqrt(2)
        mixture = (projector(u)+projector(w))/2
        self.assertAlmostEqual(np.vdot(ghz,accepting@ghz).real,np.trace(mixture@accepting).real)
        self.assertEqual(float(np.trace(mixture@a).real),0.)

    def test_fock_release_connection_noise_and_bulk(self):
        controls,spectra,checks = [],[],{}
        fock_study(controls,spectra,record,checks)
        self.assertLess(max(checks.values()),1e-10)
        row = next(r for r in controls if r['test']=='extra background two excitations')
        self.assertEqual(row['source_only'],1.)
        self.assertEqual(row['full_projector'],0.)
        self.assertAlmostEqual(row['exact_release'],1.)
        for r in spectra:
            self.assertLessEqual(r['spectral'],r['proven']+1e-10)

    def test_coherent_bounds_and_shared_fault_floor(self):
        P = np.diag([1.,0.])
        Q = np.eye(2)-P
        alpha = 1e-3
        E = np.diag([1-alpha,alpha])
        for eta in (0.,1e-6,.009,.25):
            F = projector(np.array([np.sqrt(eta),1j*np.sqrt(1-eta)]))
            self.assertAlmostEqual(np.linalg.eigvalsh(F-Q)[-1],np.sqrt(eta))
            for K,a in ((2,1),(4,2),(5,1)):
                exact = np.linalg.eigvalsh(averaged(K,a,E,F))[-1]
                self.assertLessEqual(exact,noisy_bounds(K,a,alpha,eta)['proven']+1e-12)
        local = binomial_soundness(32,16)
        self.assertGreater(.01+.99*local,1e6*local)

    def test_masks_validation_and_serialization(self):
        w = np.array([0,1,0,1,1],dtype=np.int8)
        y,d = masks(w,np.random.default_rng(81),4)
        np.testing.assert_array_equal(y^d,np.broadcast_to(w,y.shape))
        self.assertEqual(transcript_check(4,2),(0.,1.))
        self.assertNotEqual(tag('mask','ab','c',w),tag('mask','a','bc',w))
        self.assertNotEqual(tag('mask','a','b',w),tag('masked','a','b',w))
        self.assertNotEqual(tag('masked','a','b',[0]),tag('masked','a','b',[0,0]))
        C = tag('preimage','a','',w)
        self.assertTrue(fixture_relation(C,'a',zip(y,d)))
        self.assertFalse(fixture_relation(C,'a',zip(y,np.roll(d,1,axis=0))))
        for code in CODES:
            correct = encode(y[1],code)
            wrong = encode(y[0]^1,code)
            self.assertTrue(expected_codeword(correct,y[1],code))
            self.assertFalse(expected_codeword(wrong,y[0],code))
            result = force_candidates([wrong,correct],d[:2],len(w),code,
                lambda trial: tag('preimage','a','',trial)==C)
            self.assertEqual(result['decision'],'recovered')
            np.testing.assert_array_equal(result['preimage'],w)
            self.assertEqual(result['rejected'],1)
            result = force_candidates([wrong,correct],d[:2],len(w),code,lambda trial: True)
            self.assertEqual(result['decision'],'binding failure')
            self.assertIsNone(result['preimage'])

    def test_uniform_immutable_challenge_and_role_authentication(self):
        def receipts(shift):
            return [Receipt(i,tag('masked','b',i,[(j+shift)%2]),tag('mask','b',i,[j%2]))
                    for j,i in enumerate('abcd')]
        for shift in (0,1):
            histogram = Counter()
            for choices in product(range(4),range(3)):
                gate = LockedAudit('b',receipts(shift),2,True)
                histogram[gate.challenge(lambda n,draw=iter(choices):next(draw))] += 1
                with self.assertRaises(PolicyError):
                    gate.challenge()
            self.assertEqual(set(histogram.values()),{2})
            self.assertEqual(len(histogram),6)
        gate = LockedAudit('b',receipts(0),2,True)
        with self.assertRaises(PolicyError):
            gate.open('a','mask',[0])
        gate.challenge(lambda n:0)
        with self.assertRaises(PolicyError):
            gate.open('c','masked',[0])
        with self.assertRaises(PolicyError):
            gate.open('c','mask',[1])
        self.assertFalse(gate.accepted())
        with self.assertRaises(PolicyError):
            LockedAudit('b',[receipts(0)[0]]*4,2,True)

    def test_whole_payload_composition_and_cost(self):
        omega,links = engineered(64)
        for code in CODES:
            one = budget(2,1,code)
            three = budget(8,5,code)
            n = parameters(257,code)['n']
            self.assertEqual(three['chains'],8*n)
            self.assertEqual(three['complex_modes'],2*64*8*n)
            self.assertEqual(three['majoranas'],4*64*8*n)
            self.assertLess(three['certified_post'],one['certified_post'])
            self.assertAlmostEqual(pair_active(three['certified_post'],links,3*three['diameter']),.02)
            self.assertAlmostEqual(three['perfect_clock'],np.pi/(2*omega))
        data = {k:[] for k in TABLES}
        budget_sweep(data)
        for row in data['targets']:
            self.assertLessEqual(row['ideal'],row['target'])
            K = row['K']-1
            self.assertGreater(1/comb(K,K//2),row['target'])

    def test_experiment_014_and_020_regressions(self):
        out,checks = [],{}
        archive_study(out,checks)
        self.assertLess(max(checks.values()),1e-10)
        self.assertAlmostEqual(out[0]['replay'],1.)
        self.assertAlmostEqual(out[1]['replay'],.95)
        self.assertAlmostEqual(out[2]['archived'],.8342557873475512)
        self.assertAlmostEqual(out[3]['archived'],.883531287170025)
        self.assertAlmostEqual(out[4]['archived'],.8827313472820107)
        inversion = [r for r in out if 'shared inversion' in r['reference'] and r['observable']=='undetected']
        self.assertEqual([r['replay'] for r in inversion],[.01,.01])
        rows,detectors = [],[]
        protocol_study(rows,detectors,checks)
        self.assertLess(max(checks.values()),1e-10)
        for r in detectors:
            if r['scenario']=='inverted physical symbols with inverted audit detector':
                self.assertTrue(r['audit_accepts'])
                self.assertEqual(r['decision'],'failed')


if __name__=='__main__':
    unittest.main()
