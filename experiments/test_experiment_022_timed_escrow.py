"""Integrated escrow, physical certificate, and adversarial regression tests."""

import math
import unittest

import numpy as np

from experiments.experiment_018_physics import Path as ParticlePath, engineered, transfer
from experiments.experiment_020_multibit_timelock import endpoint, pack_payload, pair_active, unpack_payload
from experiments.experiment_021_protocol import PolicyError, tag
from experiments.experiment_022_protocol import Phase, SessionRegistry
from experiments.experiment_022_timed_escrow import (
    TABLES, any_success, audit_default, classical_study, demo_study, noisy_study, quantum_study,
    repeated_risk, resource_study, setup_batch,
)


class EscrowTests(unittest.TestCase):
    def test_custody_commit_order_and_terminal_lifecycle(self):
        s,alice,router,bob = SessionRegistry().setup('ordered',K=4,a=2,k=4,length=4)
        w = pack_payload([1,0,1,0])
        with self.assertRaises(PolicyError):
            s.challenge('ordered',router)
        words = s.prepare('ordered',alice,w,np.random.default_rng(21))
        with self.assertRaises(PolicyError):
            s.commit('ordered',alice)
        with self.assertRaises(PolicyError):
            s.deposit('ordered',alice,{'foreign':next(iter(words.values()))})
        s.deposit('ordered',alice,words)
        self.assertIs(s.phase,Phase.CUSTODY)
        with self.assertRaises(PolicyError):
            s.challenge('ordered',router)
        self.assertTrue(s.commit('ordered',alice))
        with self.assertRaises(PolicyError):
            s.deposit('ordered',alice,words)
        with self.assertRaises(PolicyError):
            s.start_clock('ordered',router)
        self.assertTrue(audit_default(s,alice,router))
        self.assertEqual(s.voluntary_open('ordered',alice,w).preimage,w)
        s.start_clock('ordered',router)
        s.advance_clock('ordered',router,s.scheduled_at)
        self.assertIs(s.phase,Phase.RELEASED)
        s.terminate('ordered',router)
        self.assertIs(s.phase,Phase.TERMINATED)
        self.assertEqual(s.forced_result('ordered',bob).preimage,w)
        with self.assertRaises(PolicyError):
            s.voluntary_open('ordered',alice,w)

    def test_authenticated_sessions_and_reuse_policy(self):
        reg = SessionRegistry(max_attempts=2)
        s,a,r,b,w = setup_batch('same',registry=reg)
        _,a2,r2,b2,_ = setup_batch('other',registry=reg)
        with self.assertRaises(PolicyError):
            reg.setup('same')
        with self.assertRaises(PolicyError):
            reg.setup('third')
        with self.assertRaises(PolicyError):
            s.challenge('other',r)
        with self.assertRaises(PolicyError):
            s.challenge('same',r2)
        with self.assertRaises(PolicyError):
            s.challenge('same',b)
        self.assertTrue(audit_default(s,a,r))
        with self.assertRaises(PolicyError):
            s.voluntary_open('same',a2,w)
        s.start_clock('same',r)
        s.advance_clock('same',r,s.scheduled_at)
        with self.assertRaises(PolicyError):
            s.forced_result('same',b2)

    def test_clock_and_autonomous_whole_preimage(self):
        for code in ('uncoded','hamming4'):
            for variant in ('ideal','hash'):
                name = f'{code}-{variant}'
                s,a,r,b,w = setup_batch(name,code,variant)
                s.advance_clock(name,r,20.)
                self.assertIsNone(s.elapsed)
                self.assertTrue(audit_default(s,a,r))
                s.start_clock(name,r)
                self.assertEqual(s.elapsed,0.)
                self.assertAlmostEqual(s.scheduled_at,20.+s.release_time)
                voluntary = s.voluntary_open(name,a,w)
                s.disconnect(name,a)
                with self.assertRaises(PolicyError):
                    s.start_clock(name,r)
                with self.assertRaises(PolicyError):
                    s.advance_clock(name,r,19.)
                with self.assertRaises(PolicyError):
                    s.advance_clock(name,b,s.scheduled_at)
                s.advance_clock(name,r,np.nextafter(s.scheduled_at,-np.inf))
                with self.assertRaises(PolicyError):
                    s.forced_result(name,b)
                s.advance_clock(name,r,s.scheduled_at+1.)
                force = s.forced_result(name,b)
                self.assertEqual(force.preimage,w)
                self.assertEqual(force.preimage,voluntary.preimage)
                self.assertEqual(len(unpack_payload(force.preimage)),257)
                self.assertEqual(force.distinct_valid,1)

    def test_serialization_rejection_is_nondestructive(self):
        s,a,r,b,w = setup_batch('opening')
        self.assertTrue(audit_default(s,a,r))
        s.start_clock('opening',r)
        public = s.public_record('opening')
        for malformed in (b'',w[:-1],w[:-1]+bytes([w[-1]|1]),pack_payload([0,1,0])):
            self.assertEqual(s.voluntary_open('opening',a,malformed).decision,'malformed')
        bits = unpack_payload(w)
        for bit in (0,256):
            changed = bits.copy()
            changed[bit] ^= 1
            self.assertEqual(s.voluntary_open('opening',a,pack_payload(changed)).decision,'rejected')
        self.assertEqual(public,s.public_record('opening'))
        for _ in range(2):
            self.assertEqual(s.voluntary_open('opening',a,w).preimage,w)
        self.assertEqual(s.voluntary_result('opening',b).preimage,w)
        with self.assertRaises(PolicyError):
            s.voluntary_result('opening',a)
        s.advance_clock('opening',r,s.scheduled_at)
        self.assertEqual(s.forced_result('opening',b).preimage,w)

    def test_selective_openings_and_required_masks(self):
        s,a,r,b,_ = setup_batch('audit')
        selected = s.challenge('audit',r,lambda n:0)
        self.assertEqual(selected,frozenset(s.identifiers[:5]))
        with self.assertRaises(PolicyError):
            s.challenge('audit',r,lambda n:0)
        with self.assertRaises(PolicyError):
            s.audit_source('audit',r,s.identifiers[-1])
        for i in s.identifiers:
            if i in selected:
                with self.assertRaises(PolicyError):
                    s.audit_source('audit',r,i)
                s.disclose('audit',a,i,'masked')
                with self.assertRaises(PolicyError):
                    s.disclose('audit',a,i,'mask')
                self.assertTrue(s.audit_source('audit',r,i))
                with self.assertRaises(PolicyError):
                    s.audit_source('audit',r,i)
            elif i!=s.identifiers[-1]:
                s.disclose('audit',a,i,'mask')
        self.assertFalse(s.finalize('audit',r))
        self.assertIs(s.phase,Phase.ABORTED)
        with self.assertRaises(PolicyError):
            s.start_clock('audit',r)
        s.terminate('audit',r)
        with self.assertRaises(PolicyError):
            s.forced_result('audit',b)

    def test_malformed_relation_and_deposit_copy_isolation(self):
        s,a,r,_ = SessionRegistry().setup('bad-relation',K=3,a=1,k=4,length=2)
        labels = np.zeros((3,4),np.uint8)
        words = s.prepare('bad-relation',a,pack_payload([1,0,1,1]),np.random.default_rng(13),labels=(labels,labels))
        s.deposit('bad-relation',a,words)
        self.assertFalse(s.commit('bad-relation',a))
        with self.assertRaises(PolicyError):
            s.challenge('bad-relation',r)
        s,a,r,b = SessionRegistry().setup('copy',K=3,a=1,k=4,length=2)
        w = pack_payload([1,1,0,1])
        words = s.prepare('copy',a,w,np.random.default_rng(14))
        s.deposit('copy',a,words)
        for x in words.values():
            x[:] ^= 1
        self.assertTrue(s.commit('copy',a))
        self.assertTrue(audit_default(s,a,r))
        s.start_clock('copy',r)
        s.advance_clock('copy',r,s.scheduled_at)
        self.assertEqual(s.forced_result('copy',b).preimage,w)

    def test_full_security_and_resource_calculations(self):
        data,checks = {k:[] for k in TABLES},{}
        resource_study(data,checks)
        classical_study(data,checks)
        for row in data['resources']:
            self.assertEqual(row['cells'],64*row['chains'])
            self.assertEqual(row['complex_modes'],2*row['cells'])
            self.assertEqual(row['majoranas'],4*row['cells'])
            self.assertEqual(row['bob_complex_modes']+row['protected_complex_modes'],
                             2*64*row['r']*(row['chains']//row['K']))
            self.assertLess(row['T_hide'],row['T_complete95'])
            self.assertLess(row['T_complete95'],row['T_release'])
        omega,J = engineered(64)
        t,T = endpoint(J,3*257,.02),np.pi/(2*omega)
        self.assertAlmostEqual(float(pair_active(t,J,3*257)),.02)
        self.assertAlmostEqual(float(ParticlePath(J).probability(T)),1.)
        self.assertAlmostEqual(float(transfer(T,omega,63)),1.)
        self.assertEqual([r['known_preimage_TV'] for r in data['classical']],[0.,1.])
        s,_,_,_,w = setup_batch('digest',variant='hash')
        self.assertEqual(s.public_record('digest')['commitment'],tag('preimage','digest','',unpack_payload(w)))
        self.assertLess(max(checks.values()),1e-10)

    def test_quantum_witnesses_and_repeated_risk(self):
        data,checks = {k:[] for k in TABLES},{}
        quantum_study(data,checks)
        self.assertLess(max(checks.values()),1e-10)
        entangled = next(r for r in data['quantum'] if r.get('attack')=='entangled saturator')
        self.assertAlmostEqual(entangled['joint_fail'],1/math.comb(4,2))
        self.assertAlmostEqual(entangled['fail_given_accept'],1.)
        mixture = next(r for r in data['quantum'] if r.get('attack')=='correlated mixture')
        selective = next(r for r in data['quantum'] if r.get('attack')=='selective abort')
        self.assertAlmostEqual(selective['joint_fail'],mixture['joint_fail'])
        self.assertGreater(selective['fail_given_accept'],mixture['fail_given_accept'])
        e = 1/56
        self.assertEqual(repeated_risk(e,0),(0.,0.))
        union,independent = repeated_risk(e,10)
        self.assertAlmostEqual(union,10*e)
        self.assertAlmostEqual(independent,1-(1-e)**10)
        self.assertLess(independent,union)

    def test_noisy_archives_and_fault_aware_verification(self):
        data,checks = {k:[] for k in TABLES},{}
        noisy_study(data,checks)
        for row in data['noisy_release']:
            self.assertAlmostEqual(row['single_exact']+row['single_declared_fail']+row['single_undetected'],1.)
            self.assertAlmostEqual(row['ideal_validated_exact']+row['ideal_declared_fail']+row['ideal_undetected'],1.)
            if row['scenario']=='shared detector fault':
                self.assertAlmostEqual(row['first_decoder_only_undetected'],.01)
                self.assertAlmostEqual(row['ideal_declared_fail'],.01)
                self.assertEqual(row['ideal_undetected'],0.)
        self.assertLess(max(checks.values()),1e-10)
        self.assertAlmostEqual(any_success(.5,3),.875)
        for variant in ('ideal','hash'):
            s,a,r,b,_ = setup_batch(f'fault-{variant}','hamming4',variant,channel=(0.,1.,0.))
            self.assertTrue(audit_default(s,a,r))
            s.start_clock(s.session,r)
            s.advance_clock(s.session,r,s.scheduled_at)
            self.assertEqual(s.forced_result(s.session,b).decision,'failed')
            self.assertIsNone(s.forced_result(s.session,b).preimage)

    def test_complete_attack_matrix(self):
        data,checks = {k:[] for k in TABLES},{}
        demo_study(data,checks)
        self.assertLess(max(checks.values()),1e-10)
        successful_both = [r for r in data['demonstrations'] if r['scenario']=='C both paths']
        self.assertEqual(len(successful_both),4)
        self.assertTrue(all(r['agree'] and r['exact_complete_preimage'] for r in successful_both))
        targets = [r for r in data['attacks'] if r['attack']=='multiple inconsistent payloads']
        self.assertEqual([r['outcome'] for r in targets],['failed','failed'])
        injected = next(r for r in data['demonstrations'] if r['variant']=='injected')
        self.assertEqual(injected['forced'],'binding failure')


if __name__=='__main__':
    unittest.main()
