"""Coding, product preparation and whole-payload security regressions."""

import unittest

import numpy as np

from experiments.experiment_018_physics import engineered, transfer
from experiments.experiment_020_channels import aggregate, conditional
from experiments.experiment_020_codes import channel_of, decode, encode, generator, gf2_rank, parameters, reliability
from experiments.experiment_020_multibit_timelock import (
    archives, corrected_endpoint, cq_upper, endpoint, joint_physics, pack_payload, pair_active,
    passive_pair, physical_resources, release_demo, unpack_payload,
)


class MultibitTests(unittest.TestCase):
    def test_independent_errors_erasures_and_hamming(self):
        self.assertAlmostEqual(float(reliability(channel_of(.79),12,'uncoded')['complete']),.79**12)
        self.assertAlmostEqual(float(reliability(channel_of(.79),12,'repeat3')['complete']),(1-.21**3)**12)
        payload = np.array([0,1,1,0])
        c = encode(payload,'hamming4')
        obs = c.copy()
        obs[0] = 1-obs[0]
        obs[2] = -1
        self.assertTrue(np.array_equal(decode(obs,4,'hamming4'),payload))
        c[:3] = -1
        self.assertTrue(np.array_equal(decode(c,4,'hamming4'),payload))
        self.assertEqual(gf2_rank(generator('hamming4',4)[:,3:]),4)
        t = reliability(channel_of(1.,1.),257,'hamming4')
        self.assertEqual(float(t['undetected']),1.)
        self.assertEqual(float(reliability(channel_of(1.,1.),257,'parity8')['failure']),1.)

    def test_diameter_composition_and_device_correction(self):
        _,J = engineered(64)
        h,n = (parameters(257,'parity8')[k] for k in ('diameter','n'))
        self.assertEqual((h,n),(258,290))
        t = endpoint(J,h,.02)
        self.assertAlmostEqual(float(pair_active(t,J,h)),.02)
        a,b = cq_upper(t,J,n,h,257)
        self.assertLessEqual(float(b),float(a))
        self.assertLess(float(a),.02)
        kt = 1e-5
        global_time = corrected_endpoint(J,h,.02,n*kt)
        local_time = corrected_endpoint(J,h,.02,h*kt)
        self.assertLess(global_time,local_time)
        self.assertAlmostEqual(float(pair_active(local_time,J,h))+2*h*kt*local_time,.02)
        self.assertAlmostEqual(float(passive_pair(.1,3)),1-.9**3)

    def test_shared_averaging_and_clock(self):
        ch,w,*_ = conditional(8,'shared detector fault',.01)
        a = aggregate(ch,w,8,'uncoded','shared','shared detector fault')
        b = aggregate(ch,w,8,'uncoded','independent','shared detector fault')
        self.assertAlmostEqual(a['complete'],.99)
        self.assertAlmostEqual(a['undetected'],.01)
        self.assertAlmostEqual(b['complete'],.99**8)
        self.assertLessEqual(b['symbol_union_lower'],b['complete'])

    def test_serialization_resource_count_and_ideal_preimage(self):
        payload = np.r_[0,np.random.default_rng(20).integers(0,2,256)]
        ser = pack_payload(payload)
        self.assertEqual(len(ser),48)
        self.assertTrue(np.array_equal(unpack_payload(ser),payload))
        with self.assertRaises(ValueError):
            unpack_payload(ser[:-1]+bytes([ser[-1]|1]))
        self.assertNotEqual(pack_payload([1]),pack_payload([1,0]))
        r = release_demo(payload,'hamming4',64,20,diagnostic=True)
        self.assertTrue(r['exact'])
        self.assertEqual(r['input_sha256'],r['recovered_sha256'])
        self.assertEqual(physical_resources(257,'uncoded',64)['complex_modes'],2*64*257)

    def test_regressions_and_joint_physical_states(self):
        out,checks = {'joint':[],'archive':[]},{}
        archives(out,checks)
        joint_physics(out,checks)
        self.assertLess(max(checks.values()),1e-9)
        self.assertTrue(any(row['kind']=='coherent parity probe' for row in out['joint']))


if __name__=='__main__':
    unittest.main()
