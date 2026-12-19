"""Regression tests for the 023B clock, independent channels and review evidence."""
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
from math import inf, nextafter
import sys
import unittest
import numpy as np
from experiments.experiment_022_protocol import Phase, PolicyError
from experiments.experiment_023b_clock import fixture
from experiments.experiment_023b_physics import (
    T, clocks, high_precision, fock, passive, repeat_risk, transfer, budgets)
from experiments.experiment_023b_channels import (
    whole, enumerate_block, channels, corrections)
from experiments.experiment_023b_research_review import read
from experiments.experiment_023b_ensemble import windows


class ClockTests(unittest.TestCase):
    def test_large_origin_cannot_release(self):
        for origin in (2.**29,2.**61,sys.float_info.max):
            with self.subTest(origin=origin):
                s,r,b,_ = fixture(origin)
                if origin==2.**61:
                    self.assertEqual(origin+s.release_time,origin)
                with self.assertRaises(PolicyError):
                    s.start_clock(s.session,r)
                s.advance_clock(s.session,r,origin)
                self.assertIsNone(s.scheduled_at)
                self.assertIs(s.phase,Phase.ACCEPTED)
                with self.assertRaises(PolicyError):
                    s.forced_result(s.session,b)

    def test_first_allowed_timestamp(self):
        for origin in (0.,.1,20.,1e6,2.**28):
            with self.subTest(origin=origin):
                s,r,b,w = fixture(origin)
                s.start_clock(s.session,r)
                due = s.scheduled_at
                exact = Fraction(origin)+Fraction(s.release_time)
                before = nextafter(due,-inf)
                self.assertLess(Fraction(before),exact)
                self.assertGreaterEqual(Fraction(due),exact)
                for v in (origin,origin,nextafter(origin,inf),before):
                    s.advance_clock(s.session,r,v)
                    self.assertIs(s.phase,Phase.RUNNING)
                s.advance_clock(s.session,r,due)
                first = s.forced_result(s.session,b)
                self.assertEqual(first.preimage,w)
                for v in (due,nextafter(due,inf)):
                    s.advance_clock(s.session,r,v)
                    self.assertIs(s.forced_result(s.session,b),first)

    def test_bad_timestamps_do_not_mutate(self):
        s,r,b,w = fixture(20.)
        s.start_clock(s.session,r)
        s.advance_clock(s.session,r,21.)
        for bad in (float('nan'),inf,-inf,20.,19.,-1.,2**61+1,2**1100,True,'120',None,np.array([500.])):
            with self.subTest(bad=bad):
                with self.assertRaises(PolicyError):
                    s.advance_clock(s.session,r,bad)
                self.assertEqual(s.elapsed,1.)
                self.assertIs(s.phase,Phase.RUNNING)
        s.advance_clock(s.session,r,nextafter(s.scheduled_at,inf))
        self.assertEqual(s.forced_result(s.session,b).preimage,w)


class ReviewTests(unittest.TestCase):
    def check(self,label,residual):
        self.assertLessEqual(residual,5e-10,label)

    def test_many_body_transfer(self):
        rows = []
        for L in (2,3,4):
            fock(L,rows,self.check)
        self.assertEqual(len(rows),6)
        self.assertEqual(max(r['dimension'] for r in rows),256)
        self.assertAlmostEqual(transfer(T),1.)
        self.assertLess(transfer(2*T),1e-100)

    def test_distance_coverage(self):
        for M,pct in ((1,.842180397764),(771,.743107101583),(1548,.735002015253)):
            t = clocks(M)
            self.assertAlmostEqual(t['passive']/T,pct,11)
            self.assertAlmostEqual(passive(transfer(t['passive']),M),.02,12)
            self.assertAlmostEqual(2*M*(t['quadratic']/64)**63,.02,12)
            self.assertAlmostEqual(M*(t['general']/16)**63,.02,12)
        self.assertGreater(passive(1e-30,771),0)
        self.assertEqual(passive(1.,0),0)

    def test_high_precision_gap(self):
        hide,end,gap = high_precision(771)
        self.assertEqual(float(end),T)
        self.assertAlmostEqual(float(hide),53.5312866851236,12)
        self.assertTrue(str(gap).startswith('46.99967822974978365168'))
        self.assertNotEqual(gap,47)

    def test_shortening_and_inversion(self):
        for w in range(1,5):
            counts,stats = enumerate_block(w)
            self.assertEqual(stats['minimum'],4)
            self.assertEqual(stats['diameter'],8 if w==4 else 4)
            self.assertEqual(sum(counts.values()),3**(w+4))
        self.assertEqual(whole('hamming4',(0.,1.,0.)),(0.,1.,0.))
        self.assertEqual(whole('hamming4',(0.,0.,1.)),(0.,0.,1.))

    def test_condition_before_decoding(self):
        data = defaultdict(list)
        self.assertEqual(channels(data,self.check,read)['hamming4'],(517,516))
        rows = {(x['channel'][0],x['code']):x for x in data['channels']}
        self.assertAlmostEqual(rows['D','uncoded']['complete'],.162582511881,10)
        self.assertAlmostEqual(rows['D','hamming4']['complete'],.999932803629,10)
        self.assertLess(rows['E','uncoded']['complete'],rows['D','uncoded']['complete'])
        self.assertGreater(rows['E','hamming4']['complete'],rows['D','hamming4']['complete'])

    def test_phase_inventory_and_ranks(self):
        data = defaultdict(list)
        corrections(data,self.check,read)
        self.assertEqual(sum(x['flagged_in_023'] for x in data['phase_corrections']),222)
        self.assertFalse(any(x['changed'] for x in data['phase_rankings']))
        self.assertLess(max(x['precision_difference'] for x in data['phase_grid']),Decimal('1e-30'))

    def test_tradeoff_and_repetition(self):
        data = defaultdict(list)
        budgets(data,self.check,read,{'uncoded':(257,257),'hamming4':(517,516)})
        self.assertEqual([x['a'] for x in data['budgets'] if x['K']==8 and x['pareto_fixed_K']
                          and x['code']=='uncoded'],[4,5,6,7])
        self.assertAlmostEqual(float(repeat_risk(56,100)[0]),float(1-Fraction(55,56)**100),15)
        self.assertGreater(Decimal(repeat_risk(56,1000000)[1]),0)

    def test_first_eligible_window(self):
        i,runs = windows(np.arange(7)/4,[.5,.51,.52,.55,.6,.6,.6],[0.,0.,.96,.9,.95,.95,.97])
        self.assertEqual((i,runs),(1,[(4,6)]))

    def test_archive_exception_identity(self):
        rows = read('015b_sweep')
        for profile,original in (('009',{43,73}),('015',{71,101})):
            runs = {(int(r['seed']),float(r['g'])):float(r['frozen_R_lock']) for r in rows
                    if r['profile'].startswith(profile) and r['normalization']=='fixed_link_rms'
                    and r['seed']!='7' and float(r['g']) in (0.,1.)}
            self.assertEqual(len(runs),40)
            self.assertEqual({s for s,g in runs if g==0 and runs[s,g]<runs[s,1]},original)


if __name__=='__main__':
    unittest.main()
