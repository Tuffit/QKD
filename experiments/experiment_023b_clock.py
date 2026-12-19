"""Exercise the corrected trusted timestamp interface on admitted sessions."""
from fractions import Fraction
from math import inf, nextafter, ulp
import sys
import numpy as np
from experiments.experiment_020_multibit_timelock import pack_payload
from experiments.experiment_022_protocol import SessionRegistry, PolicyError, Phase


def fixture(origin):
    rng = np.random.default_rng(23002)
    key = 'clock-model'
    s,a,r,b = SessionRegistry().setup(key,k=257,K=8,a=5,rng=rng)
    word = pack_payload(rng.integers(0,2,size=257,dtype=np.uint8))
    s.deposit(key,a,s.prepare(key,a,word,rng))
    s.commit(key,a)
    chosen = s.challenge(key,r,rng.integers)
    for j in s.identifiers:
        s.disclose(key,a,j,'masked' if j in chosen else 'mask')
        if j in chosen:
            s.audit_source(key,r,j)
    if not s.finalize(key,r):
        raise AssertionError('Ideal admission failed')
    s.advance_clock(key,r,origin)
    return s,r,b,word


def clock_trials(data,check):
    for origin in (0.,.1,20.,1e6,2.**28,2.**29,2.**53,2.**61,sys.float_info.max):
        s,r,b,word = fixture(origin)
        key = s.session
        old = origin+s.release_time
        exact = Fraction(origin)+Fraction(s.release_time)
        def log(label,stamp,status):
            data['clock_precision'].append(dict(origin=origin,case=label,read_timestamp=repr(stamp),
                legacy_due=old,legacy_immediate=old==origin,origin_ulp=ulp(origin),
                exact_duration=s.release_time,deadline=s.scheduled_at,elapsed=s.elapsed,
                status=status,phase=s.phase.name))
        try:
            s.start_clock(key,r)
        except PolicyError:
            log('start',origin,'refused coarse origin')
            check('fail_closed',int(origin<2.**29 or s.phase!=Phase.ACCEPTED or s.elapsed is not None))
            continue
        check('supported_origin',int(origin>=2.**29))
        deadline = s.scheduled_at
        check('first_representable',int(not Fraction(nextafter(deadline,-inf))<exact<=Fraction(deadline)))
        for label,stamp in (('zero',origin),('replay',origin),('one ulp',nextafter(origin,inf)),
                            ('just before',nextafter(deadline,-inf)),('exact deadline',deadline),
                            ('repeat deadline',deadline),('one ulp after',nextafter(deadline,inf))):
            s.advance_clock(key,r,stamp)
            due = Fraction(stamp)>=exact
            log(label,stamp,'released' if s.phase==Phase.RELEASED else 'waiting')
            check('clock_phase',int(due!=(s.phase==Phase.RELEASED)))
            try:
                result = s.forced_result(key,b)
                check('clock_content',int(not due or result.preimage!=word))
            except PolicyError:
                check('clock_denial',int(due))
    s,r,b,_ = fixture(20.)
    s.start_clock(s.session,r)
    s.advance_clock(s.session,r,21.)
    for label,bad in (('negative',-1.),('negative elapsed',19.),('nonmonotone',20.5),
                      ('NaN',float('nan')),('infinite',inf),('negative infinite',-inf),
                      ('inexact integer',2**61+1),('overflow',2**1100),('wrong type','200')):
        denied = False
        try:
            s.advance_clock(s.session,r,bad)
        except PolicyError:
            denied = True
        check('invalid_clock',int(not denied or s.elapsed!=1. or s.phase!=Phase.RUNNING))
        data['clock_precision'].append(dict(origin=20.,case=label,read_timestamp=repr(bad),
            status='rejected' if denied else 'accepted',elapsed=s.elapsed,phase=s.phase.name))
