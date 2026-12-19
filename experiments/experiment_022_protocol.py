"""In-process timed escrow and its ideal protected-router interface."""

from dataclasses import dataclass
from enum import Enum, auto
from fractions import Fraction
import math
import secrets

import numpy as np

from experiments.experiment_018_physics import engineered, transfer
from experiments.experiment_020_codes import encode, parameters
from experiments.experiment_020_multibit_timelock import pack_payload, unpack_payload
from experiments.experiment_021_protocol import (
    LockedAudit, PolicyError, Receipt, expected_codeword, force_candidates, masks, tag,
)


class Phase(Enum):
    SETUP = auto()
    PREPARED = auto()
    CUSTODY = auto()
    COMMITTED = auto()
    AUDITING = auto()
    ACCEPTED = auto()
    RUNNING = auto()
    RELEASED = auto()
    ABORTED = auto()
    TERMINATED = auto()


@dataclass(frozen=True)
class Opening:
    decision: str
    preimage: bytes | None = None
    message: int | None = None
    rejected: int = 0
    distinct_valid: int = 0


class SessionRegistry:
    """Trusted session namespace and attempt cap for the modeled principal."""

    def __init__(self,max_attempts=None):
        self._used = set()
        self._limit = max_attempts

    def setup(self,session,*,code='uncoded',K=8,a=5,k=257,length=64,variant='ideal',channel=None,rng=None,
              audit_inversion=False):
        if not session or session in self._used or (self._limit is not None and len(self._used)>=self._limit):
            raise PolicyError('Invalid, reused or over-budget session identifier')
        alice,router,bob = object(),object(),object()
        escrow = TimedEscrow(session,alice,router,bob,code,K,a,k,length,variant,channel,rng,audit_inversion)
        self._used.add(session)
        return escrow,alice,router,bob


class TimedEscrow:
    """Reference state machine. Capabilities model authenticated principals.

    Private attributes are part of the trusted simulator and must be isolated
    in a real system. The product-state engine represents trusted initialized
    rails by their source occupation strings. Entangled inputs are evaluated
    through separate effects on a joint Hilbert space.
    """

    def __init__(self,session,alice,router,bob,code,K,a,k,length,variant,channel,rng,audit_inversion):
        if not 0<a<K or k<2 or length<2 or variant not in ('ideal','hash'):
            raise ValueError('Invalid escrow configuration')
        self.session = session
        self.phase = Phase.SETUP
        self.code,self.k,self.a,self.length,self.variant = code,k,a,length,variant
        self.n = parameters(k,code)['n']
        self.identifiers = tuple(f'{session}/rail-register-{i}' for i in range(K))
        self._alice,self._router,self._bob = alice,router,bob
        self.omega,_ = engineered(length)
        self.release_time = float(np.pi/(2*self.omega))
        self._clock = 0.
        self._origin = None
        self._rng = np.random.default_rng() if rng is None else rng
        self._channel = None if channel is None else np.asarray(channel,dtype=float).copy()
        if self._channel is not None and (self._channel.shape!=(3,) or np.any(self._channel<0)
                or not np.isclose(self._channel.sum(),1.,rtol=0.,atol=1e-12)):
            raise ValueError('Invalid ternary readout channel')
        self._audit_inversion = audit_inversion
        self._labels = {}
        self._depot = {}
        self._retained_masks = {}
        self._public_openings = {}
        self._public = None
        self._claim = None
        self._forced = None
        self._voluntary = None
        self._conflict = False
        self._audit = None

    @property
    def elapsed(self):
        return None if self._origin is None else self._clock-self._origin

    @property
    def scheduled_at(self):
        return None if self._origin is None else self._deadline

    def _check(self,session,phase=None,*,auth=None,role=None):
        if session!=self.session:
            raise PolicyError('Session authentication failed')
        if role is not None:
            authorized = {'alice':self._alice,'router':self._router,'bob':self._bob}[role]
            if auth is None or auth is not authorized:
                raise PolicyError('Sender authentication failed')
        if phase is not None and self.phase not in phase:
            raise PolicyError(f'Invalid transition from {self.phase.name}')

    def _parse(self,encoded):
        if not isinstance(encoded,bytes):
            raise ValueError('Expected canonical payload bytes')
        bits = unpack_payload(encoded)
        if len(bits)!=self.k:
            raise ValueError('Unexpected preimage width')
        return bits

    def prepare(self,session,alice,encoded,rng,*,labels=None):
        self._check(session,(Phase.SETUP,),auth=alice,role='alice')
        w = self._parse(encoded)
        y,d = masks(w,rng,len(self.identifiers)) if labels is None else labels
        expected_shape = (len(self.identifiers),self.k)
        y,d = np.asarray(y),np.asarray(d)
        if y.shape!=expected_shape or d.shape!=expected_shape or not np.all(np.isin(y,(0,1))) \
                or not np.all(np.isin(d,(0,1))):
            raise ValueError('Invalid labels')
        self._claim = encoded
        self._labels = {i:(v.astype(np.uint8,copy=True),u.astype(np.uint8,copy=True))
                        for i,v,u in zip(self.identifiers,y,d,strict=True)}
        self.phase = Phase.PREPARED
        return {i:encode(pair[0],self.code) for i,pair in self._labels.items()}

    def deposit(self,session,alice,words):
        self._check(session,(Phase.PREPARED,),auth=alice,role='alice')
        if set(words)!=set(self.identifiers):
            raise PolicyError('Incorrect physical register assignments')
        values = {i:np.asarray(words[i]) for i in self.identifiers}
        if any(x.shape!=(self.n,) or not np.all(np.isin(x,(-1,0,1))) for x in values.values()):
            raise ValueError('Invalid full-width source occupations')
        self._depot = {i:x.astype(np.int8,copy=True) for i,x in values.items()}
        self.phase = Phase.CUSTODY

    def commit(self,session,alice):
        self._check(session,(Phase.CUSTODY,),auth=alice,role='alice')
        w = self._parse(self._claim)
        frozen = tuple(self._labels.items())
        relation = all(np.array_equal(y^d,w) for _,(y,d) in frozen)
        if not relation:
            self._abort()
            return False
        receipts = tuple(Receipt(i,tag('masked',session,i,y),tag('mask',session,i,d)) for i,(y,d) in frozen)
        self._audit = LockedAudit(session,receipts,self.a,True)
        if self.variant=='hash':
            commitment = tag('preimage',session,'',w)
            public_receipts = receipts
            self._claim = None
        else:
            commitment = secrets.token_bytes(32)
            public_receipts = tuple(Receipt(i,secrets.token_bytes(32),secrets.token_bytes(32))
                                    for i in self.identifiers)
        self._public = (commitment,public_receipts)
        self.phase = Phase.COMMITTED
        return True

    def public_record(self,session):
        self._check(session)
        if self._public is None:
            commitment,receipts = None,()
        else:
            commitment,receipts = self._public
        return dict(session=self.session,phase=self.phase.name,commitment=commitment,receipts=receipts,
                    challenge=None if self._audit is None else self._audit.selected,
                    openings=tuple(self._public_openings.items()),elapsed=self.elapsed,
                    voluntary_delivered=self._voluntary is not None,binding_conflict=self._conflict)

    def challenge(self,session,router,randbelow=secrets.randbelow):
        self._check(session,(Phase.COMMITTED,),auth=router,role='router')
        selected = self._audit.challenge(randbelow)
        self.phase = Phase.AUDITING
        return selected

    def disclose(self,session,alice,identifier,role,encoded=None):
        self._check(session,(Phase.AUDITING,),auth=alice,role='alice')
        if identifier not in self._labels:
            raise PolicyError('Unrecognized register identifier')
        expected_role = 'masked' if identifier in self._audit.selected else 'mask'
        if expected_role!=role or identifier in self._audit.opened:
            raise PolicyError('Unauthorized or repeated disclosure')
        expected = self._labels[identifier][role=='mask']
        encoded = pack_payload(expected) if encoded is None else encoded
        try:
            bits = self._parse(encoded)
            if self.variant=='ideal' and not np.array_equal(bits,expected):
                raise PolicyError('The fixed label cannot change')
            self._audit.open(identifier,role,bits)
        except ValueError:
            self._abort()
            raise
        self._public_openings[identifier] = (role,encoded)
        if role=='mask':
            self._retained_masks[identifier] = bits

    def audit_source(self,session,router,identifier):
        self._check(session,(Phase.AUDITING,),auth=router,role='router')
        if identifier not in self._audit.selected or identifier not in self._audit.opened \
                or identifier not in self._depot:
            raise PolicyError('Sacrificial source access denied')
        _,encoded = self._public_openings[identifier]
        observed = self._depot.pop(identifier)
        if self._audit_inversion:
            observed = np.where(observed<0,-1,observed^1)
        passed = expected_codeword(observed,self._parse(encoded),self.code)
        self._audit.sacrificial_verdict(identifier,passed)
        if not passed:
            self._abort()
        return passed

    def _abort(self):
        self._depot.clear()
        self._labels.clear()
        self._retained_masks.clear()
        self._claim = None
        self.phase = Phase.ABORTED

    def finalize(self,session,router):
        self._check(session,(Phase.AUDITING,Phase.ABORTED),auth=router,role='router')
        if self.phase is Phase.ABORTED or not self._audit.accepted():
            self._abort()
            return False
        if self._depot.keys()!=self._retained_masks.keys():
            raise RuntimeError('Custody and authenticated masks disagree')
        self._labels.clear()
        self.phase = Phase.ACCEPTED
        return True

    def start_clock(self,session,router):
        self._check(session,(Phase.ACCEPTED,),auth=router,role='router')
        # 023B. Round the exact sum of the represented instants upward.
        # Refuse coarse clocks before entering RUNNING or exposing a deadline.
        target = Fraction(self._clock)+Fraction(self.release_time)
        try:
            deadline = float(target)
        except OverflowError as exc:
            raise PolicyError('Unrepresentable capture deadline') from exc
        if Fraction(deadline)<target:
            deadline = math.nextafter(deadline,math.inf)
        if not math.isfinite(deadline) or math.ulp(deadline)>self.release_time*1e-9:
            raise PolicyError('Insufficient time resolution for scheduled capture')
        self._deadline = deadline
        self._origin = self._clock
        self.phase = Phase.RUNNING

    def advance_clock(self,session,router,now):
        self._check(session,auth=router,role='router')
        if type(now) not in (int,float,np.float64) and not isinstance(now,np.integer):
            raise PolicyError('Expected a binary64 timestamp or exact integer')
        try:
            stamp = float(now)
        except OverflowError as exc:
            raise PolicyError('Timestamp outside binary64 range') from exc
        if (not math.isfinite(stamp) or stamp<self._clock or
                (isinstance(now,(int,np.integer)) and int(stamp)!=int(now))):
            raise PolicyError('Invalid, inexact or nonmonotone timestamp')
        self._clock = stamp
        if self.phase is Phase.RUNNING and stamp>=self.scheduled_at:
            self._capture()

    def disconnect(self,session,alice):
        self._check(session,auth=alice,role='alice')
        self._alice = None

    def _matches(self,bits):
        if self.variant=='ideal':
            return pack_payload(bits)==self._claim
        return tag('preimage',self.session,'',bits)==self._public[0]

    def voluntary_open(self,session,alice,encoded):
        self._check(session,(Phase.ACCEPTED,Phase.RUNNING,Phase.RELEASED),auth=alice,role='alice')
        try:
            bits = self._parse(encoded)
        except ValueError:
            return Opening('malformed')
        if not self._matches(bits):
            return Opening('rejected')
        if self._disagrees(encoded):
            self._conflict = True
            return Opening('binding failure',distinct_valid=2)
        self._voluntary = Opening('validated',encoded,int(bits[0]),0,1)
        return self._voluntary

    def voluntary_result(self,session,bob):
        self._check(session,auth=bob,role='bob')
        return self._voluntary

    def _disagrees(self,encoded):
        return any(opening is not None and opening.preimage is not None and opening.preimage!=encoded
                   for opening in (self._voluntary,self._forced))

    def _capture(self):
        if self._channel is None:
            p = float(transfer(self.release_time,self.omega,self.length-1))
            law = (p,0.,1.-p)
        else:
            law = self._channel
        words = []
        for source in self._depot.values():
            noise = self._rng.choice(3,size=len(source),p=law)
            words.append(np.where((noise==2)|(source<0),-1,source^(noise==1)))
        open_masks = [self._retained_masks[i] for i in self._depot]
        result = force_candidates(words,open_masks,self.k,self.code,self._matches)
        bits = result['preimage']
        preimage = None if bits is None else pack_payload(bits)
        if result['decision']=='binding failure' or (preimage is not None and self._disagrees(preimage)):
            self._conflict = True
            self._forced = Opening('binding failure',rejected=result['rejected'],
                                   distinct_valid=max(2,result['distinct_valid']))
        else:
            self._forced = Opening(result['decision'],preimage,None if bits is None else int(bits[0]),
                                   result['rejected'],result['distinct_valid'])
        self._depot.clear()
        self.phase = Phase.RELEASED

    def forced_result(self,session,bob):
        self._check(session,(Phase.RELEASED,Phase.TERMINATED),auth=bob,role='bob')
        if self._forced is None:
            raise PolicyError('This session has no forced result')
        return self._forced

    def terminate(self,session,router):
        self._check(session,(Phase.RELEASED,Phase.ABORTED),auth=router,role='router')
        self._claim = None
        self.phase = Phase.TERMINATED
