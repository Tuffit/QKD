"""Public routing policy and synthetic integrity fixtures for masked admission."""

from dataclasses import dataclass
from hashlib import sha256
from itertools import product
import secrets

import numpy as np

from experiments.experiment_020_codes import decode, encode
from experiments.experiment_020_multibit_timelock import pack_payload, unpack_payload


def tag(domain,batch,register,bits):
    """Deterministic SHA-256 integrity demo. This deliberately supplies no hiding."""
    prefix = b'PST-ADMISSION-021\x01'
    encoded = b''.join(len(v).to_bytes(4,'big')+v for v in
                       (domain.encode(),batch.encode(),register.encode(),pack_payload(bits)))
    return sha256(prefix+encoded).digest()


class PolicyError(ValueError):
    pass


@dataclass(frozen=True)
class Receipt:
    register: str
    y_tag: bytes
    mask_tag: bytes


class LockedAudit:
    """Public transcript guard, assuming an authenticated physical router.

    The caller supplies the verdict of the abstract relation interface. The
    implementation does not generate or verify a cryptographic relation proof.
    """
    def __init__(self,batch,receipts,expected_a,relation_verdict):
        self.batch = batch
        self.receipts = tuple(receipts)
        ids = tuple(r.register for r in self.receipts)
        if len(set(ids))!=len(ids) or not 0<expected_a<len(ids):
            raise PolicyError('Duplicate identifiers or invalid audit size')
        self.a = expected_a
        self.by_id = dict(zip(ids,self.receipts))
        self.selected = None
        self.opened = set()
        self.source_passed = set()
        self.aborted = not relation_verdict

    def challenge(self,randbelow=secrets.randbelow):
        if self.selected is not None or self.aborted:
            raise PolicyError('This batch has no remaining challenge')
        pool = list(self.by_id)
        results = []
        for _ in range(self.a):
            j = randbelow(len(pool))
            if not 0<=j<len(pool):
                raise PolicyError('Invalid sample')
            results.append(pool.pop(j))
        self.selected = frozenset(results)
        return self.selected

    def open(self,identifier,role,bits):
        if self.aborted or self.selected is None or identifier not in self.by_id:
            raise PolicyError('Unknown or unchallenged deposit')
        allowed = 'masked' if identifier in self.selected else 'mask'
        if allowed!=role or identifier in self.opened:
            raise PolicyError('Conflicting or repeated selective opening')
        rec = self.by_id[identifier]
        expected = rec.y_tag if role=='masked' else rec.mask_tag
        if tag(role,self.batch,identifier,bits)!=expected:
            self.aborted = True
            raise PolicyError('Demonstration integrity check failed')
        self.opened.add(identifier)

    def sacrificial_verdict(self,identifier,passed):
        if self.aborted or self.selected is None or identifier not in self.selected or identifier not in self.opened:
            raise PolicyError('Source inspection denied')
        if identifier in self.source_passed:
            raise PolicyError('Source register was already destroyed')
        if not passed:
            self.aborted = True
        else:
            self.source_passed.add(identifier)

    def accepted(self):
        return not self.aborted and self.selected is not None and self.source_passed==self.selected and \
            self.opened==set(self.by_id)


def masks(w,rng,K):
    d = rng.integers(0,2,size=(K,len(w)),dtype=np.int8)
    return np.bitwise_xor(w,d),d


def fixture_relation(C,batch,hidden_pairs):
    """Plaintext check used by the simulator offline, outside the public protocol."""
    values = [np.bitwise_xor(mask,y) for y,mask in hidden_pairs]
    return len(values)>0 and all(np.array_equal(v,values[0]) for v in values) and \
        tag('preimage',batch,'',values[0])==C


def expected_codeword(received,label,code):
    # 'received' consists of exact source occupations, or invalid/erased symbols.
    return bool(np.array_equal(received,encode(label,code)))


def force_candidates(observations,open_masks,k,code,validate):
    """Search all validated candidates. Keep binding failure explicit."""
    valid = set()
    rejected = 0
    for obs,mask in zip(observations,open_masks,strict=True):
        y = decode(obs,k,code)
        if y is not None:
            candidate = np.bitwise_xor(y,mask)
            if validate(candidate):
                valid.add(pack_payload(candidate))
                continue
        rejected += 1
    decision = 'recovered' if len(valid)==1 else 'binding failure' if len(valid)>1 else 'failed'
    preimage = unpack_payload(next(iter(valid))) if len(valid)==1 else None
    return dict(decision=decision,preimage=preimage,distinct_valid=len(valid),rejected=rejected)


def transcript_check(K,a):
    """Exact 1-bit transcript comparison. The full-width proof is an XOR bijection."""
    frequencies = []
    leaked = []
    for w in (0,1):
        counts,unmasked = {},{}
        for d in product((0,1),repeat=K):
            y = tuple(w^v for v in d)
            word = (*y[:a],*d[a:])
            counts[word] = counts.get(word,0)+1/(2**K)
            direct = (w,*d[a:])
            unmasked[direct] = unmasked.get(direct,0)+1/(2**K)
        frequencies.append(counts)
        leaked.append(unmasked)
    tv = lambda a,b:.5*sum(abs(a.get(k,0)-b.get(k,0)) for k in a.keys()|b.keys())
    return tv(*frequencies),tv(*leaked)
