"""Small linear code blocks, declared decoders and exact ternary-channel accounting."""

from collections import Counter
from functools import lru_cache
from itertools import product

import numpy as np
from scipy.optimize import brentq
from scipy.special import xlogy


CODES = ('uncoded','repeat2','repeat3','repeat5','parity8','hamming4')
ERASURE = -1
DECODE_COST = {'uncoded':1,'repeat2':2,'repeat3':3,'repeat5':5,'parity8':9,'hamming4':128}


@lru_cache(maxsize=None)
def blocks(k,code):
    if not isinstance(k,int) or k<1 or code not in CODES:
        raise ValueError('A positive payload length and a declared code are required')
    width = {'parity8':8,'hamming4':4}.get(code,1)
    full,remainder = divmod(k,width)
    return (width,)*full+((remainder,) if remainder else ())


@lru_cache(maxsize=None)
def generator(code,width):
    if code=='parity8':
        G = np.column_stack((np.eye(width,dtype=np.int8),np.ones(width,dtype=np.int8)))
    elif code=='hamming4':
        # Affine functions evaluated at 000, 100, 010, 001, 110, 101, 011, 111.
        # The first four values are the systematic data coordinates.
        xyz = np.array(((0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,1,1)))
        matrix = np.column_stack(((1+xyz.sum(axis=1))%2,xyz)).T
        G = matrix[:width,np.r_[0:width,4:8]]
    else:
        G = np.ones((1,1 if code=='uncoded' else int(code[-1])),dtype=np.int8)
    G.setflags(write=False)
    return G


@lru_cache(maxsize=None)
def book(code,width):
    bits = np.asarray(list(product((0,1),repeat=width)),dtype=np.int8)
    return bits,(bits@generator(code,width))%2


@lru_cache(maxsize=None)
def distance_parameters(code,width):
    weights = book(code,width)[1].sum(axis=1)[1:]
    return int(min(weights)),int(max(weights))


@lru_cache(maxsize=None)
def parameters(k,code):
    sizes = blocks(k,code)
    n = sum(generator(code,w).shape[1] for w in sizes)
    distances = [distance_parameters(code,w) for w in sizes]
    return dict(k=k,code=code,n=n,rate=k/n,min_distance=min(d[0] for d in distances),
                diameter=sum(d[1] for d in distances),blocks=len(sizes),
                decode_work_proxy=DECODE_COST[code]*len(sizes))


def encode(payload,code):
    b = np.asarray(payload)
    if b.ndim!=1 or not np.all((b==0)|(b==1)):
        raise ValueError('Expected a binary payload')
    b = b.astype(np.int8,copy=False)
    result = []
    start = 0
    for width in blocks(len(b),code):
        result.append((b[start:start+width]@generator(code,width))%2)
        start += width
    return np.concatenate(result)


def choose_block(outputs,code,width):
    """Map each ternary observation to a codeword index or declared failure."""
    out = np.atleast_2d(outputs)
    if width==1 and code!='hamming4':
        contrast = np.sum(out==0,axis=1)-np.sum(out==1,axis=1)
        return np.where(contrast==0,-1,(contrast<0).astype(int))
    known = out!=ERASURE
    words = book(code,width)[1]
    errors = np.sum((out[:,None,:]!=words[None])&known[:,None,:],axis=-1)
    best = errors.min(axis=1)
    bound = distance_parameters(code,width)[0]
    valid = (np.sum(errors==best[:,None],axis=1)==1)&(2*best+(~known).sum(axis=1)<bound)
    return np.where(valid,np.argmin(errors,axis=1),-1)


def decode(outputs,k,code):
    b = np.asarray(outputs)
    if b.shape!=(parameters(k,code)['n'],) or not np.all(np.isin(b,(-1,0,1))):
        raise ValueError('The readout must match the code and contain only 0, 1, or erasure')
    b = b.astype(np.int8,copy=False)
    result = []
    start = 0
    for width in blocks(k,code):
        size = generator(code,width).shape[1]
        selection = int(choose_block(b[start:start+size],code,width)[0])
        if selection<0:
            return None
        result.append(book(code,width)[0][selection])
        start += size
    return np.concatenate(result)


def gf2_rank(matrix):
    A = np.array(matrix,dtype=np.int8,copy=True)
    i = 0
    for j in range(A.shape[1]):
        nz = np.flatnonzero(A[i:,j])
        if nz.size:
            p = i+nz[0]
            A[[i,p]] = A[[p,i]]
            A[np.flatnonzero(A[i+1:,j])+i+1] ^= A[i]
            i += 1
    return i


@lru_cache(maxsize=None)
def enumerator(code,width):
    G = generator(code,width)
    trials = np.array(list(product((0,1,-1),repeat=G.shape[1])),dtype=np.int8)
    selected = choose_block(trials,code,width)
    fingerprints = np.column_stack((np.sum(trials==0,axis=1),np.sum(trials==1,axis=1),np.sum(trials==-1,axis=1)))
    # Zero is a representative input because the channel and decoder are code-translation symmetric.
    counts = [Counter(map(tuple,fingerprints[category])) for category in (selected==0,selected>0,selected<0)]
    powers = np.array(sorted(set().union(*counts)))
    weights = np.array([[c.get(tuple(row),0) for row in powers] for c in counts])
    return powers,weights


def block_probability(channel,code,width):
    counts,weights = enumerator(code,width)
    terms = np.exp(xlogy(counts,np.asarray(channel)[...,None,:]).sum(axis=-1))
    return np.clip(np.einsum('...p,jp->...j',terms,weights),0.,1.)


def reliability(channel,k,code):
    """Exact product over blocks, conditional on the supplied iid ternary channel."""
    channel = np.asarray(channel,dtype=float)
    shape = channel.shape[:-1]
    log_good,log_accepted,sum_loss = [np.zeros(shape) for _ in range(3)]
    for width,n in Counter(blocks(k,code)).items():
        _,wrong,fail = np.moveaxis(block_probability(channel,code,width),-1,0)
        loss = np.minimum(1.,wrong+fail)
        with np.errstate(divide='ignore'):
            log_good += n*np.log1p(-loss)
            log_accepted += n*np.log1p(-fail)
        sum_loss += n*loss
    complete = np.exp(log_good)
    failure = -np.expm1(log_accepted)
    # Compute the small difference between two products without cancellation.
    relative = np.zeros_like(log_good)
    np.subtract(log_good,log_accepted,out=relative,where=np.isfinite(log_accepted))
    undetected = np.exp(log_accepted)*-np.expm1(relative)
    return dict(complete=complete,failure=failure,undetected=undetected,union_lower=np.maximum(0.,1.-sum_loss))


def channel_of(p,flip=0.):
    p,e = np.broadcast_arrays(p,flip)
    p = np.clip(p,0.,1.)
    return np.stack((p*(1-e),p*e,1-p),axis=-1)


@lru_cache(maxsize=None)
def required_transfer(k,code,q):
    if code=='uncoded':
        return float(np.exp(np.log(q)/k))
    if code.startswith('repeat'):
        r = int(code[-1])
        return float(1.-np.exp(np.log(-np.expm1(np.log(q)/k))/r))
    return float(brentq(lambda p:float(reliability(channel_of(p),k,code)['complete'])-q,0.,1.,xtol=1e-15))
