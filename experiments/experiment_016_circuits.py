"""Majorana circuit synthesis and explicit product formulas for Experiment 016."""

from itertools import combinations
from math import ceil, log2

import numpy as np
from scipy.linalg import expm

from experiments.experiment_012_operators import adjoint
from experiments.experiment_015_operator_growth import mask


def word_action(basis, word, states):
    signs = np.array([(-1.)**((int(basis.Z[word]) & j).bit_count() % 2)
                      for j in range(basis.d)])
    result = np.empty_like(states, dtype=complex)
    result[basis.columns ^ basis.X[word]] = (basis.phase[word]*signs)[:, None]*states
    return result


def pulse(basis, word, angle, states):
    return np.cos(angle)*states-1j*np.sin(angle)*word_action(basis, word, states)


def expand(basis, coefficients):
    """Inverse of the full Clifford transform with the repository phases."""
    matrix = np.empty((basis.d, basis.d), complex)
    matrix[basis.X, basis.Z] = coefficients*basis.phase
    for h in (1 << j for j in range(basis.n//2)):
        stage = matrix.reshape(basis.d, -1, 2, h)
        left, right = stage[:, :, 0, :].copy(), stage[:, :, 1, :].copy()
        stage[:, :, 0, :], stage[:, :, 1, :] = left+right, left-right
    result = np.empty_like(matrix)
    result[basis.indices, basis.columns] = matrix
    return result


def generator(basis, H):
    coeff = basis.coefficients(H).real
    result = np.zeros((basis.n, basis.n))
    for i, j in combinations(range(basis.n), 2):
        result[i, j] = 2*coeff[mask((i, j))]
    return result-result.T


def matched_generator(n_per_side, mu, intra_multiplier):
    """Single-particle matrix from the declared chain and pair couplings."""
    n = n_per_side
    K = np.zeros((2*n,2*n))
    for side in (0,n):
        for i in range(side,side+n-1):
            K[i,i+1] = mu*intra_multiplier
    for i in range(n):
        K[i,i+n] = mu
    return K-K.T


def exterior_column(rotation, source):
    targets = np.array(list(combinations(range(len(rotation)), len(source))))
    return (1 << targets).sum(axis=1), np.linalg.det(rotation[targets[:, :, None], source])


def givens(rotation):
    """Chronological adjacent-Majorana pulses (i, i+1, Hamiltonian angle)."""
    matrix = rotation.copy()
    eliminate = []
    for col in range(len(matrix)-1):
        for hi in range(len(matrix)-1, col, -1):
            lo = hi-1
            angle = np.arctan2(matrix[hi, col], matrix[lo, col])
            if abs(angle) < 1e-14:
                continue
            c, s = np.cos(angle), np.sin(angle)
            matrix[[lo, hi], :] = np.array([[c, s], [-s, c]])@matrix[[lo, hi], :]
            eliminate.append((lo, hi, -angle/2))
    return eliminate[::-1], float(np.max(abs(matrix-np.eye(len(matrix)))))


def gate_layers(gates):
    """Schedule ordered gates on disjoint physical JW modes."""
    ready = {}
    layers = []
    for i, j, angle in gates:
        modes = {i//2, j//2}
        layer = max(ready.get(mode, 0) for mode in modes)
        if layer == len(layers):
            layers.append([])
        layers[layer].append(angle)
        ready.update({mode:layer+1 for mode in modes})
    return layers


def circuit_cost(gates, error, strength, latency):
    layers = gate_layers(gates)
    count = len(gates)
    bits = max(0, ceil(log2(np.pi*max(1,count)/error)))
    elapsed = sum(max(abs(a) for a in layer)/strength+latency for layer in layers)
    return dict(gates=count, depth=len(layers), angle_bits=bits, pulse_time=elapsed)


def apply_circuit(basis, gates, wave, bits=None):
    for i, j, angle in gates:
        if bits is not None:
            step = np.pi/2**bits
            angle = np.round(angle/step)*step
        wave = pulse(basis, mask((i,j)), angle, wave)
    return wave


def terms(basis, H):
    a = basis.coefficients(H).real
    return [(int(w), float(a[w])) for w in np.flatnonzero(abs(a)>1e-13) if w]


def commutator_sum(terms_):
    return sum(abs(a*b) for (w,a),(v,b) in combinations(terms_,2) if (w&v).bit_count()%2)


def trotter(basis, terms_, wave, time, steps, scheme='lie'):
    rotations = [(w, a*time/steps) for w,a in terms_]
    if scheme == 'symmetric':
        half = [(w,a/2) for w,a in rotations]
        rotations = half + half[::-1]
    for _ in range(steps):
        for w,a in rotations:
            wave = pulse(basis,w,a,wave)
    return wave


def validate_exterior(basis, rotation, unitary, sources):
    err = 0.
    for source in sources:
        original = basis.word(source)
        actual = basis.coefficients(unitary@original@adjoint(unitary))
        words, det = exterior_column(rotation, source)
        predicted = np.zeros_like(actual)
        predicted[words] = det
        err = max(err,float(np.max(abs(predicted-actual))))
    return err


def quadratic_circuit(basis, H, t):
    return compile_rotation(generator(basis,H),t)


def compile_rotation(K,t):
    R = expm(t*K)
    gates,residual = givens(R)
    return R,gates,residual
