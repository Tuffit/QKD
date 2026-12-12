"""Parity-even restrictions in the repository's Jordan–Wigner representation."""

from dataclasses import dataclass
from functools import reduce
from itertools import combinations

import numpy as np
from scipy.stats import binom

from majorana_algebra import majorana_operators
from symmetry import build_sigma_bilinear, build_sigma_quartic


REGIONS = {'I': (6, 7), 'II': (4, 5, 6, 7), 'III': (2, 3, 6, 7)}
TOL = 1e-11
FLOOR = 1e-12


def norm_distance(difference):
    """Half the trace norm of one or more Hermitian differences."""
    return 0.5 * np.sum(np.abs(np.linalg.eigvalsh(difference)), axis=-1)


def max_abs(values):
    return float(np.max(np.abs(values)))


def even_monomial(majoranas, indices):
    if len(indices) == 2:
        return build_sigma_bilinear(majoranas, indices)
    if len(indices) == 4:
        return build_sigma_quartic(majoranas, indices)
    # Higher even degrees complete the observable basis. The phase makes the product Hermitian.
    pairs = len(indices) // 2
    return (2**pairs * 1j**(pairs % 2)) * reduce(lambda a, b: a @ b, (majoranas[i] for i in indices))


@dataclass(frozen=True)
class Access:
    label: str
    modes: tuple
    indices: np.ndarray
    signs: np.ndarray
    parity: np.ndarray

    @classmethod
    def build(cls, label, modes, total_modes):
        complement = tuple(q for q in range(total_modes) if q not in modes)
        order = modes + complement
        indices = np.arange(2**total_modes).reshape((2,) * total_modes).transpose(order).reshape(-1)
        occupations = (indices[:, None] >> np.arange(total_modes - 1, -1, -1)) & 1
        crossings = np.zeros(len(indices), dtype=int)
        # A fermionic swap differs from a qubit swap by -1 on two occupied modes.
        for p, q in combinations(order, 2):
            if p > q:
                crossings += occupations[:, p] * occupations[:, q]
        parity = np.array([i.bit_count() % 2 for i in range(2**len(modes))])
        return cls(label, modes, indices, 1 - 2 * (crossings % 2), parity)

    @property
    def dimension(self):
        return len(self.parity)

    @property
    def environment(self):
        return len(self.indices) // self.dimension

    @property
    def even_mask(self):
        return self.parity[:, None] == self.parity

    @property
    def majorana_indices(self):
        return tuple(i for q in self.modes for i in (2 * q, 2 * q + 1))

    def restriction(self, matrix, fermionic=True):
        permuted = matrix[np.ix_(self.indices, self.indices)]
        if fermionic:
            permuted = permuted * self.signs[:, None] * self.signs
        factors = permuted.reshape(self.dimension, self.environment, self.dimension, self.environment)
        return np.trace(factors, axis1=1, axis2=3) * self.even_mask

    def ensemble(self, factors, fermionic=True):
        """Restrict time-by-global-basis-by-branch arrays of weighted kets."""
        kets = factors[:, self.indices, :]
        if fermionic:
            kets = kets * self.signs[None, :, None]
        kets = kets.reshape(len(kets), self.dimension, self.environment * factors.shape[-1])
        raw = kets @ kets.conj().swapaxes(-2, -1)
        return raw * self.even_mask, max_abs(raw * ~self.even_mask)

    def embed(self, observable):
        permuted = np.kron(observable, np.eye(self.environment)) * self.signs[:, None] * self.signs
        full = np.empty_like(permuted)
        full[np.ix_(self.indices, self.indices)] = permuted
        return full


def trace_expectation(densities, observable):
    return np.einsum('...ij,...ji->...', densities, observable)


def density_residuals(densities):
    eigenvalues = np.linalg.eigvalsh(densities)
    return {
        'density_hermiticity': max_abs(densities - densities.conj().swapaxes(-2, -1)),
        'density_trace': max_abs(np.trace(densities, axis1=-2, axis2=-1) - 1),
        'density_negative_eigenvalue': max(0., -float(eigenvalues.min())),
    }


def optimal_measurement(rho0, rho1, access):
    """Blockwise Helstrom measurement, with the zero eigenspace assigned to bit 1."""
    diff = rho0 - rho1
    plus = np.zeros_like(diff)
    distance = np.zeros(len(diff))
    for parity in (0, 1):
        indices = np.flatnonzero(access.parity == parity)
        block = (slice(None), indices[:, None], indices)
        eigenvalues, vectors = np.linalg.eigh(diff[block])
        distance += 0.5 * np.sum(np.abs(eigenvalues), axis=-1)
        plus[block] = (vectors * (eigenvalues > 0)[:, None, :]) @ vectors.conj().swapaxes(-2, -1)
    minus = np.eye(access.dimension) - plus
    probabilities = np.asarray([[trace_expectation(rho, effect) for effect in (plus, minus)]
                                for rho in (rho0, rho1)])
    real = probabilities.real
    guessing = 0.5 * (real[0, 0] + real[1, 1])
    residuals = {
        'optimal_guessing_probability': max_abs(guessing - (0.5 + 0.5 * distance)),
        'measurement_hermiticity': max_abs(plus - plus.conj().swapaxes(-2, -1)),
        'measurement_idempotence': max_abs(plus @ plus - plus),
        'measurement_completeness': max_abs(plus + minus - np.eye(access.dimension)),
        'measurement_parity': max_abs(plus * ~access.even_mask),
        'probability_normalization': max_abs(real.sum(axis=1) - 1),
        'probability_outside_unit_interval': max(0., -float(real.min()), float(real.max()) - 1),
        'probability_imaginary': max_abs(probabilities.imag),
        'distance_outside_unit_interval': max(0., -float(distance.min()), float(distance.max()) - 1),
    }
    return distance, real, residuals


def fidelity(rho0, rho1):
    """Squared Uhlmann fidelity; only checked roundoff-negative eigenvalues are clipped."""
    u, v = np.linalg.eigh(rho0), np.linalg.eigh(rho1)
    if min(u[0].min(), v[0].min()) < -TOL:
        raise ValueError('Nonpositive density matrix in fidelity')
    overlap = u[1].conj().swapaxes(-2, -1) @ v[1]
    weighted = np.sqrt(np.maximum(u[0], 0))[:, :, None] * overlap * np.sqrt(np.maximum(v[0], 0))[:, None, :]
    return np.linalg.svd(weighted, compute_uv=False).sum(axis=-1)**2


def even_basis(access, majoranas):
    """Local even basis and independent full-system JW representatives."""
    local = majorana_operators(len(access.modes))
    indices = access.majorana_indices
    for degree in range(2, len(indices) + 1, 2):
        for subset in combinations(range(len(indices)), degree):
            global_indices = tuple(indices[i] for i in subset)
            yield global_indices, even_monomial(local, subset).toarray(), even_monomial(majoranas, global_indices)


def repeated_guessing(p0, p1, copies):
    """Equal-prior likelihood-ratio decision on the Bernoulli count."""
    if copies < 1 or abs(np.clip(p0, 0., 1.) - p0) > TOL or abs(np.clip(p1, 0., 1.) - p1) > TOL:
        raise ValueError('Invalid Bernoulli probabilities or number of copies')
    # Binomial routines need parameters within [0,1]. Any correction here is only roundoff.
    low, high = sorted(np.clip([p0, p1], 0., 1.))
    if low == high:
        return 0.5
    if low == 0:
        cut = 1
    elif high == 1:
        cut = copies
    else:
        gain = np.log1p((high - low) / low)
        loss = np.log1p((high - low) / (1 - high))
        cut = int(np.ceil(copies * loss / (gain + loss)))
    return float(0.5 * (binom.sf(cut - 1, copies, high) + binom.cdf(cut - 1, copies, low)))
