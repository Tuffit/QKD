"""Even Majorana algebras on sets that need not be unions of JW pairs."""

from dataclasses import dataclass
from functools import reduce
from itertools import combinations

import numpy as np
from scipy.sparse import csr_matrix, identity

from experiments.experiment_003_fermionic_access import Access, even_monomial, norm_distance, optimal_measurement
from majorana_algebra import majorana_operators


def region_indices(n, a):
    right = tuple(range(n + a, 2*n))
    return {'I': right, 'II': tuple(range(n, 2*n)), 'III': (*range(a, n), *right)}


def sparse_word(reps, subset, odd):
    if not odd:
        return even_monomial(reps, subset)
    # With pivot gamma_0, the m-1 normalized generators i gamma_0 gamma_j satisfy the
    # Clifford relations. For an even word containing the pivot, undo the factor i.
    includes_pivot = subset[0] == 0
    indices = subset[1:] if includes_pivot else subset
    phase = (1j)**(len(subset)//2 % 2) * (-1j if includes_pivot else 1.)
    return phase * reduce(lambda a, b: a @ b, (reps[i-1] for i in indices))


@dataclass(frozen=True)
class Algebra:
    label: str
    indices: tuple
    padded: Access
    dimension: int
    parity: np.ndarray
    moments: object
    reconstruction: object
    basis: tuple

    @property
    def even_mask(self):
        return self.parity[:, None] == self.parity

    @classmethod
    def build(cls, label, indices, total_qubits):
        modes = tuple(sorted({i // 2 for i in indices}))
        padded = Access.build(label, modes, total_qubits)
        local = majorana_operators(len(modes))
        count = len(indices)
        odd = count % 2
        dimension = 2**(count//2)
        parity = np.array([i.bit_count() % 2 for i in range(dimension)]) if not odd else np.zeros(dimension, dtype=int)
        compact = majorana_operators(count // 2)
        if odd:
            compact = [np.sqrt(2) * op for op in compact]
        local_index = [padded.majorana_indices.index(i) for i in indices]
        subsets = [()] + [word for degree in range(2, count+1, 2) for word in combinations(range(count), degree)]
        traces = ([], [], [])
        rebuild = ([], [], [])
        basis = []
        for i, word in enumerate(subsets):
            if word:
                source = even_monomial(local, tuple(local_index[j] for j in word)).tocoo()
                target = sparse_word(compact, word, odd).tocoo()
                basis.append((tuple(indices[j] for j in word), target.tocsr()))
            else:
                source = identity(padded.dimension, format='coo')
                target = identity(dimension, format='coo')
            traces[0].extend(source.data)
            traces[1].extend([i] * source.nnz)
            traces[2].extend(source.col * padded.dimension + source.row)
            rebuild[0].extend(target.data / dimension)
            rebuild[1].extend(target.row * dimension + target.col)
            rebuild[2].extend([i] * target.nnz)
        tr = csr_matrix((traces[0], (traces[1], traces[2])), shape=(len(subsets), padded.dimension**2))
        rec = csr_matrix((rebuild[0], (rebuild[1], rebuild[2])), shape=(dimension**2, len(subsets)))
        return cls(label, indices, padded, dimension, parity, tr, rec, tuple(basis))

    def reconstruct(self, padded_matrices):
        p = self.padded.dimension
        matrices = padded_matrices.reshape(-1, p*p)
        result = self.reconstruction @ (self.moments @ matrices.T)
        return result.T.reshape(*padded_matrices.shape[:-2], self.dimension, self.dimension)

    def ensemble(self, weighted_states):
        states, _ = self.padded.ensemble(weighted_states)
        return self.reconstruct(states)

    def restriction(self, matrix):
        return self.reconstruct(self.padded.restriction(matrix))


def validate_expectations(algebra, majoranas, factors, local):
    """Validate every even basis moment on selected independently propagated kets."""
    kets = factors.transpose(1, 0, 2).reshape(factors.shape[1], -1)
    worst = 0.
    for word, representative in algebra.basis:
        direct = even_monomial(majoranas, word) @ kets
        expected = np.sum(kets.conj() * direct, axis=0).reshape(factors.shape[0], -1).sum(axis=1)
        actual = np.einsum('tij,ji->t', local, representative.toarray())
        worst = max(worst, float(np.max(np.abs(expected - actual))))
    return worst


def reduced_distances(algebra, first, second):
    rho0, rho1 = algebra.ensemble(first), algebra.ensemble(second)
    distance, probabilities, checks = optimal_measurement(rho0, rho1, algebra)
    return rho0, rho1, distance, probabilities, checks


def ensemble_distance(first, second):
    """Half trace norm between two weighted ket ensembles with at most a few columns."""
    _, r = np.linalg.qr(np.concatenate([first, second], axis=-1), mode='reduced')
    signs = np.r_[np.ones(first.shape[-1]), -np.ones(second.shape[-1])]
    return norm_distance((r * signs) @ r.conj().swapaxes(-2, -1))
