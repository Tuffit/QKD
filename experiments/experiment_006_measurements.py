"""Exact pairing-energy readout and local QET state preparation."""

from dataclasses import dataclass
from functools import cached_property
from itertools import combinations, product

import numpy as np
from scipy.sparse import csr_matrix

from experiment_001 import commutator, check_residuals
from experiments.experiment_002_temporal_commitment import Branch, evolve_branches, expectation_series
from experiments.experiment_004_dynamics import branches_for, merge, projectors
from experiments.experiment_004_static import protocol, TOL
from symmetry import _sparse_max_abs


OUTCOMES = (-1, 1)


@dataclass(frozen=True)
class JointBasis:
    operators: tuple
    decoder: csr_matrix
    pattern_for_row: np.ndarray
    signs: np.ndarray
    checks: dict

    @classmethod
    def build(cls, parts):
        sites = range(parts.a, parts.n)
        operators = tuple((2j * (parts.joint['L'][j] @ parts.joint['R'][j])).tocsr() for j in sites)
        dim = parts.unit.shape[0]
        n = len(operators)
        signs = np.asarray(list(product(OUTCOMES, repeat=n)))
        # Pauli stabilizers are signed permutations. Their coordinate orbits make
        # simultaneous diagonalization small and yield a sparse change of basis.
        permutations = np.stack([op.indices[op.indptr[:-1]] for op in operators])
        if any(not np.all(np.diff(op.indptr) == 1) for op in operators):
            raise ValueError('Expected monomial pairing stabilizers')
        label_weights = 2**np.arange(n-1, -1, -1)
        combined = sum(w*op for w, op in zip(label_weights, operators))
        left = set(range(dim))
        rows, cols, values, patterns = [], [], [], []
        while left:
            root = min(left)
            orbit = {root}
            for permutation in permutations:
                orbit |= set(permutation[list(orbit)])
            indices = np.asarray(sorted(orbit))
            left.difference_update(orbit)
            values_local, vectors = np.linalg.eigh(combined[indices][:, indices].toarray())
            for value, ket in zip(values_local, vectors.T):
                label = int(np.rint((value + label_weights.sum()) / 2))
                rows.extend([len(patterns)] * len(indices))
                cols.extend(indices)
                values.extend(ket.conj())
                patterns.append(label)
        permutation = np.argsort(patterns, kind='stable')
        pattern = np.asarray(patterns)[permutation]
        decoder = csr_matrix((values, (rows, cols)), shape=(dim, dim))[permutation]
        decoder.eliminate_zeros()
        checks = {'joint_basis_unitarity': _sparse_max_abs(decoder @ decoder.getH() - parts.unit),
                  'joint_eigenvalue_residual': max(_sparse_max_abs(decoder @ op - decoder.multiply(signs[pattern, j, None]))
                                                   for j, op in enumerate(operators)),
                  'pairwise_commutation': max(_sparse_max_abs(commutator(a, b)) for a, b in combinations(operators, 2))}
        check_residuals(checks, TOL)
        return cls(operators, decoder, pattern, signs, checks)

    @cached_property
    def starts(self):
        starts = np.r_[0, np.flatnonzero(np.diff(self.pattern_for_row)) + 1]
        if not np.array_equal(self.pattern_for_row[starts], np.arange(len(self.signs))):
            raise ValueError('The joint spectrum lacks a requested sign pattern')
        return starts

    def reduce(self, intensities):
        return np.add.reduceat(intensities, self.starts, axis=0).T

    def probabilities(self, weighted_kets):
        return self.reduce(abs(self.decoder @ weighted_kets)**2)

    def projectors(self, j, unit):
        return tuple(0.5*(unit + sign*self.operators[j]) for sign in OUTCOMES)


def local_terms(config, meter, name, alice):
    g, unit = config.ground, config.parts.unit
    g_probabilities = meter.probabilities(g[:, None])[0]
    unshifted = config.mu/2 * meter.signs.astype(float)
    ground_means = g_probabilities @ unshifted
    shifted = unshifted - ground_means
    reconstructed = 0 * unit
    rows, checks = [], dict(meter.checks)
    for i, operator in enumerate(meter.operators):
        j = config.parts.a + i
        term = config.mu/2 * operator
        P0, P1 = meter.projectors(i, unit)
        check = {'hermiticity': _sparse_max_abs(term - term.getH()),
                 'parity_commutator': _sparse_max_abs(commutator(term, config.parts.parity)),
                 'alice_commutator': max(_sparse_max_abs(commutator(term, A)) for A in alice),
                 'term_commutator': max(_sparse_max_abs(commutator(term, other)) for other in meter.operators),
                 'projector_completeness': _sparse_max_abs(P0 + P1 - unit),
                 'projector_idempotence': max(_sparse_max_abs(P @ P - P) for P in (P0, P1)),
                 'projector_spectral': max(_sparse_max_abs(term @ P - s*config.mu/2*P) for s, P in zip(OUTCOMES, (P0, P1))),
                 'projector_overlap': _sparse_max_abs(P0 @ P1)}
        merge(checks, **check)
        reconstructed += term - ground_means[i]*unit
        rows.append({'config': name, 'j': j, 'support': [f'L{j}', f'R{j}'], 'ground_mean': ground_means[i],
                     'ground_variance': float(g_probabilities @ shifted[:, i]**2), 'operator_norm': abs(config.mu)/2,
                     'spectral_eigenvalues_unshifted': [-config.mu/2, config.mu/2],
                     'ground_probabilities': [float(np.vdot(P @ g, P @ g).real) for P in (P0, P1)], **check})
    if config.eta == 1.:
        checks['energy_decomposition'] = _sparse_max_abs(reconstructed - config.H_B)
    else:
        # The full right SYK term and its ground expectation also belong to H_B.
        right = (1-config.eta)*config.parts.right
        reconstructed += right - np.vdot(g, right @ g).real*unit
        checks['energy_decomposition'] = _sparse_max_abs(reconstructed - config.H_B)
    check_residuals(checks, TOL)
    return shifted, rows, checks


@dataclass(frozen=True)
class Projection:
    name: str
    indices: tuple
    weights: tuple
    bins: np.ndarray
    levels: np.ndarray
    matrix: np.ndarray
    computed_from: str

    def apply(self, probability):
        return probability @ self.matrix


def projection(signs, shifted, indices, weights=None, name='subset_sum', joint=False):
    weights = np.ones(len(indices)) if weights is None else np.asarray(weights)
    signs = signs[:, indices]
    if joint:
        bins = ((signs + 1)/2 @ (2**np.arange(len(indices)-1, -1, -1))).astype(int)
        levels = np.asarray(list(product(OUTCOMES, repeat=len(indices)))) @ weights
        computed_from = 'separate commuting pair readings'
    else:
        # Bin by the dimensionless weight sum, keeping the physical offset in the outcomes.
        x = signs @ weights
        order = np.argsort(x)
        cuts = np.r_[0, np.flatnonzero(np.diff(x[order]) > 2e-12) + 1, len(x)]
        bins = np.empty(len(x), dtype=int)
        levels = []
        values = shifted[:, indices] @ weights
        for label, (lo, hi) in enumerate(zip(cuts[:-1], cuts[1:])):
            bins[order[lo:hi]] = label
            levels.append(float(values[order[lo:hi]].mean()))
        computed_from = 'weighted pairing-energy eigenvalue'
    return Projection(name, tuple(indices), tuple(weights), bins, np.asarray(levels), np.eye(max(bins)+1)[bins], computed_from)


def conditional_states(config, record, times, all_strategies=True):
    matrices, _ = protocol(config, record)
    g, unit = config.ground, config.parts.unit
    A0, A1 = matrices[:2]
    initial = np.column_stack([g, A0 @ g, A1 @ g, A0 @ (A1 @ g)])
    inverse = np.linalg.pinv(initial)
    basis = tuple(Branch((None, None), 1., v) for v in initial.T)
    evolved = evolve_branches(config, {'basis': basis}, times)['basis']
    wide = np.stack(evolved, axis=-1).reshape(-1, len(basis))
    checks = {}

    def propagate(state):
        coeff = inverse @ state
        merge(checks, ket_span=np.linalg.norm(initial @ coeff - state))
        return (wide @ coeff).reshape(len(g), len(times))

    families = {}
    for d in range(2):
        if all_strategies:
            family = branches_for(matrices, unit, g, evolved[0], propagate, d, record['commutator_max'] < TOL, checks)
            families[d] = {name: branches for name, branches in family if name not in ('coherent_A0_Z_readout','coherent_A0_X_readout')}
        else:
            P = projectors(unit, matrices[:2])
            families[d] = {name: [(m, propagate(P[bit][m] @ g)) for m in OUTCOMES]
                           for name, bit in (('honest', d), ('crossed', 1-d))}
    check_residuals(checks, TOL)
    return matrices, families, checks


def rotated(branches, B, theta, control=False):
    return [(m, np.cos(theta)*psi - 1j*(1 if control else m)*np.sin(theta)*(B @ psi)) for m, psi in branches]


def distribution(meter, branches):
    probabilities = np.zeros((len(branches[0][1].T), 2, len(meter.signs)))
    for m, states in branches:
        probabilities[:, OUTCOMES.index(m)] += meter.probabilities(states)
    return probabilities


def energy_expectation(operator, branches):
    return np.sum([expectation_series(operator, states).real for _, states in branches], axis=0)


def angle_tables(meter, branches, B):
    base = np.zeros((3, branches[0][1].shape[1], 2, len(meter.signs)))
    for m, ket in branches:
        x, y = meter.decoder @ ket, meter.decoder @ (B @ ket)
        base[:, :, OUTCOMES.index(m), :] += [meter.reduce(abs(x)**2), meter.reduce(abs(y)**2),
                                             meter.reduce((x.conj()*y).imag)]
    return base


def angle_distribution(table, theta, control=False):
    c, s = np.cos(theta), np.sin(theta)
    signs = 1 if control else np.asarray(OUTCOMES)[None, :, None]
    p = c*c*table[0] + s*s*table[1] + 2*c*s*signs*table[2]
    if p.min() < -TOL:
        raise ValueError('Substantially negative calculated spectral probability')
    return np.maximum(p, 0.)  # correct negative roundoff only, without adding probability to zeros
