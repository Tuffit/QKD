"""Static screening and spectral-energy statistics for Experiment 004."""

from dataclasses import dataclass
from itertools import combinations, product

import numpy as np
from scipy.sparse import identity

from experiment_001 import commutator, check_residuals
from mq_imbalanced import joint_majorana_operators, coupling_hamiltonian
from qet_protocol import build_local_hamiltonians, expectation, optimal_theta_closed_form, energy_extracted_at_theta
from revival_dynamics import fermion_parity, full_spectrum
from symmetry import build_sigma_bilinear, build_sigma_quartic, theta_operator, theta_parity, theta_conjugate_operator, _sparse_max_abs
from syk_hamiltonian import generate_couplings, syk_hamiltonian


MU = 0.08719280810474439
J = 1.
TOL = 1e-10
SIGN_TOL = 1e-12
POVM_OUTCOMES = (-1, 1)
REFERENCE = ('q0123', 'b04', 'b56', 'q5678')
BASELINE = ('q0123', 'b01', 'b45', 'q4567')


@dataclass(frozen=True)
class Operator:
    name: str
    indices: tuple
    matrix: object
    theta: int


@dataclass(frozen=True)
class HamiltonianParts:
    n: int
    a: int
    seed: int
    joint: dict
    couplings: dict
    left: object
    right: object
    interaction: object
    theta: object
    parity: object
    unit: object
    operators: dict
    checks: dict
    pair_residuals: dict


@dataclass(frozen=True)
class Configuration:
    parts: HamiltonianParts
    eta: float
    mu: float
    H: object
    H_B: object
    shift_B: float
    energy_support: tuple
    spectrum: dict
    checks: dict

    @property
    def ground(self):
        return self.spectrum['ground_state']


def build_parts(n=10, a=5, seed=7):
    joint = joint_majorana_operators(n // 2)
    couplings = generate_couplings(n, J=J, seed=seed)
    theta, parity = theta_operator(joint), fermion_parity(joint)
    unit = identity(joint['dim'], dtype=np.complex128, format='csr')
    operators = {}
    checks = {'operator_hermiticity': 0., 'operator_involution': 0., 'global_parity': 0., 'operator_theta': 0.}
    for side, modes, degrees in (('L', range(a), (4, 2)), ('R', range(a, n), (2, 4))):
        for degree in degrees:
            kind = 'b' if degree == 2 else 'q'
            builder = build_sigma_bilinear if degree == 2 else build_sigma_quartic
            for indices in combinations(modes, degree):
                matrix = builder(joint[side], indices)
                name = kind + ''.join(map(str, indices))
                p = theta_parity(matrix, theta)
                operators[name] = Operator(name, indices, matrix, p)
                for key, error in {
                    'operator_hermiticity': matrix - matrix.getH(), 'operator_involution': matrix @ matrix - unit,
                    'global_parity': commutator(parity, matrix), 'operator_theta': theta_conjugate_operator(theta, matrix) - p * matrix,
                }.items():
                    checks[key] = max(checks[key], _sparse_max_abs(error))
    alice = [op for op in operators.values() if op.indices[-1] < a]
    bob = [op for op in operators.values() if op.indices[0] >= a]
    checks['alice_bob_locality'] = max(_sparse_max_abs(commutator(A.matrix, B.matrix)) for A, B in product(alice, bob))
    pairs = {}
    for A0, A1 in product((A for A in alice if A.name.startswith('q')), (A for A in alice if A.name.startswith('b'))):
        mat0, mat1 = A0.matrix, A1.matrix
        overlap = len(set(A0.indices) & set(A1.indices))
        comm = _sparse_max_abs(commutator(mat0, mat1))
        anti = _sparse_max_abs(mat0 @ mat1 + mat1 @ mat0)
        pairs[A0.name, A1.name] = (overlap, comm, anti)
    checks['expected_pair_algebra'] = max(anti if overlap % 2 else comm for overlap, comm, anti in pairs.values())
    check_residuals(checks, TOL)
    return HamiltonianParts(n, a, seed, joint, couplings, syk_hamiltonian(joint['L'], couplings),
                            syk_hamiltonian(joint['R'], couplings), coupling_hamiltonian(joint), theta, parity,
                            unit, operators, checks, pairs)


def configuration(parts, eta=1., mu=MU):
    H = (1 + eta) * parts.left + (1 - eta) * parts.right + mu * parts.interaction
    spectrum = full_spectrum(H)
    g = spectrum['ground_state']
    A, B = tuple(range(parts.a)), tuple(range(parts.a, parts.n))
    local = build_local_hamiltonians(parts.joint, parts.couplings, parts.couplings, eta, mu, A, B, g)
    H_B = local['H_B']
    raw_B = (1 - eta) * parts.right + mu * coupling_hamiltonian({**{side: [parts.joint[side][i] for i in B]
                                                                   for side in ('L', 'R')}, 'dim': len(g)})
    checks = {
        'hamiltonian_hermiticity': _sparse_max_abs(H - H.getH()),
        'hamiltonian_theta': _sparse_max_abs(theta_conjugate_operator(parts.theta, H) - H),
        'hamiltonian_parity': _sparse_max_abs(commutator(parts.parity, H)),
        'ground_state_residual': float(np.linalg.norm(H @ g - spectrum['eigenvalues'][0] * g)),
        'ground_state_norm': abs(float(np.vdot(g, g).real) - 1),
        'shifted_ground_expectation': abs(expectation(H_B, g)),
        'shifted_H_B_formula': _sparse_max_abs(H_B - raw_B + expectation(raw_B, g) * parts.unit),
        'shifted_H_B_theta': _sparse_max_abs(theta_conjugate_operator(parts.theta, H_B) - H_B),
        'alice_commutes_with_H_B': max(_sparse_max_abs(commutator(op.matrix, H_B)) for op in parts.operators.values()
                                      if op.indices[-1] < parts.a),
        'bob_commutator_locality': max(_sparse_max_abs(commutator(H - H_B, op.matrix)) for op in parts.operators.values()
                                      if op.indices[0] >= parts.a),
    }
    check_residuals(checks, TOL)
    # Pair terms contribute one Majorana on each side. Add actual nonzero right
    # SYK terms at eta != 1 before deciding which declared access contains H_B.
    support = {i for index in B for i in (index, parts.n + index)} if mu != 0 else set()
    support.update(parts.n + i for indices, coefficient in parts.couplings.items()
                   if (1 - eta) * coefficient != 0 for i in indices)
    return Configuration(parts, eta, mu, H, H_B, local['shift_B'], tuple(sorted(support)), spectrum, {**parts.checks, **checks})


def precompute(config):
    g, ops = config.ground, config.parts.operators
    alice = {k: op.matrix @ g for k, op in ops.items() if op.indices[-1] < config.parts.a}
    xi, kappa, imag = {}, {}, 0.
    for name, op in ops.items():
        if op.indices[0] < config.parts.a:
            continue
        xi[name] = expectation(config.H_B, op.matrix @ g)
        derivative = 1j * (commutator(config.H, op.matrix) @ g)
        for a, state in alice.items():
            value = np.vdot(state, derivative)
            kappa[a, name] = float(value.real)
            imag = max(imag, abs(float(value.imag)))
    check_residuals({'kappa_imaginary': imag}, TOL)
    return xi, kappa


def screen_one(parts, names, correlators):
    a0, a1, b0, b1 = names
    xi, kappa = correlators
    overlap, comm, anti = parts.pair_residuals[a0, a1]
    parities = [parts.operators[k].theta for k in names]
    x = np.array([xi[b0], xi[b1]])
    k = np.array([[kappa[a, b] for b in (b0, b1)] for a in (a0, a1)])
    angles = np.array([optimal_theta_closed_form(x[d], k[d, d])['theta']
                       if np.hypot(x[d], k[d, d]) >= 1e-14 else 0. for d in range(2)])
    sine, cosine = np.sin(angles), np.cos(angles)
    energy = x * sine**2 - k * sine * cosine
    gap = energy[[1, 0], [0, 1]] - energy.diagonal()
    cross = max(abs(k[1, 0]), abs(k[0, 1]))
    extraction = -energy.diagonal()
    valid = bool(parities == [1, -1, -1, 1] and cross <= SIGN_TOL)
    useful = bool(valid and np.min(extraction) > SIGN_TOL)
    return {'candidate': '/'.join(names), **dict(zip(('A0', 'A1', 'B0', 'B1'), names)),
            'group': 'anticommuting' if overlap % 2 else 'commuting', 'overlap': overlap,
            'commutator_max': comm, 'anticommutator_max': anti, 'theta_parities': parities,
            'xi0': x[0], 'xi1': x[1], 'kappa00': k[0, 0], 'kappa01': k[0, 1], 'kappa10': k[1, 0], 'kappa11': k[1, 1],
            'angle0': angles[0], 'angle1': angles[1], 'E00': energy[0, 0], 'E01': energy[0, 1],
            'E10': energy[1, 0], 'E11': energy[1, 1], 'W0': extraction[0], 'W1': extraction[1],
            'gap0': gap[0], 'gap1': gap[1], 'W_min': float(np.min(extraction)),
            'balance_min_over_max': float(np.min(extraction) / np.max(extraction)) if np.max(extraction) > SIGN_TOL else 0.,
            'crossed_abs_kappa_max': cross, 'selection_rule': valid, 'resolved_both': useful,
            'reason': 'resolved' if useful else 'symmetry' if not valid else 'unresolved_honest_extraction'}


def scan(config, correlators):
    parts = config.parts
    B0 = [k for k, op in parts.operators.items() if op.indices[0] >= parts.a and k.startswith('b')]
    B1 = [k for k, op in parts.operators.items() if op.indices[0] >= parts.a and k.startswith('q')]
    return [screen_one(parts, (*alice, b0, b1), correlators) for alice, b0, b1 in product(parts.pair_residuals, B0, B1)]


def protocol(config, record):
    ops = config.parts.operators
    return tuple(ops[record[key]].matrix for key in ('A0', 'A1', 'B0', 'B1')), (record['angle0'], record['angle1'])


def direct_residual(config, record):
    (A0, A1, B0, B1), angles = protocol(config, record)
    return max(abs(energy_extracted_at_theta(config.ground, config.H_B, A, B, angles[d]) - record[f'E{b}{d}'])
               for b, A in enumerate((A0, A1)) for d, B in enumerate((B0, B1)))


@dataclass(frozen=True)
class EnergyMeter:
    levels: np.ndarray
    adjoint: np.ndarray
    bin_starts: np.ndarray

    @classmethod
    def build(cls, operator):
        levels, vectors = np.linalg.eigh(operator.toarray())
        starts = np.r_[0, np.flatnonzero(np.diff(levels) > SIGN_TOL) + 1]
        averaged = np.add.reduceat(levels, starts) / np.diff(np.r_[starts, len(levels)])
        return cls(averaged, vectors.conj().T.copy(), starts)

    def distribution(self, weighted_states):
        projected = self.adjoint @ weighted_states
        return np.add.reduceat(np.abs(projected)**2, self.bin_starts, axis=0)


def stats_precompute(config, meter, names=None):
    unit, g = config.parts.unit, config.ground
    ops = config.parts.operators
    A_names = sorted({r[key] for r in names for key in ('A0', 'A1')}) if names is not None else [
        key for key, op in ops.items() if op.indices[-1] < config.parts.a]
    B_names = sorted({r[key] for r in names for key in ('B0', 'B1')}) if names is not None else [
        key for key, op in ops.items() if op.indices[0] >= config.parts.a]
    tables = {}
    for a in A_names:
        initial = np.column_stack([0.5 * ((unit + m * ops[a].matrix) @ g) for m in POVM_OUTCOMES])
        columns = np.concatenate([initial, *(ops[b].matrix @ initial for b in B_names)], axis=1)
        transformed = meter.adjoint @ columns
        raw = transformed[:, :2]
        base = np.add.reduceat(abs(raw)**2, meter.bin_starts, axis=0)
        for index, b in enumerate(B_names, start=1):
            rotated = transformed[:, 2*index:2*index + 2]
            after = np.add.reduceat(abs(rotated)**2, meter.bin_starts, axis=0)
            interference = np.add.reduceat((raw.conj() * rotated).imag, meter.bin_starts, axis=0)
            tables[a, b] = np.asarray([base, after, interference])
    return tables


def spectral_probabilities(table, angle):
    c, s = np.cos(angle), np.sin(angle)
    return c*c*table[0] + s*s*table[1] + 2*c*s*table[2]*np.array(POVM_OUTCOMES)


def moments(levels, probabilities):
    p = probabilities.sum(axis=1)
    mean = float(p @ levels)
    var = float(p @ (levels - mean)**2)
    return mean, var, float(np.sqrt(max(var, 0.)))


def tv(first, second):
    return float(0.5 * np.abs(first - second).sum())


def statistical_screen(record, meter, table):
    distributions = {}
    result = {}
    for d in range(2):
        B, angle = record[f'B{d}'], record[f'angle{d}']
        p = [spectral_probabilities(table[record[f'A{b}'], B], angle) for b in (d, 1 - d)]
        for label, prob in zip(('honest', 'crossed'), p):
            distributions[label, d] = prob
            mean, var, sd = moments(meter.levels, prob)
            result.update({f'{label}_mean{d}': mean, f'{label}_var{d}': var, f'{label}_sd{d}': sd})
        scale = np.sqrt((result[f'honest_var{d}'] + result[f'crossed_var{d}']) / 2)
        result[f'std_gap{d}'] = (result[f'crossed_mean{d}'] - result[f'honest_mean{d}']) / scale if scale > SIGN_TOL else 0.
        result[f'energy_tv{d}'] = tv(p[0].sum(axis=1), p[1].sum(axis=1))
        result[f'joint_tv{d}'] = tv(*p)
    result['std_gap_min'] = min(result['std_gap0'], result['std_gap1'])
    return result, distributions
