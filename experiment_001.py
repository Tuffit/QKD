"""Static QET commitment verification at the fixed Experiment 001 point."""

import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np
import scipy
from scipy.sparse import identity

from mq_imbalanced import h_eta_register_pairing
from qet_protocol import (
    build_local_hamiltonians,
    energy_extracted_at_theta,
    expectation,
    optimal_theta_closed_form,
)
from qet_scan import (
    GAP_MIN,
    J,
    LOCALITY_ATOL,
    NOISE_FLOOR_REL,
    N_MODES,
    NQ,
    RESOLVED_FACTOR,
    SEED,
    admissible_operators,
    dense_ground_state,
    make_context,
    op_label,
    partition_modes,
    xi_kappa_strict,
)
from symmetry import _sparse_max_abs, theta_conjugate_operator, theta_parity


ETA = 1.0
MU = 0.08719280810474439
PARTITION = 4
ALICE = (('quartic', (0, 1, 2, 3)), ('bilinear', (0, 1)))
BOB = (('bilinear', (4, 5)), ('quartic', (4, 5, 6, 7)))
OUTCOMES = (-1, 1)


def commutator(left, right):
    return left @ right - right @ left


def check_residuals(residuals, tolerance):
    for name, residual in residuals.items():
        if not np.isfinite(residual) or abs(residual) > tolerance:
            raise RuntimeError(f'{name} residual {residual:.3e} exceeds {tolerance:.3e}')


def algebraic_controls(H, H_B, gs, E0, gap, unit, theta, alice, bob):
    density = np.outer(gs, gs.conj())
    residuals = {
        'H_hermiticity': _sparse_max_abs(H - H.getH()),
        'ground_state_projector_hermiticity': float(np.max(np.abs(density - density.conj().T))),
        'ground_state_normalization': abs(float(np.vdot(gs, gs).real) - 1.0),
        'ground_state_eigenpair': float(np.linalg.norm(H @ gs - E0 * gs)),
        'H_theta_symmetry': _sparse_max_abs(theta_conjugate_operator(theta, H) - H),
        'ground_state_shifted_Bob_energy': abs(expectation(H_B, gs)),
    }
    alice_commutator = commutator(alice[0], alice[1]).tocsr()
    alice_commutator.eliminate_zeros()
    residuals['[A0,A1]'] = _sparse_max_abs(alice_commutator)

    operators = dict(zip(('A0', 'A1', 'B0', 'B1'), (*alice, *bob)))
    parities = {}
    for name, operator in operators.items():
        residuals[f'{name}_hermiticity'] = _sparse_max_abs(operator - operator.getH())
        residuals[f'{name}_squared_minus_I'] = _sparse_max_abs(operator @ operator - unit)
        parities[name] = theta_parity(operator, theta, atol=LOCALITY_ATOL)
    for bit, A in enumerate(alice):
        residuals[f'[A{bit},H_B]'] = _sparse_max_abs(commutator(A, H_B))
        for declared, B in enumerate(bob):
            residuals[f'[A{bit},B{declared}]'] = _sparse_max_abs(commutator(A, B))
    for declared, B in enumerate(bob):
        residuals[f'[H-H_B,B{declared}]'] = _sparse_max_abs(commutator(H - H_B, B))

    check_residuals(residuals, LOCALITY_ATOL)
    if parities != {'A0': 1, 'A1': -1, 'B0': -1, 'B1': 1}:
        raise RuntimeError(f'Unexpected Theta parities {parities}')
    if not np.isfinite(gap) or gap < GAP_MIN:
        raise RuntimeError(f'Ground-state gap {gap:.3e} is below {GAP_MIN:.3e}')
    return {
        'ground_state_energy': E0,
        'spectral_gap': gap,
        'minimum_gap': GAP_MIN,
        'absolute_tolerance': LOCALITY_ATOL,
        'residuals': residuals,
        'theta_parity': parities,
        'alice_commutator_nonzero_entries': alice_commutator.nnz,
    }


def branch_energy(H_B, B, theta, outcome, branch):
    rotated = np.cos(theta) * branch - 1j * outcome * np.sin(theta) * (B @ branch)
    return expectation(H_B, rotated)


def dual_commit_control(gs, H_B, unit, alice, bob, angles, matrix, energy_tolerance):
    projectors = [{m: 0.5 * (unit + m * A) for m in OUTCOMES} for A in alice]
    branches = []
    joint_projector_sum = 0 * unit
    projector_residuals = {}
    for m0, m1 in product(OUTCOMES, repeat=2):
        # The measured observables commute, so the product is their joint projector.
        projector = projectors[0][m0] @ projectors[1][m1]
        joint_projector_sum += projector
        projector_residuals[f'joint_projector_hermiticity_{m0}_{m1}'] = _sparse_max_abs(
            projector - projector.getH()
        )
        projector_residuals[f'joint_projector_idempotence_{m0}_{m1}'] = _sparse_max_abs(
            projector @ projector - projector
        )
        branch = projector @ gs
        outcomes = (m0, m1)
        branches.append({
            'outcomes': outcomes,
            'probability': float(np.vdot(branch, branch).real),
            'weighted_final_energies': [
                branch_energy(H_B, B, angles[d], outcomes[d], branch)
                for d, B in enumerate(bob)
            ],
        })

    projector_residuals['joint_projector_completeness'] = _sparse_max_abs(joint_projector_sum - unit)
    projector_residuals['total_probability_minus_one'] = sum(b['probability'] for b in branches) - 1.0
    check_residuals(projector_residuals, LOCALITY_ATOL)

    energies = [sum(b['weighted_final_energies'][d] for b in branches) for d in range(2)]
    differences = [energy - matrix[d][d] for d, energy in enumerate(energies)]
    probability_residuals = {}
    energy_residuals = {f'declare_{d}_minus_honest': diff for d, diff in enumerate(differences)}
    for d, B in enumerate(bob):
        for m in OUTCOMES:
            matching = [b for b in branches if b['outcomes'][d] == m]
            honest = projectors[d][m] @ gs
            label = f'declare_{d}_outcome_{m}'
            probability_residuals[label] = sum(b['probability'] for b in matching) - float(
                np.vdot(honest, honest).real
            )
            energy_residuals[label] = sum(b['weighted_final_energies'][d] for b in matching) - (
                branch_energy(H_B, B, angles[d], m, honest)
            )
    check_residuals(probability_residuals, LOCALITY_ATOL)
    check_residuals(energy_residuals, energy_tolerance)
    return {
        'branches': branches,
        'final_shifted_bob_energy_by_declared_bit': energies,
        'dual_minus_honest_energy_by_declared_bit': differences,
        'joint_measurement_residuals': projector_residuals,
        'marginal_probability_residuals': probability_residuals,
        'opening_energy_residuals': energy_residuals,
    }


def run_experiment():
    """Return algebraic controls, fixed-angle verification, and the dual opening control."""
    modes_A, modes_B = partition_modes(PARTITION)
    context = make_context(seed=SEED)
    joint, couplings = context['joint'], context['couplings']
    H = h_eta_register_pairing(joint, couplings, couplings, ETA, MU)
    ground = dense_ground_state(H)
    gs, E0, gap = ground['ground_state'], ground['E0'], ground['gap']
    H_B = build_local_hamiltonians(joint, couplings, couplings, ETA, MU, modes_A, modes_B, gs)['H_B']
    unit = identity(joint['dim'], dtype=complex, format='csr')
    operators = {
        side: {(kind, modes): operator for kind, modes, operator in admissible_operators(PARTITION, side, joint)}
        for side in ('A', 'B')
    }
    alice = tuple(operators['A'][key] for key in ALICE)
    bob = tuple(operators['B'][key] for key in BOB)
    controls = algebraic_controls(H, H_B, gs, E0, gap, unit, context['U_theta'], alice, bob)

    correlations = [[xi_kappa_strict(gs, H, H_B, A, B) for B in bob] for A in alice]
    honest = [optimal_theta_closed_form(**correlations[bit][bit]) for bit in range(2)]
    angles = [opening['theta'] for opening in honest]
    matrix = [
        [energy_extracted_at_theta(gs, H_B, A, B, angles[d]) for d, B in enumerate(bob)]
        for A in alice
    ]
    noise_floor = NOISE_FLOOR_REL * max(1.0, *(abs(corr['xi']) for row in correlations for corr in row))
    fixed_angle_residuals = {}
    for b, row in enumerate(correlations):
        for d, corr in enumerate(row):
            theta = angles[d]
            predicted = corr['xi'] * np.sin(theta) ** 2 - corr['kappa'] * np.sin(theta) * np.cos(theta)
            fixed_angle_residuals[f'commit_{b}_declare_{d}'] = matrix[b][d] - predicted
    for d, opening in enumerate(honest):
        fixed_angle_residuals[f'honest_optimum_{d}'] = matrix[d][d] - opening['energy_predicted']
    check_residuals(fixed_angle_residuals, noise_floor)

    margins = [matrix[1 - d][d] - matrix[d][d] for d in range(2)]
    dual = dual_commit_control(gs, H_B, unit, alice, bob, angles, matrix, noise_floor)
    return {
        'configuration': {
            'nq': NQ, 'majorana_modes_per_side': N_MODES, 'J': J, 'seed': SEED,
            'identical_disorder': True, 'eta': ETA, 'mu': MU, 'partition': PARTITION,
            'alice_modes': modes_A, 'bob_modes': modes_B,
            'alice_operators_by_bit': [op_label(*key) for key in ALICE],
            'bob_operators_by_bit': [op_label(*key) for key in BOB],
            'numpy_version': np.__version__, 'scipy_version': scipy.__version__,
        },
        'controls': controls,
        'verification': {
            'rows': 'committed bit in order 0, 1',
            'columns': 'declared bit in order 0, 1',
            'correlations': correlations,
            'theta_radians_by_declared_bit': angles,
            'final_shifted_bob_energy': matrix,
            'crossed_minus_honest_energy_by_declared_bit': margins,
            'fixed_angle_energy_residuals': fixed_angle_residuals,
            'energy_noise_floor': noise_floor,
            'honest_crossed_separation_resolved': min(margins) > RESOLVED_FACTOR * noise_floor,
        },
        'dual_commit': dual,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Write the JSON report to this path')
    args = parser.parse_args()
    report = json.dumps(run_experiment(), indent=2, allow_nan=False) + '\n'
    if args.output is None:
        print(report, end='')
    else:
        args.output.write_text(report, encoding='utf-8', newline='\n')


if __name__ == '__main__':
    main()
