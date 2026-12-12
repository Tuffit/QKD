"""Delayed opening of the fixed QET encoding from Experiment 001.

Run from the repository root with python -m experiments.experiment_002_temporal_commitment.
"""

import argparse
import csv
import json
import subprocess
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from itertools import product
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy
from scipy.sparse import csr_matrix, identity
from scipy.sparse.linalg import expm_multiply

from experiment_001 import (
    ALICE, BOB, ETA, J, MU, N_MODES, NQ, OUTCOMES, PARTITION, SEED,
    algebraic_controls, check_residuals, commutator,
)
from mq_imbalanced import coupling_hamiltonian, h_eta_register_pairing
from qet_protocol import build_local_hamiltonians, expectation
from qet_scan import admissible_operators, make_context, op_label, partition_modes
from revival_dynamics import full_spectrum
from symmetry import _sparse_max_abs, theta_conjugate_operator


ROOT = Path(__file__).resolve().parents[1]
BASELINE = ROOT / 'results' / 'experiment_001.json'
ANGLES = (0.021096658925722506, -0.005611451848554347)
DEFAULT_SEGMENTS = ((0, 1, 0.01), (1, 20, 0.1), (20, 100, 0.25))
REFERENCE_TIMES = (0, 0.01, 1, 5, 20, 50, 100)
TOLERANCES = {'state': 1e-10, 'probability': 1e-12, 'energy': 1e-12,
              'static_baseline': 1e-13, 'dual_match': 1e-12}


@dataclass(frozen=True)
class Branch:
    outcomes: tuple[int | None, int | None]
    probability: float
    state: np.ndarray | None


@dataclass(frozen=True)
class Strategy:
    name: str
    preparation: str
    committed: int | None
    declared: int | None

    def bob_outcome(self, branch):
        if self.declared is None:
            return None
        bit = self.declared if self.preparation == 'dual' else self.committed
        return branch.outcomes[bit]


@dataclass(frozen=True)
class System:
    H: csr_matrix
    H_B: csr_matrix
    unit: csr_matrix
    alice: tuple[csr_matrix, csr_matrix]
    bob: tuple[csr_matrix, csr_matrix]
    spectrum: dict
    controls: dict
    shift_B: float
    shift_residual: float
    theta_B_residual: float


@dataclass(frozen=True)
class Opening:
    strategy: Strategy
    branches: tuple[Branch, ...]
    conditional: dict[str, np.ndarray]
    average: dict[str, np.ndarray]


@dataclass(frozen=True)
class Simulation:
    system: System
    openings: dict[str, Opening]
    gaps: dict[str, np.ndarray]
    dual_difference: dict[str, np.ndarray]
    criteria: dict[str, np.ndarray]
    validation: dict
    symmetry: dict


HONEST = ('honest_0', 'honest_1')
CROSSED = ('crossed_1_to_0', 'crossed_0_to_1')  # Indexed by declared bit.
DUAL = ('dual_0', 'dual_1')
STRATEGIES = (
    Strategy(HONEST[0], 'bit_0', 0, 0),
    Strategy(HONEST[1], 'bit_1', 1, 1),
    Strategy(CROSSED[1], 'bit_0', 0, 1),
    Strategy(CROSSED[0], 'bit_1', 1, 0),
    Strategy(DUAL[0], 'dual', None, 0),
    Strategy(DUAL[1], 'dual', None, 1),
    Strategy('no_bob_0', 'bit_0', 0, None),
    Strategy('no_bob_1', 'bit_1', 1, None),
    Strategy('ground', 'ground', None, None),
)
ENERGIES = ('E_pre', 'E_post', 'delta_E', 'W')


def time_grid(segments=DEFAULT_SEGMENTS):
    """Return sorted, deduplicated Jt samples, including both ends of each segment."""
    points = {Decimal(0)}
    for segment in segments:
        start, stop, step = (Decimal(str(value)) for value in segment)
        if not all(value.is_finite() for value in (start, stop, step)) or not 0 <= start <= stop or step <= 0:
            raise ValueError('Each segment requires finite 0 <= start <= stop and step > 0')
        points.update(start + i * step for i in range(int((stop - start) // step) + 1))
        points.add(stop)
    return np.unique(np.asarray(sorted(points), dtype=np.float64))


def make_system():
    ctx = make_context(seed=SEED)
    joint, couplings = ctx['joint'], ctx['couplings']
    modes_A, modes_B = partition_modes(PARTITION)
    H = h_eta_register_pairing(joint, couplings, couplings, ETA, MU)
    spectrum = full_spectrum(H)
    gs = spectrum['ground_state']
    local = build_local_hamiltonians(joint, couplings, couplings, ETA, MU, modes_A, modes_B, gs)
    H_B = local['H_B']
    unit = identity(joint['dim'], dtype=np.complex128, format='csr')
    operators = {
        side: {(kind, modes): operator for kind, modes, operator in admissible_operators(PARTITION, side, joint)}
        for side in ('A', 'B')
    }
    alice = tuple(operators['A'][key] for key in ALICE)
    bob = tuple(operators['B'][key] for key in BOB)
    theta = ctx['U_theta']
    controls = algebraic_controls(H, H_B, gs, float(spectrum['eigenvalues'][0]),
                                  spectrum['gap_global'], unit, theta, alice, bob)

    # At eta = 1 the on-side H_R coefficient is zero. Reconstruct the raw Bob block
    # from the original pairing builder as an independent check of its constant shift.
    bob_pairs = {side: [joint[side][i] for i in modes_B] for side in ('L', 'R')}
    raw_H_B = MU * coupling_hamiltonian({**bob_pairs, 'dim': joint['dim']})
    expected_shift = expectation(raw_H_B, gs)
    shift_residual = max(abs(expected_shift - local['shift_B']),
                         _sparse_max_abs(raw_H_B - expected_shift * unit - H_B))
    theta_B_residual = _sparse_max_abs(theta_conjugate_operator(theta, H_B) - H_B)
    return System(H, H_B, unit, alice, bob, spectrum, controls, local['shift_B'],
                  shift_residual, theta_B_residual)


def projected_branch(projector, gs, outcomes):
    projected = projector @ gs
    probability = float(np.vdot(projected, projected).real)
    state = projected / np.sqrt(probability) if probability > 0 else None
    return Branch(outcomes, probability, state)


def prepare_branches(unit, alice, gs):
    projectors = [{m: 0.5 * (unit + m * A) for m in OUTCOMES} for A in alice]
    joint = {(m0, m1): projectors[0][m0] @ projectors[1][m1] for m0, m1 in product(OUTCOMES, repeat=2)}
    preparations = {
        'bit_0': tuple(projected_branch(projectors[0][m], gs, (m, None)) for m in OUTCOMES),
        'bit_1': tuple(projected_branch(projectors[1][m], gs, (None, m)) for m in OUTCOMES),
        'dual': tuple(projected_branch(P, gs, outcomes) for outcomes, P in joint.items()),
        'ground': (Branch((None, None), 1.0, gs),),
    }
    completeness = _sparse_max_abs(sum(joint.values(), 0 * unit) - unit)
    return preparations, completeness


def evolve_branches(system, preparations, times):
    values, vectors = system.spectrum['eigenvalues'], system.spectrum['eigenvectors']
    phases = np.exp(-1j * np.outer(values, times / J))
    adjoint = vectors.conj().T
    evolved = {}
    for label, branches in preparations.items():
        evolved[label] = tuple(
            None if branch.state is None else vectors @ ((adjoint @ branch.state)[:, None] * phases)
            for branch in branches
        )
    return evolved


def expectation_series(operator, states):
    return np.einsum('it,it->t', states.conj(), operator @ states)


def bob_correlators(system):
    return tuple((B @ system.H_B @ B - system.H_B, 1j * commutator(system.H_B, B)) for B in system.bob)


def evaluate_opening(system, strategy, branches, states, correlators, n_times):
    fields = ENERGIES + ('xi', 'kappa_term', 'formula_residual')
    conditional = {name: np.full((len(branches), n_times), np.nan) for name in fields}
    active = []
    imaginary_residual = 0.0
    for index, (branch, evolved) in enumerate(zip(branches, states)):
        if evolved is None:
            continue
        active.append(index)
        pre = expectation_series(system.H_B, evolved)
        if strategy.declared is None:
            rotated = evolved
        else:
            d = strategy.declared
            m = strategy.bob_outcome(branch)
            sine, cosine = np.sin(ANGLES[d]), np.cos(ANGLES[d])
            rotated = cosine * evolved - 1j * m * sine * (system.bob[d] @ evolved)
            xi_operator, kappa_operator = correlators[d]
            xi = expectation_series(xi_operator, evolved)
            kappa_term = m * expectation_series(kappa_operator, evolved)
            conditional['xi'][index] = xi.real
            conditional['kappa_term'][index] = kappa_term.real
            imaginary_residual = max(imaginary_residual, np.max(np.abs(xi.imag)), np.max(np.abs(kappa_term.imag)))

        post = expectation_series(system.H_B, rotated)
        delta = post.real - pre.real
        for name, series in zip(ENERGIES, (pre.real, post.real, delta, -delta)):
            conditional[name][index] = series
        if strategy.declared is not None:
            conditional['formula_residual'][index] = delta - (sine**2 * xi.real - sine * cosine * kappa_term.real)
        imaginary_residual = max(imaginary_residual, np.max(np.abs(pre.imag)), np.max(np.abs(post.imag)))

    weights = np.asarray([branches[i].probability for i in active])
    fields = ENERGIES if strategy.declared is None else fields
    average = {name: weights @ conditional[name][active] for name in fields}
    return Opening(strategy, branches, conditional, average), float(imaginary_residual)


def discrimination(openings):
    def values(names, field):
        return np.stack([openings[name].average[field] for name in names])

    honest_post, crossed_post = values(HONEST, 'E_post'), values(CROSSED, 'E_post')
    honest_W, crossed_W = values(HONEST, 'W'), values(CROSSED, 'W')
    gaps = {'E_post': crossed_post - honest_post, 'W': honest_W - crossed_W}
    dual_difference = {'E_post': values(DUAL, 'E_post') - honest_post, 'W': values(DUAL, 'W') - honest_W}
    criteria = {
        'E_post_signs': np.all((honest_post < 0) & (crossed_post > 0), axis=0),
        'W_signs': np.all((honest_W > 0) & (crossed_W <= 0), axis=0),
        'dual_matches_honest': np.all((np.abs(dual_difference['E_post']) <= TOLERANCES['dual_match']) &
                                      (np.abs(dual_difference['W']) <= TOLERANCES['dual_match']), axis=0),
    }
    return gaps, dual_difference, criteria


def sampled_intervals(times, criteria):
    rows, summary = [], {}
    for name, mask in criteria.items():
        intervals = []
        edges = np.flatnonzero(np.diff(np.r_[False, mask, False]))
        for start, stop in edges.reshape(-1, 2):
            interval = {
                'criterion': name,
                'interval': len(intervals) + 1,
                'start_Jt': float(times[start]),
                'end_Jt': float(times[stop - 1]),
                'preceding_failed_Jt': float(times[start - 1]) if start > 0 else None,
                'following_failed_Jt': float(times[stop]) if stop < len(times) else None,
                'samples': int(stop - start),
            }
            intervals.append(interval)
        first = intervals[0] if intervals else None
        summary[name] = {
            'passing_samples': int(mask.sum()),
            'last_passing_Jt_before_first_loss': first['end_Jt'] if first and first['following_failed_Jt'] is not None else None,
            'first_loss_Jt': first['following_failed_Jt'] if first else None,
            'recurrences': [{'start_Jt': run['start_Jt'], 'end_Jt': run['end_Jt']} for run in intervals[1:]],
        }
        rows.extend(intervals)
    return rows, summary


def max_abs(values):
    return float(np.max(np.abs(values)))


def static_residuals(system, openings, preparations, baseline):
    static = baseline['verification']
    residuals = {'ground_energy': abs(system.controls['ground_state_energy'] - baseline['controls']['ground_state_energy']),
                 'spectral_gap': abs(system.controls['spectral_gap'] - baseline['controls']['spectral_gap'])}
    for name in (*HONEST, *CROSSED):
        opening = openings[name]
        b, d = opening.strategy.committed, opening.strategy.declared
        E_post = static['final_shifted_bob_energy'][b][d]
        correlation = static['correlations'][b][d]
        for field, expected in {'E_pre': 0.0, 'E_post': E_post, 'W': -E_post,
                                'xi': correlation['xi'], 'kappa_term': correlation['kappa']}.items():
            residuals[f'{name}_{field}'] = abs(float(opening.average[field][0]) - expected)
    for d, name in enumerate(DUAL):
        E_post = baseline['dual_commit']['final_shifted_bob_energy_by_declared_bit'][d]
        for field, expected in {'E_pre': 0.0, 'E_post': E_post, 'W': -E_post}.items():
            residuals[f'{name}_{field}'] = abs(float(openings[name].average[field][0]) - expected)
    static_probabilities = {tuple(row['outcomes']): row['probability'] for row in baseline['dual_commit']['branches']}
    residuals['dual_probabilities'] = max(abs(branch.probability - static_probabilities[branch.outcomes])
                                         for branch in preparations['dual'])
    return residuals


def validate(system, times, preparations, evolved, openings, completeness, imaginary_residual, baseline):
    probability_residuals = {'probability_normalization': max(abs(sum(b.probability for b in branches) - 1.0)
                                                             for branches in preparations.values())}
    probability_residuals['dual_marginal_probability'] = max(
        abs(branch.probability - sum(joint.probability for joint in preparations['dual']
                                     if joint.outcomes[d] == branch.outcomes[d]))
        for d in range(2) for branch in preparations[f'bit_{d}']
    )
    state_residuals = {'joint_projector_completeness': completeness, 'conditional_norm': 0.0}
    energy_residuals = {'energy_shift_convention': system.shift_residual,
                        'imaginary_expectation': imaginary_residual, 'free_full_energy': 0.0}
    initial_columns, evolved_columns = [], []
    for key, branches in preparations.items():
        for branch, states in zip(branches, evolved[key]):
            if branch.state is None:
                continue
            initial_columns.append(branch.state)
            evolved_columns.append(states)
            norm_sq = np.einsum('it,it->t', states.conj(), states).real
            state_residuals['conditional_norm'] = max(state_residuals['conditional_norm'], max_abs(norm_sq - 1.0))
            conserved = expectation(system.H, branch.state)
            energy_residuals['free_full_energy'] = max(energy_residuals['free_full_energy'],
                                                       max_abs(expectation_series(system.H, states) - conserved))

    gs = system.spectrum['ground_state']
    E0 = system.controls['ground_state_energy']
    state_residuals['ground_state_stationarity'] = max_abs(np.linalg.norm(
        evolved['ground'][0] - gs[:, None] * np.exp(-1j * E0 * times / J), axis=0
    ))
    energy_residuals['ground_shifted_energy'] = max_abs(openings['ground'].average['E_pre'])
    energy_residuals['identity_operation'] = max(
        max_abs(opening.conditional['delta_E'][[branch.state is not None for branch in opening.branches]])
        for opening in openings.values() if opening.strategy.declared is None
    )
    energy_residuals['conditional_energy_formula'] = max(
        max_abs(opening.conditional['formula_residual'][[branch.state is not None for branch in opening.branches]])
        for opening in openings.values() if opening.strategy.declared is not None
    )

    reference_indices = np.unique(np.r_[0, np.flatnonzero(np.isin(times, REFERENCE_TIMES)), len(times) - 1])
    initial = np.column_stack(initial_columns)
    reference_residuals = {}
    for index in reference_indices:
        time = float(times[index])
        reference = expm_multiply((-1j * time / J) * system.H, initial)
        spectral = np.column_stack([states[:, index] for states in evolved_columns])
        reference_residuals[str(time)] = max_abs(np.linalg.norm(spectral - reference, axis=0))
    state_residuals['matrix_exponential_reference'] = max(reference_residuals.values())

    baseline_residuals = static_residuals(system, openings, preparations, baseline)
    for kind, residuals in (('state', state_residuals), ('probability', probability_residuals),
                            ('energy', energy_residuals), ('static_baseline', baseline_residuals)):
        check_residuals(residuals, TOLERANCES[kind])
    return {
        'max_residuals': {**probability_residuals, **state_residuals, **energy_residuals,
                          'static_baseline': max(baseline_residuals.values())},
        'static_baseline_residuals': baseline_residuals,
        'expm_multiply_state_residual_by_Jt': reference_residuals,
    }


def temporal_symmetry(system, times, preparations, openings, correlators):
    # Antiunitarity reverses time and i. The m-weighted commutator has
    # kappa_bd(t) = -parity(A_b) * parity(B_d) * kappa_bd(-t).
    mirrored = evolve_branches(system, {key: preparations[key] for key in ('bit_0', 'bit_1')}, -times)
    parities = system.controls['theta_parity']
    residuals = {'shifted_H_B_Theta_symmetry': system.theta_B_residual}
    crossed = {}
    for name in (*HONEST, *CROSSED):
        opening = openings[name]
        strategy = opening.strategy
        negative, _ = evaluate_opening(system, strategy, opening.branches, mirrored[strategy.preparation],
                                       correlators, len(times))
        sign = -parities[f'A{strategy.committed}'] * parities[f'B{strategy.declared}']
        kappa = opening.average['kappa_term']
        residuals[name] = max_abs(kappa - sign * negative.average['kappa_term'])
        if name in CROSSED:
            peak = int(np.argmax(np.abs(kappa)))
            resolved = np.flatnonzero(np.abs(kappa) > TOLERANCES['energy'])
            crossed[name] = {'kappa_at_zero': float(kappa[0]), 'peak_abs_kappa': abs(float(kappa[peak])),
                             'peak_Jt': float(times[peak]),
                             'first_resolved_Jt': float(times[resolved[0]]) if len(resolved) else None}
    check_residuals(residuals, TOLERANCES['energy'])
    return {'time_reversal_residuals': residuals, 'crossed_channels': crossed}


def run_experiment(times, baseline_path=BASELINE):
    """Run and validate all nine strategies on a grid that begins at Jt=0."""
    times = np.asarray(times, dtype=np.float64)
    if times.ndim != 1 or not times.size or times[0] != 0 or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        raise ValueError('Jt grid must be finite, strictly increasing, and begin at zero')
    baseline = json.loads(Path(baseline_path).read_text(encoding='utf-8'))
    system = make_system()
    preparations, completeness = prepare_branches(system.unit, system.alice, system.spectrum['ground_state'])
    evolved = evolve_branches(system, preparations, times)
    correlators = bob_correlators(system)
    openings, imaginary_residual = {}, 0.0
    for strategy in STRATEGIES:
        opening, residual = evaluate_opening(system, strategy, preparations[strategy.preparation],
                                             evolved[strategy.preparation], correlators, len(times))
        openings[strategy.name] = opening
        imaginary_residual = max(imaginary_residual, residual)
    validation = validate(system, times, preparations, evolved, openings, completeness, imaginary_residual, baseline)
    symmetry = temporal_symmetry(system, times, preparations, openings, correlators)
    gaps, dual_difference, criteria = discrimination(openings)
    return Simulation(system, openings, gaps, dual_difference, criteria, validation, symmetry)


def verification_rows(times, simulation, dual):
    for index, time in enumerate(times):
        for name, opening in simulation.openings.items():
            if (name in DUAL) != dual:
                continue
            d = opening.strategy.declared
            row = {'Jt': time, 'strategy': name, 'committed_bit': opening.strategy.committed, 'declared_bit': d,
                   **{key: opening.average[key][index] for key in ENERGIES}}
            if d is not None:
                row.update(xi=opening.average['xi'][index], kappa=opening.average['kappa_term'][index],
                           formula_residual=opening.average['formula_residual'][index])
            if name in HONEST:
                for key, gaps in simulation.gaps.items():
                    row[f'{key}_separation'] = gaps[d, index]
                    row[f'min_{key}_separation'] = np.min(gaps[:, index])
                row.update({key: bool(mask[index]) for key, mask in simulation.criteria.items() if key != 'dual_matches_honest'})
            if dual:
                for key, difference in simulation.dual_difference.items():
                    row[f'{key}_dual_minus_honest'] = difference[d, index]
                    row[f'min_abs_{key}_dual_minus_honest'] = np.min(np.abs(difference[:, index]))
                row['dual_matches_honest'] = bool(simulation.criteria['dual_matches_honest'][index])
            yield row


def conditional_rows(times, openings):
    for index, time in enumerate(times):
        for name, opening in openings.items():
            for i, branch in enumerate(opening.branches):
                yield {
                    'Jt': time, 'strategy': name, 'committed_bit': opening.strategy.committed,
                    'declared_bit': opening.strategy.declared, 'm0': branch.outcomes[0], 'm1': branch.outcomes[1],
                    'bob_outcome': opening.strategy.bob_outcome(branch), 'probability': branch.probability,
                    **{key: values[i, index] if np.isfinite(values[i, index]) else None
                       for key, values in opening.conditional.items()},
                }


def write_csv(path, fields, rows):
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def repository_commit():
    try:
        return subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True,
                                       stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def save_results(output_dir, times, segments, simulation, started):
    from matplotlib import __version__ as matplotlib_version

    from experiments.plot_experiment_002 import plot_results

    output_dir.mkdir(parents=True, exist_ok=True)
    common_fields = ('Jt', 'strategy', 'committed_bit', 'declared_bit', *ENERGIES, 'xi', 'kappa', 'formula_residual')
    write_csv(output_dir / 'experiment_002_temporal_verification.csv',
              (*common_fields, 'E_post_separation', 'min_E_post_separation', 'W_separation', 'min_W_separation',
               'E_post_signs', 'W_signs'), verification_rows(times, simulation, dual=False))
    write_csv(output_dir / 'experiment_002_temporal_dual_commit.csv',
              (*common_fields, 'E_post_dual_minus_honest', 'min_abs_E_post_dual_minus_honest',
               'W_dual_minus_honest', 'min_abs_W_dual_minus_honest', 'dual_matches_honest'),
              verification_rows(times, simulation, dual=True))
    write_csv(output_dir / 'experiment_002_conditional_branches.csv',
              ('Jt', 'strategy', 'committed_bit', 'declared_bit', 'm0', 'm1', 'bob_outcome', 'probability',
               *ENERGIES, 'xi', 'kappa_term', 'formula_residual'), conditional_rows(times, simulation.openings))
    intervals, interval_summary = sampled_intervals(times, simulation.criteria)
    write_csv(output_dir / 'experiment_002_discrimination_intervals.csv',
              ('criterion', 'interval', 'start_Jt', 'end_Jt', 'preceding_failed_Jt', 'following_failed_Jt', 'samples'),
              intervals)
    plots = plot_results(output_dir, times, simulation)

    modes_A, modes_B = partition_modes(PARTITION)
    metadata = {
        'configuration': {'majoranas_per_side': N_MODES, 'total_majoranas': 2 * N_MODES, 'nq': NQ,
                          'dimension': simulation.system.unit.shape[0], 'J': J, 'hbar': 1,
                          'eta': ETA, 'mu': MU, 'seed': SEED, 'identical_left_right_disorder': True,
                          'partition': PARTITION, 'alice_modes': modes_A, 'bob_modes': modes_B,
                          'alice_operators_by_bit': [op_label(*key) for key in ALICE],
                          'bob_operators_by_bit': [op_label(*key) for key in BOB], 'fixed_angles_radians': ANGLES},
        'time_grid': {'variable': 'Jt', 'segments_start_stop_step': segments, 'samples': times.tolist()},
        'energy_conventions': {
            'units': 'J = 1', 'shift_subtracted_from_raw_H_B': simulation.system.shift_B,
            'W': 'E_pre - E_post', 'xi': 'probability-weighted expectation of B H_B B - H_B',
            'kappa': 'probability-weighted expectation of m i[H_B,B]',
            'delta_E_formula': 'sin(theta)^2 xi - sin(theta) cos(theta) kappa',
            'E_post_separation': 'crossed E_post minus honest E_post by declared bit',
            'W_separation': 'honest W minus crossed W by declared bit',
        },
        'interval_conventions': 'Runs of adjacent sampled passes. Signs are compared to zero as specified. '
                                'Dual matches require both E_post and W within the absolute dual_match tolerance.',
        'interval_summary': interval_summary,
        'max_abs_dual_minus_honest_by_declared_bit': {
            key: np.max(np.abs(values), axis=1).tolist() for key, values in simulation.dual_difference.items()
        },
        'tolerances_absolute': TOLERANCES,
        'algebraic_controls': simulation.system.controls,
        'numerical_validation': simulation.validation,
        'temporal_symmetry': simulation.symmetry,
        'static_baseline_source': BASELINE.relative_to(ROOT).as_posix(),
        'repository_commit': repository_commit(),
        'numpy_version': np.__version__, 'scipy_version': scipy.__version__, 'matplotlib_version': matplotlib_version,
        'plot_files': plots,
        'runtime_seconds': perf_counter() - started,
    }
    (output_dir / 'experiment_002_metadata.json').write_text(
        json.dumps(metadata, indent=2, allow_nan=False) + '\n', encoding='utf-8', newline='\n'
    )
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--segment', nargs=3, action='append', metavar=('START', 'STOP', 'STEP'),
                        help='Jt segment. Repeat to replace the default three segments.')
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'results', help='Destination for tables and figures')
    args = parser.parse_args()
    segments = args.segment or DEFAULT_SEGMENTS
    try:
        times = time_grid(segments)
    except (ValueError, InvalidOperation) as exc:
        parser.error(str(exc))
    started = perf_counter()
    simulation = run_experiment(times)
    metadata = save_results(args.output_dir, times, segments, simulation, started)
    print(f'Validated {len(times)} time samples in {metadata["runtime_seconds"]:.1f} s')
    print(f'Results saved in {args.output_dir}')


if __name__ == '__main__':
    main()
