"""Pre-opening information leakage of nonselective QET commitments.

Run with python -m experiments.experiment_003_dynamic_hiding from the repository root.
"""

import argparse
import csv
import json
from dataclasses import replace
from itertools import chain
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy
from scipy.sparse.linalg import expm_multiply

from experiment_001 import ALICE, BOB, ETA, J, MU, N_MODES, NQ, SEED, check_residuals, commutator
from experiments.experiment_002_temporal_commitment import (
    DUAL, HONEST, ROOT, evolve_branches, make_system, prepare_branches, repository_commit,
    sampled_intervals, time_grid, write_csv,
)
from experiments.experiment_003_fermionic_access import (
    FLOOR, REGIONS, TOL, Access, density_residuals, even_basis, fidelity, max_abs,
    norm_distance, optimal_measurement, repeated_guessing, trace_expectation,
)
from mq_imbalanced import h_eta_register_pairing
from qet_scan import make_context, op_label
from symmetry import _sparse_max_abs


SOURCE_RESULTS = ROOT / 'results'
THRESHOLDS = (1e-4, 1e-3, 1e-2, 5e-2)
TIMES = (0, 0.01, 0.03, 0.04, 0.1, 0.5, 0.95, 0.96, 1, 5, 10, 20, 50, 100)
REFERENCE = (0, 0.1, 1, 20, 100)
COPIES = (1, 10, 100, 1000, 10000, 1000000)
EARLY = (1e-6, 0.1, 101)
FIT_MAX = 1e-3
BIT_NAMES = ('bit_0', 'bit_1')


def merge_residuals(target, **values):
    for name, value in values.items():
        value = float(value)
        if not np.isfinite(value):
            raise ValueError(f'Nonfinite validation residual for {name}')
        target[name] = max(target.get(name, 0.), value)


def experiment_002_data(directory):
    with (directory / 'experiment_002_metadata.json').open(encoding='utf-8') as handle:
        metadata = json.load(handle)
    source_grid = metadata['time_grid']['samples']
    expected = {'majoranas_per_side': N_MODES, 'dimension': 2**(2 * NQ), 'J': J, 'eta': ETA, 'mu': MU,
                'seed': SEED, 'identical_left_right_disorder': True, 'alice_modes': [0, 1, 2, 3],
                'bob_modes': [4, 5, 6, 7], 'alice_operators_by_bit': [op_label(*a) for a in ALICE],
                'bob_operators_by_bit': [op_label(*b) for b in BOB]}
    if any(metadata['configuration'].get(key) != val for key, val in expected.items()):
        raise ValueError('Experiment 002 metadata does not match the fixed commitment configuration')
    times = time_grid()
    np.testing.assert_array_equal(times, source_grid)

    def read(suffix, labels):
        grouped = {label: {} for label in labels}
        with (directory / f'experiment_002_temporal_{suffix}.csv').open(newline='', encoding='utf-8') as handle:
            for row in csv.DictReader(handle):
                rows = grouped.get(row['strategy'])
                if rows is not None:
                    time = float(row['Jt'])
                    if time in rows:
                        raise ValueError(f'Duplicate Experiment 002 row for {row["strategy"]} at {time}')
                    rows[time] = row
        for rows in grouped.values():
            np.testing.assert_array_equal(sorted(rows), times)
        return grouped

    honest, dual = read('verification', HONEST), read('dual_commit', DUAL)
    flags = {}
    for source, label in (('E_post_signs', 'final_energy_discrimination'), ('W_signs', 'extraction_discrimination')):
        one, two = (np.asarray([honest[name][t][source] == 'True' for t in times]) for name in HONEST)
        np.testing.assert_array_equal(one, two)
        flags[label] = one
    flags['dual_honest_extraction_signs'] = np.asarray([
        all(np.sign(float(dual[DUAL[d]][t]['W'])) == np.sign(float(honest[HONEST[d]][t]['W'])) for d in range(2))
        for t in times
    ])
    return times, flags


def early_grid(start, end, count):
    if not np.isfinite([start, end]).all() or not 0 < start < end or count < 3:
        raise ValueError('Early grid requires 0 < start < end and at least three samples')
    positive = np.geomspace(start, end, count)
    return np.r_[-positive[::-1], 0., positive]


def weighted_evolution(system, preparations, times):
    evolved = evolve_branches(system, preparations, times)
    return {name: np.stack([np.sqrt(branch.probability) * states.T
                            for branch, states in zip(preparations[name], group) if states is not None], axis=-1)
            for name, group in evolved.items()}


def density(factors):
    return factors @ factors.conj().swapaxes(-2, -1)


def global_distances(factors):
    first, second = (factors[name] for name in BIT_NAMES)
    # Common low-rank representation: the nonzero spectrum lies in the span of at most four kets.
    _, triangular = np.linalg.qr(np.concatenate([first, second], axis=-1), mode='reduced')
    signs = np.r_[np.ones(first.shape[-1]), -np.ones(second.shape[-1])]
    return norm_distance((triangular * signs) @ triangular.conj().swapaxes(-2, -1))


def prepare_experiment(system, times, short_times, residuals):
    gs = system.spectrum['ground_state']
    ground = np.outer(gs, gs.conj())
    branches, _ = prepare_branches(system.unit, system.alice, gs)
    initial = []
    for name, A in zip(BIT_NAMES, system.alice):
        projected = sum((p.probability * np.outer(p.state, p.state.conj()) for p in branches[name] if p.state is not None),
                        np.zeros_like(ground))
        equivalent = 0.5 * (ground + A @ ground @ A)
        merge_residuals(residuals, equivalent_commitment_preparations=max_abs(projected - equivalent),
                        **density_residuals(projected))
        initial.append(projected)
    merge_residuals(residuals, **density_residuals(ground))

    preparations = {name: branches[name] for name in (*BIT_NAMES, 'ground')}
    factors = weighted_evolution(system, preparations, times)
    short = weighted_evolution(system, {name: branches[name] for name in BIT_NAMES}, short_times)
    reference_indices = np.flatnonzero(np.isin(times, REFERENCE))
    exact = np.column_stack([np.sqrt(branch.probability) * branch.state
                             for group in preparations.values() for branch in group if branch.state is not None])
    for index in reference_indices:
        actual = np.concatenate([factors[name][index] for name in (*BIT_NAMES, 'ground')], axis=-1)
        reference = expm_multiply((-1j * times[index] / J) * system.H, exact)
        merge_residuals(residuals, independent_exponential=np.linalg.norm(actual - reference, axis=0).max())
        for name in BIT_NAMES:
            merge_residuals(residuals, **density_residuals(density(factors[name][index])))
    merge_residuals(residuals, ground_stationarity=np.linalg.norm(
        factors['ground'][:, :, 0] - np.exp(-1j * times[:, None] * system.spectrum['eigenvalues'][0] / J) * gs,
        axis=1).max())
    gdist = global_distances(factors)
    direct = float(norm_distance(initial[0] - initial[1]))
    merge_residuals(residuals, global_trace_distance_drift=max_abs(gdist - direct),
                    global_distance_bounds=max(0., -float(gdist.min()), float(gdist.max()) - 1))

    # Keep the entangled baseline preparation. The decoupled H can have a degenerate ground level.
    ctx = make_context(seed=SEED)
    joint, couplings = ctx['joint'], ctx['couplings']
    decoupled = h_eta_register_pairing(joint, couplings, couplings, ETA, 0.)
    values, vectors = np.linalg.eigh(decoupled.toarray())
    decoupled_system = replace(system, H=decoupled, spectrum={'eigenvalues': values, 'eigenvectors': vectors})
    controls = {'decoupled': weighted_evolution(decoupled_system, preparations, times),
                'no_Alice': weighted_evolution(system, {name: branches['ground'] for name in BIT_NAMES}, times)}
    identical, _ = prepare_branches(system.unit, (system.alice[0], system.alice[0]), gs)
    controls['identical_observables'] = weighted_evolution(system, {name: identical[name] for name in BIT_NAMES}, times)
    return factors, short, controls, initial, gdist, (*joint['L'], *joint['R'])


def measurement_record(name, kind, outcomes, probabilities, distance, residuals):
    real = probabilities.real
    tv = 0.5 * np.abs(real[0] - real[1]).sum(axis=-1)
    merge_residuals(residuals, restricted_probability_sum=max_abs(real.sum(axis=-1) - 1),
                    restricted_probability_imaginary=max_abs(probabilities.imag),
                    restricted_probability_bounds=max(0., -float(real.min()), float(real.max()) - 1),
                    restricted_exceeds_optimal=max(0., float(np.max(tv - distance))))
    return {'name': name, 'kind': kind, 'outcomes': outcomes, 'p': real, 'tv': tv}


def analyze_observables(system, access, majoranas, factors, rho, times, distance, residuals):
    measurements, basis = [], []
    selected = np.flatnonzero(np.isin(times, REFERENCE))
    rho_traces = np.trace(rho, axis1=-2, axis2=-1)
    for modes, local, global_operator in even_basis(access, majoranas):
        basis.append((modes, local))
        merge_residuals(residuals, fermionic_embedding=max_abs(access.embed(local) - global_operator.toarray()),
                        initial_disjoint_commutator=max(_sparse_max_abs(commutator(A, global_operator)) for A in system.alice))
        values = trace_expectation(rho, local)
        for b, key in enumerate(BIT_NAMES):
            kets = factors[key][selected].transpose(1, 0, 2).reshape(len(access.indices), -1)
            reference = np.sum((kets.conj() * (global_operator @ kets)).reshape(len(kets), len(selected), -1), axis=(0, 2))
            merge_residuals(residuals, even_monomial_expectation=max_abs(values[b, selected] - reference))
        if len(modes) in (2, 4):
            tag = 'B0' if modes == (12, 13) else 'B1' if modes == (12, 13, 14, 15) else ''
            names = '_'.join(f'{"L" if m < N_MODES else "R"}{m % N_MODES}' for m in modes)
            label = tag or names
            if tag:
                merge_residuals(residuals, verification_operator_embedding=max_abs(
                    access.embed(local) - system.bob[int(tag[1])].toarray()))
            probabilities = 0.5 * np.stack([rho_traces - values, rho_traces + values], axis=-1)
            measurements.append(measurement_record(label, 'bilinear' if len(modes) == 2 else 'quartic',
                                                   [-1., 1.], probabilities, distance, residuals))
    if access.label == 'III':
        raw = system.H_B.toarray()
        local = access.restriction(raw) / access.environment
        merge_residuals(residuals, shifted_H_B_embedding=max_abs(access.embed(local) - raw))
        values, vectors = np.linalg.eigh(local)
        edges = np.r_[0, np.flatnonzero(np.diff(values) > FLOOR) + 1, len(values)]
        bins = [slice(start, stop) for start, stop in zip(edges[:-1], edges[1:])]
        projectors = [vectors[:, block] @ vectors[:, block].conj().T for block in bins]
        probabilities = np.stack([trace_expectation(rho, projector) for projector in projectors], axis=-1)
        outcomes = [float(values[block].mean()) for block in bins]
        merge_residuals(residuals, shifted_H_B_projector_completeness=max_abs(sum(projectors) - np.eye(access.dimension)),
                        shifted_H_B_spectral_expectation=max_abs(probabilities @ outcomes - trace_expectation(rho, local)))
        measurements.append(measurement_record('H_B', 'shifted_energy', outcomes,
                                               probabilities, distance, residuals))
    return measurements, basis


def commutator_expansion(H, initial):
    zero = initial[0] - initial[1]
    first = -1j * commutator(H, zero)
    second = (-0.5j) * commutator(H, first)
    third_bound = float(norm_distance((-1j / 3) * commutator(H, second)))
    return (zero, first, second), third_bound


def scaling(access, basis, short_times, short, coefficients, third_bound, fit_max, residuals):
    local = np.asarray([access.restriction(matrix) for matrix in coefficients])
    norms = norm_distance(local)
    direct = short[0] - short[1]
    observed = norm_distance(direct)
    tau = short_times / J
    linear = local[0] + tau[:, None, None] * local[1]
    quadratic = linear + (tau**2)[:, None, None] * local[2]
    error = norm_distance(direct - quadratic)
    bound = np.abs(tau)**3 * third_bound
    merge_residuals(residuals, taylor_second_order_bound=max(0., float(np.max(error - bound))),
                    distance_time_reversal=max_abs(observed - observed[::-1]))
    fit = (short_times > 0) & (short_times <= fit_max) & (observed > FLOOR)
    exponent = float(np.polyfit(np.log(short_times[fit]), np.log(observed[fit]), 1)[0]) if fit.sum() >= 3 else None
    nonzero = np.flatnonzero(norms > FLOOR)
    leading = int(nonzero[0]) if len(nonzero) else None
    witness = None
    if leading is not None:
        modes, moment = max(((modes, trace_expectation(local[leading], observable).real) for modes, observable in basis),
                            key=lambda item: abs(item[1]))
        witness = {'majorana_indices_global': modes, 'coefficient': float(moment)}
    resolved = np.flatnonzero((short_times > 0) & (observed > FLOOR))
    return {
        'Jt': short_times, 'D': observed, 'linear_D': norm_distance(linear), 'quadratic_D': norm_distance(quadratic),
        'linear_error': norm_distance(direct - linear), 'quadratic_error': error, 'quadratic_error_bound': bound,
        'used_in_fit': fit,
        'summary': {'exponent': exponent, 'fit_points': int(fit.sum()), 'coefficient_half_trace_norms': norms.tolist(),
                    'first_nonzero_order': leading, 'leading_observable_coefficient': witness,
                    'first_resolved_early_Jt': float(short_times[resolved[0]]) if len(resolved) else None},
    }


def analyze_access(system, access, majoranas, times, short_times, factors, short_factors, controls,
                   coefficients, third_bound, fit_max, global_D, residuals):
    reduced = [access.ensemble(factors[name]) for name in BIT_NAMES]
    rho = np.asarray([state for state, _ in reduced])
    merge_residuals(residuals, fermionic_parity_off_block=max(off_block for _, off_block in reduced),
                    **density_residuals(rho))
    distance, probabilities, measurement_checks = optimal_measurement(*rho, access)
    F = fidelity(*rho)
    ordinary = np.asarray([access.ensemble(factors[name], fermionic=False)[0] for name in BIT_NAMES])
    ordinary_distance = norm_distance(ordinary[0] - ordinary[1])
    ordinary_state_distance = norm_distance(rho - ordinary)
    control_D = {name: norm_distance(access.ensemble(ensemble[BIT_NAMES[0]])[0]
                                     - access.ensemble(ensemble[BIT_NAMES[1]])[0])
                 for name, ensemble in controls.items()}
    ground = access.ensemble(factors['ground'])[0]
    ground_D = norm_distance(ground - ground[0])
    merge_residuals(residuals, **measurement_checks, fidelity_bounds=max(0., -float(F.min()), float(F.max()) - 1),
                    accessible_exceeds_global=max(0., float(np.max(distance - global_D))),
                    no_signaling_at_zero=distance[0], no_Alice_control=control_D['no_Alice'].max(),
                    identical_observables_control=control_D['identical_observables'].max(),
                    reduced_ground_stationarity=ground_D.max())
    if access.label in ('I', 'II'):
        merge_residuals(residuals, ordinary_right_region_agreement=ordinary_state_distance.max(),
                        decoupled_right_no_signaling=control_D['decoupled'].max())
    measurements, basis = analyze_observables(system, access, majoranas, factors, rho, times, distance, residuals)
    short = [access.ensemble(short_factors[name])[0] for name in BIT_NAMES]
    merge_residuals(residuals, **density_residuals(np.asarray(short)))
    early = scaling(access, basis, short_times, short, coefficients, third_bound, fit_max, residuals)
    return {
        'rho': rho, 'D': distance, 'probabilities': probabilities, 'fidelity_squared': F,
        'ordinary_D': ordinary_distance, 'ordinary_state_D': ordinary_state_distance,
        'control_D': control_D, 'ground_D': ground_D, 'measurements': measurements, 'early': early,
    }


def run_experiment(source=SOURCE_RESULTS, early_settings=EARLY, fit_max=FIT_MAX):
    times, flags = experiment_002_data(Path(source))
    short_times = early_grid(*early_settings)
    if not np.isfinite(fit_max) or fit_max <= 0:
        raise ValueError('Fit upper bound must be positive and finite')
    system = make_system()
    residuals = {}
    factors, short, controls, initial, global_D, majoranas = prepare_experiment(system, times, short_times, residuals)
    coefficients, third_bound = commutator_expansion(system.H, initial)
    models = {}
    for label, modes in REGIONS.items():
        access = Access.build(label, modes, 2 * NQ)
        models[label] = analyze_access(system, access, majoranas, times, short_times, factors, short, controls,
                                        coefficients, third_bound, fit_max, global_D, residuals)
    for larger in ('II', 'III'):
        merge_residuals(residuals, nested_algebra_monotonicity=max(0., float(np.max(models['I']['D'] - models[larger]['D']))))
    check_residuals(residuals, TOL)
    return {'times': times, 'flags': flags, 'models': models, 'global_D': global_D, 'residuals': residuals,
            'early_settings': early_settings, 'fit_max': fit_max, 'global_third_order_bound_coefficient': third_bound}


def hiding_rows(result):
    for label, model in result['models'].items():
        p = model['probabilities']
        for i, time in enumerate(result['times']):
            D = model['D'][i]
            yield {
                'Jt': time, 'model': label, 'D': D, 'P_guess': 0.5 * (1 + D), 'guessing_advantage': D / 2,
                'measurement_P_guess': 0.5 * (p[0, 0, i] + p[1, 1, i]), 'fidelity_squared': model['fidelity_squared'][i],
                'P_guess0_given_bit0': p[0, 0, i], 'P_guess1_given_bit0': p[0, 1, i],
                'P_guess0_given_bit1': p[1, 0, i], 'P_guess1_given_bit1': p[1, 1, i],
                'global_D': result['global_D'][i], 'qubit_even_D': model['ordinary_D'][i],
                'qubit_vs_fermionic_state_D_bit0': model['ordinary_state_D'][0, i],
                'qubit_vs_fermionic_state_D_bit1': model['ordinary_state_D'][1, i],
                'no_Alice_D': model['control_D']['no_Alice'][i], 'identical_observables_D': model['control_D']['identical_observables'][i],
                'decoupled_D': model['control_D']['decoupled'][i], 'ground_stationarity_D': model['ground_D'][i],
                'status': 'algebraic_zero_at_origin' if time == 0 else 'resolved' if D > FLOOR else 'below_floor',
                **{name: bool(values[i]) for name, values in result['flags'].items()},
            }


def observable_rows(result):
    for label, model in result['models'].items():
        for measurement in model['measurements']:
            outcomes = json.dumps(measurement['outcomes'], separators=(',', ':'))
            for i, time in enumerate(result['times']):
                tv = measurement['tv'][i]
                yield {
                    'Jt': time, 'model': label, 'observable': measurement['name'], 'kind': measurement['kind'],
                    'outcomes': outcomes,
                    'P_given_bit0': json.dumps(measurement['p'][0, i].tolist(), separators=(',', ':')),
                    'P_given_bit1': json.dumps(measurement['p'][1, i].tolist(), separators=(',', ':')),
                    'TV': tv, 'P_guess': 0.5 * (1 + tv), 'optimal_accessible_D': model['D'][i],
                }


def scaling_rows(result):
    for label, model in result['models'].items():
        early = model['early']
        series = {key: values for key, values in early.items() if key != 'summary'}
        for i, time in enumerate(early['Jt']):
            yield {'model': label, **{key: values[i] for key, values in series.items()},
                   'status': 'algebraic_zero_at_origin' if time == 0 else 'resolved' if early['D'][i] > FLOOR else 'below_floor'}


def windows(result):
    rows = []
    times, flags = result['times'], result['flags']
    extraction = flags['extraction_discrimination']
    for label, model in result['models'].items():
        D = model['D']
        for threshold in (None, *THRESHOLDS):
            mask = extraction if threshold is None else extraction & (D <= threshold)
            intervals, _ = sampled_intervals(times, {'passes': mask})
            for interval in intervals:
                start, end = interval['start_Jt'], interval['end_Jt']
                indices = np.flatnonzero((times >= start) & (times <= end))
                peak = indices[np.argmax(D[indices])]
                rows.append({'model': label, 'threshold_D': threshold, 'interval': interval['interval'],
                             'start_Jt': start, 'end_Jt': end, 'samples': len(indices), 'min_D': float(D[indices].min()),
                             'max_D': float(D[peak]), 'max_D_Jt': float(times[peak]),
                             'dual_honest_sign_samples': int(flags['dual_honest_extraction_signs'][indices].sum())})
    return rows


def repeated_rows(result, times=TIMES, copies=COPIES):
    rows = []
    for label, model in result['models'].items():
        for time in times:
            match = np.flatnonzero(result['times'] == time)
            if len(match) != 1:
                raise ValueError(f'Repeated-copy delay {time} does not match the baseline grid')
            i = match[0]
            p0, p1 = model['probabilities'][:, 0, i]
            for count in copies:
                guess = repeated_guessing(p0, p1, count)
                rows.append({'model': label, 'Jt': time, 'K': count, 'single_copy_D': model['D'][i],
                             'P_guess0_given_bit0': p0, 'P_guess0_given_bit1': p1, 'P_guess_independent': guess})
    return rows


def write_rows(path, records):
    iterator = iter(records)
    first = next(iterator)
    write_csv(path, tuple(first), chain((first,), iterator))


def summary(result, interval_rows):
    times, flags = result['times'], result['flags']
    data = {}
    for label, model in result['models'].items():
        D = model['D']
        resolved = np.flatnonzero(D > FLOOR)
        reps = {str(t): float(D[np.flatnonzero(times == t)[0]]) for t in TIMES}
        data[label] = {
            'initial_D': float(D[0]), 'first_resolved_baseline_Jt': float(times[resolved[0]]) if len(resolved) else None,
            'short_time': model['early']['summary'], 'representative_D': reps,
            'max_D': float(D.max()), 'max_D_Jt': float(times[np.argmax(D)]),
            'max_D_with_dual_honest_W_signs': float(np.max(D[flags['extraction_discrimination'] & flags['dual_honest_extraction_signs']])),
            'max_ordinary_vs_fermionic_D_difference': max_abs(model['ordinary_D'] - D),
            'max_ordinary_vs_fermionic_state_D': float(model['ordinary_state_D'].max()),
            'max_decoupled_D': float(model['control_D']['decoupled'].max()),
            'extraction_intervals': [row for row in interval_rows if row['model'] == label and row['threshold_D'] is None],
        }
    return data


def export(output, source, result, started):
    from matplotlib import __version__ as matplotlib_version
    from experiments.plot_experiment_003 import plot_results

    output.mkdir(parents=True, exist_ok=True)
    intervals, repeats = windows(result), repeated_rows(result)
    for name, records in [('hiding', hiding_rows(result)), ('observable_leakage', observable_rows(result)),
                          ('short_time_scaling', scaling_rows(result)), ('joint_windows', intervals),
                          ('repeated_copy_leakage', repeats)]:
        write_rows(output / f'experiment_003_{name}.csv', records)
    plots = plot_results(output, result, intervals, repeats)
    metadata = {
        'configuration': {'majoranas_per_side': N_MODES, 'dimension': 2**(2 * NQ), 'J': J, 'hbar': 1, 'eta': ETA,
                          'mu': MU, 'seed': SEED, 'identical_disorder': True, 'alice_indices': [0, 1, 2, 3],
                          'bob_indices': [4, 5, 6, 7], 'alice_operators': [op_label(*a) for a in ALICE],
                          'bob_operators': [op_label(*b) for b in BOB]},
        'access_models': {'I': 'R4–R7', 'II': 'R0–R7', 'III': 'L4–L7 and R4–R7'},
        'access_qubits': REGIONS,
        'local_even_block_dimensions': {label: [2**(len(modes) - 1)] * 2 for label, modes in REGIONS.items()},
        'ordering': 'Zero-based global Majoranas L0 through L7, followed by R0 through R7. Qubit q is the occupation '
                    'of Majoranas 2q and 2q+1, with q=0 most significant. chi_2q = Z before q times X_q / sqrt(2), '
                    'chi_(2q+1) uses Y_q. Mode reordering assigns -1 to each swap of two occupied modes, followed by '
                    'a complement trace and retention of both local parity blocks, weighted by their probabilities.',
        'accessible_algebra': 'The full even Majorana algebra on each listed subset, block diagonal in local parity. '
                              'No Alice outcome register. H_B is accessible only in III. Ordinary-qubit comparison '
                              'uses a qubit partial trace followed by the same local parity restriction.',
        'fermionic_subsystem_reference': 'https://arxiv.org/abs/2006.03087',
        'nested_models': ['I subset II', 'I subset III'],
        'fidelity_convention': 'Squared Uhlmann fidelity. Tiny negative eigensolver roundoff is clipped only for the '
                               'square root after a positivity check. D is half the trace norm; advantage is D/2.',
        'helstrom_tie': 'Null eigenspaces are assigned to bit 1. Both parity sectors are included.',
        'observable_bins': 'Normalized even monomials have outcomes -1,+1. Adjacent H_B eigenvalues within 1e-12 '
                           'share a spectral outcome. Probability vectors are in the listed outcome order.',
        'independence_assumption': 'Repeated copies are assumed independent with the same bit; the attack applies the '
                                   'single-copy Helstrom measurement separately and uses a classical likelihood ratio.',
        'decoupled_control': 'mu=0 only during evolution. At eta=1, H_R vanishes. Left SYK evolution can still '
                             'carry information into the left portion of III.',
        'source_experiment_002': str(Path(source).resolve().relative_to(ROOT)) if Path(source).resolve().is_relative_to(ROOT) else str(source),
        'base_grid_Jt': result['times'].tolist(), 'early_grid_low_high_count_each_sign': result['early_settings'],
        'early_fit_rule': f'Log-log least squares on positive Jt <= {result["fit_max"]} with D > {FLOOR}.',
        'taylor_error_bound': {'form': 'Half trace norm error <= |t|^3 times coefficient by contractivity',
                               'global_coefficient': result['global_third_order_bound_coefficient']},
        'descriptive_thresholds_D': THRESHOLDS, 'resolution_floor_D': FLOOR, 'absolute_validation_tolerance': TOL,
        'interval_rule': 'Runs of adjacent baseline samples, with extraction discrimination and optional D threshold.',
        'global_D': float(result['global_D'][0]), 'models': summary(result, intervals), 'max_numerical_residuals': result['residuals'],
        'independent_exponential_reference_Jt': REFERENCE,
        'repository_commit': repository_commit(), 'numpy_version': np.__version__, 'scipy_version': scipy.__version__,
        'matplotlib_version': matplotlib_version, 'plot_files': plots, 'runtime_seconds': perf_counter() - started,
    }
    (output / 'experiment_003_metadata.json').write_text(json.dumps(metadata, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir', type=Path, default=SOURCE_RESULTS, help='Directory containing the Experiment 002 results')
    parser.add_argument('--output-dir', type=Path, default=SOURCE_RESULTS, help='Directory for new Experiment 003 outputs')
    parser.add_argument('--early-min', type=float, default=EARLY[0])
    parser.add_argument('--early-max', type=float, default=EARLY[1])
    parser.add_argument('--early-count', type=int, default=EARLY[2], help='Log samples on each side of zero')
    parser.add_argument('--fit-max', type=float, default=FIT_MAX)
    args = parser.parse_args()
    start = perf_counter()
    result = run_experiment(args.source_dir, (args.early_min, args.early_max, args.early_count), args.fit_max)
    metadata = export(args.output_dir, args.source_dir, result, start)
    print(f'Validated {len(result["times"])} baseline samples in {metadata["runtime_seconds"]:.1f} s')
    print(f'Results saved in {args.output_dir}')


if __name__ == '__main__':
    main()
