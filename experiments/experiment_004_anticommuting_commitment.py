"""Anticommuting QET operator scan, instrument controls, and candidate comparison."""

import argparse
import csv
from itertools import chain, product
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy

from experiment_001 import check_residuals
from experiments.experiment_002_temporal_commitment import ROOT, repository_commit, time_grid, write_csv
from experiments.experiment_004_access import Algebra, region_indices
from experiments.experiment_004_dynamics import APPROXIMATE, run_temporal
from experiments.experiment_004_static import (
    BASELINE, J, MU, REFERENCE, SIGN_TOL, TOL, EnergyMeter, build_parts, configuration, direct_residual,
    precompute, scan, screen_one, statistical_screen, stats_precompute,
)


SEEDS = (7, 11, 13, 17, 19)
MUS = (.05, .07, MU, .1, .125)
ETAS = (.9, 1.)


def encode(row):
    return {key: json.dumps(value, separators=(',', ':'), allow_nan=False) if isinstance(value, (tuple, list, dict)) else value
            for key, value in row.items()}


def dump(path, rows, fields=None):
    rows = iter(rows)
    first = next(rows, None)
    if first is None:
        write_csv(path, fields or ('candidate',), ())
    else:
        write_csv(path, fields or tuple(first), (encode(row) for row in chain((first,), rows)))


def enrich_static(config, meter, records):
    tables = stats_precompute(config, meter)
    checks = {'screened_spectral_energy': 0., 'screened_probability_normalization': 0., 'screened_negative_probability': 0.}
    for row in records:
        if not row['resolved_both']:
            continue
        stats, distributions = statistical_screen(row, meter, tables)
        for (label, d), probabilities in distributions.items():
            b = d if label == 'honest' else 1-d
            checks['screened_spectral_energy'] = max(checks['screened_spectral_energy'],
                                                     abs(stats[f'{label}_mean{d}'] - row[f'E{b}{d}']))
            checks['screened_probability_normalization'] = max(checks['screened_probability_normalization'], abs(probabilities.sum()-1))
            checks['screened_negative_probability'] = max(checks['screened_negative_probability'], -float(probabilities.min()))
        row.update(stats)
    check_residuals(checks, TOL)
    return tables, checks


def shortlist(records):
    chosen = {}

    def add(row, reason):
        chosen.setdefault(row['candidate'], {**row, 'selection_reasons': []})['selection_reasons'].append(reason)

    add(next(row for row in records if row['candidate'] == '/'.join(REFERENCE)), 'reference')
    for group in ('anticommuting', 'commuting'):
        valid = [row for row in records if row['group'] == group and row['resolved_both']]
        if not valid:
            continue
        for field, reason in (('W_min', 'highest_minimum_extraction'), ('std_gap_min', 'highest_minimum_standardized_gap'),
                              ('balance_min_over_max', 'most_balanced_honest_extraction')):
            best = min(valid, key=lambda row: (-row[field], -row['W_min'], row['candidate']))
            add(best, f'{group}_{reason}')
    return list(chosen.values())


def energy_rows(records, meter, tables):
    for row in records:
        if 'std_gap_min' not in row:
            continue
        stats, distributions = statistical_screen(row, meter, tables)
        for (label, d), probabilities in distributions.items():
            for level, (minus, plus) in zip(meter.levels, probabilities):
                yield {'candidate': row['candidate'], 'group': row['group'], 'strategy': label, 'declared_bit': d,
                       'E_post_eigenvalue': level, 'P': minus+plus, 'P_joint_m_minus': minus, 'P_joint_m_plus': plus,
                       'E_post_mean': stats[f'{label}_mean{d}'], 'variance': stats[f'{label}_var{d}'],
                       'std': stats[f'{label}_sd{d}'], 'std_honest_crossed_gap': stats[f'std_gap{d}'],
                       'energy_TV': stats[f'energy_tv{d}'], 'joint_TV': stats[f'joint_tv{d}']}


def evaluate(config, meter, records, times, early_log):
    regions = region_indices(config.parts.n, config.parts.a)
    algebras = {label: Algebra.build(label, indices, config.parts.n) for label, indices in regions.items()}
    output = {}
    for row in records:
        print(f'Temporal and hiding analysis for N={config.parts.n} {row["candidate"]}', flush=True)
        residual = direct_residual(config, row)
        check_residuals({'direct_static_QET': residual}, TOL)
        dynamics = run_temporal(config, row, meter, times, early_log, algebras)
        dynamics['validation']['direct_static_QET'] = residual
        output[row['candidate']] = dynamics
    return output


def pareto_rows(records, dynamics):
    rows = []
    for row in records:
        key = row['candidate']
        result = dynamics[key]
        attack = {}
        for trial in result['adversarial']:
            if trial['Jt'] == 0 and trial['strategy'] not in ('honest', 'crossed'):
                attack.setdefault(trial['strategy'], []).append(trial['P_accept_E_post_negative'])
        worst = max(min(outcomes) for outcomes in attack.values())
        rows.append({'candidate': key, 'group': row['group'], 'W_min': row['W_min'], 'std_gap_min': row.get('std_gap_min', 0.),
                     'D_III_at_point95': result['hiding_summary']['III']['D_at_point95'],
                     'initial_W_discrimination_end_Jt': result['duration'], 'worst_attack_min_acceptance_t0': worst})
    goals = ('W_min', 'std_gap_min', 'D_III_at_point95', 'initial_W_discrimination_end_Jt', 'worst_attack_min_acceptance_t0')
    values = np.asarray([[r[key] for key in goals] for r in rows]) * np.asarray([1, 1, -1, 1, -1])
    reference = next(i for i, r in enumerate(rows) if r['group'] == 'N8_baseline')
    for i, row in enumerate(rows):
        dominates = (values >= values[i] - SIGN_TOL).all(axis=1) & (values > values[i] + SIGN_TOL).any(axis=1)
        row['pareto_front'] = not bool(np.any(dominates))
        row['dominated_by'] = [other['candidate'] for other, yes in zip(rows, dominates) if yes]
        delta = values[i] - values[reference]
        row['dominates_N8_baseline'] = bool(np.all(delta >= -SIGN_TOL) and np.any(delta > SIGN_TOL))
    return rows


TRANSFER_FIELDS = ('seed', 'eta', 'mu', 'evaluation', 'candidate', 'group', 'W_min', 'W0', 'W1', 'std_gap_min',
                   'resolved_both', 'selection_rule', 'angle0', 'angle1', 'H_B_access', 'gap', 'ground_state_residual',
                   'seconds_config', 'status')


def transfer(path, selected, initial, initial_records, initial_meter, enabled):
    """Flush one completed parameter block at a time to the transfer CSV checkpoint."""
    selected_ids = [r['candidate'] for r in selected]
    rows = []
    settings = product(SEEDS, ETAS, MUS) if enabled else [(7, 1., MU)]
    parts = initial.parts
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=TRANSFER_FIELDS)
        writer.writeheader()
        for seed, eta, mu in settings:
            started = perf_counter()
            if parts.seed != seed:
                parts = build_parts(seed=seed)
            prefix = {'seed': seed, 'eta': eta, 'mu': mu,
                      'H_B_access': 'III' if eta == 1. else 'full_right_plus_left_B_region'}
            is_initial = seed == 7 and eta == 1. and mu == MU
            try:
                config = initial if is_initial else configuration(parts, eta, mu)
            except (ValueError, RuntimeError) as error:
                failed = {**prefix, 'evaluation': 'configuration', 'status': str(error),
                          'seconds_config': perf_counter() - started}
                writer.writerow(failed)
                handle.flush()
                rows.append(failed)
                continue
            if set(config.energy_support).issubset(region_indices(parts.n, parts.a)['III']):
                prefix['H_B_access'] = 'III'
            else:
                prefix['H_B_access'] = 'full_right_plus_left_B_region'
            all_rows = initial_records if is_initial else scan(config, precompute(config))
            lookup = {r['candidate']: r for r in all_rows}
            fixed = [lookup[name] for name in selected_ids]
            optimized = [min(group, key=lambda row: (-row['W_min'], row['candidate'])) for group in (
                [row for row in all_rows if row['group'] == name and row['resolved_both']]
                for name in ('anticommuting', 'commuting')) if group]
            meter = initial_meter if is_initial else EnergyMeter.build(config.H_B)
            tables = stats_precompute(config, meter, (*fixed, *optimized))
            elapsed = perf_counter() - started
            for evaluation, candidates in (('fixed_baseline_selection', fixed), ('per_instance_maximin_W', optimized)):
                for row in candidates:
                    stats, _ = statistical_screen(row, meter, tables)
                    data = {**prefix, 'evaluation': evaluation, **{k: row[k] for k in (
                        'candidate', 'group', 'W_min', 'W0', 'W1', 'resolved_both', 'selection_rule', 'angle0', 'angle1')},
                            'std_gap_min': stats['std_gap_min'], 'gap': config.spectrum['gap_global'],
                            'ground_state_residual': config.checks['ground_state_residual'], 'seconds_config': elapsed, 'status': 'ok'}
                    writer.writerow(data)
                    rows.append(data)
            handle.flush()
            print(f'Transfer checkpoint seed={seed} eta={eta:g} mu={mu:.8g} ({elapsed:.2f} s)', flush=True)
    return rows


def counts(records):
    summary = {}
    for group in ('anticommuting', 'commuting'):
        cohort = [row for row in records if row['group'] == group]
        valid = [row for row in cohort if row['resolved_both']]
        summary[group] = {'candidates': len(cohort), 'selection_rule': sum(r['selection_rule'] for r in cohort),
                          'resolved_both': len(valid), 'pairs': len({(r['A0'], r['A1']) for r in cohort}),
                          'max_W_min': max((r['W_min'] for r in valid), default=None),
                          'max_std_gap_min': max((r['std_gap_min'] for r in valid), default=None)}
    return summary


def run(output, early_step=.01, include_transfer=True):
    from experiments.plot_experiment_004 import plot_results

    started = perf_counter()
    output.mkdir(parents=True, exist_ok=True)
    times = time_grid(((0, 1, early_step), (1, 20, .1), (20, 100, .25)))
    early_log = np.geomspace(1e-5, .1, 49)
    parts = build_parts()
    initial = configuration(parts)
    correlators = precompute(initial)
    records = scan(initial, correlators)
    meter = EnergyMeter.build(initial.H_B)
    tables, stats_checks = enrich_static(initial, meter, records)
    scan_fields = tuple(dict.fromkeys(key for row in records for key in row))
    dump(output / 'experiment_004_operator_scan.csv', records, scan_fields)
    dump(output / 'experiment_004_energy_distributions.csv', energy_rows(records, meter, tables))
    selected = shortlist(records)
    phases = {'static_screening_s': perf_counter() - started}
    print(f'Baseline scan {counts(records)}', flush=True)

    baseline8 = configuration(build_parts(n=8, a=4))
    old_meter = EnergyMeter.build(baseline8.H_B)
    baseline = screen_one(baseline8.parts, BASELINE, precompute(baseline8))
    old_tables = stats_precompute(baseline8, old_meter, [baseline])
    stats, _ = statistical_screen(baseline, old_meter, old_tables)
    baseline.update(stats, group='N8_baseline', selection_reasons=['Experiment_001_regression_reference'])
    static_reference = json.loads((ROOT/'results/experiment_001.json').read_text(encoding='utf-8'))
    baseline_residual = max(abs(baseline[f'E{b}{d}'] - static_reference['verification']['final_shifted_bob_energy'][b][d])
                            for b, d in product(range(2), repeat=2))
    check_residuals({'Experiment_001_static_regression': baseline_residual}, TOL)

    dynamics = evaluate(initial, meter, selected, times, early_log)
    dynamics.update(evaluate(baseline8, old_meter, [baseline], times, early_log))
    compared = [*selected, baseline]
    for row in compared:
        detail = dynamics[row['candidate']]
        row.update(first_W_loss=detail['first_W_loss'], initial_W_end=detail['duration'],
                   max_D_III_initial_W=detail['hiding_summary']['III']['max_D_in_initial_W_interval'],
                   D_III_point95=detail['hiding_summary']['III']['D_at_point95'],
                   fitted_power_I=detail['hiding_summary']['I']['fitted_power'])
    dump(output / 'experiment_004_shortlisted_candidates.csv', compared, tuple(dict.fromkeys(key for row in compared for key in row)))
    for name, key in (('adversarial_strategies', 'adversarial'), ('temporal_verification', 'temporal'), ('dynamic_hiding', 'hiding')):
        dump(output / f'experiment_004_{name}.csv', chain.from_iterable(result[key] for result in dynamics.values()))
    pareto = pareto_rows(compared, dynamics)
    dump(output / 'experiment_004_pareto_candidates.csv', pareto)
    phases['temporal_hiding_and_controls_s'] = perf_counter() - started - phases['static_screening_s']
    transfer_start = perf_counter()
    robustness = transfer(output/'experiment_004_disorder_transfer.csv', selected, initial, records, meter, include_transfer)
    phases['transfer_s'] = perf_counter() - transfer_start
    plots = plot_results(output, records, compared, dynamics, pareto, robustness)

    metadata = {
        'configuration': {'N_per_side': 10, 'majoranas': 20, 'dimension': 1024, 'J': J, 'hbar': 1, 'eta': 1,
                          'mu': MU, 'seed': 7, 'identical_left_right_disorder': True, 'Alice_L_indices': list(range(5)),
                          'Bob_R_indices': list(range(5, 10))},
        'operator_order': 'Increasing indices in products, bilinear factor 2i, quartic factor 4. Candidate order is A0,A1,B0,B1.',
        'screening': {'selection_rule': 'Theta pattern +,-,-,+ and crossed |kappa| <= signal tolerance',
                      'resolved_both': 'selection rule and both honest extracted energies above signal tolerance',
                      'statistics': 'Standardized difference uses the square root of the average of the two final-energy variances.'},
        'ground_energy': float(initial.spectrum['eigenvalues'][0]), 'spectral_gap': initial.spectrum['gap_global'],
        'baseline_scan': counts(records), 'reference_candidate': '/'.join(REFERENCE), 'validation_tolerance': TOL,
        'signal_and_distribution_tolerance': SIGN_TOL, 'baseline_001_energy_regression_error': baseline_residual,
        'algebra_and_hamiltonian_checks': initial.checks, 'statistical_checks': stats_checks,
        'Alice_adversary_access': 'Even algebra on L0–L4 and a private inert ancilla. No operations on right or other left modes.',
        'acceptance_rule': 'Hypothetical one-shot final-energy verifier accepts a spectral outcome below -1e-12. '
                           'Work is an expectation difference, with no projective pre-energy measurement.',
        'adversarial_instruments': {'approximate_joint_lambdas': APPROXIMATE,
                                    'coherent': 'A0-controlled parity-preserving coupling to a private qubit, Z or X readout, '
                                                'or local inverse coupling followed by the declared measurement.'},
        'hiding_models': {'accessible_majoranas_global': region_indices(10, 5),
                          'global_order': 'L0..L9 then R0..R9',
                          'odd_algebra': 'The even algebra on five Majoranas is M4. With pivot gamma0 and gamma=sqrt(2)chi, '
                                         'i gamma0 gamma_j defines a Clifford representation on two qubits. Physical '
                                         'expectations are extracted from the parity-even basis using fermionic JW swaps.',
                          'even_algebra': 'Even access preserves both local parity blocks with their actual weights.',
                          'energy_support_eta_1': 'Model III includes all L_i R_i pairs in H_B.',
                          'energy_support_eta_0p9': 'The right SYK contribution requires full right access in addition to the left Bob region.'},
        'temporal_grid_Jt': times.tolist(), 'log_early_Jt': early_log.tolist(),
        'hiding_fit': 'Positive log times Jt <= 1e-3 with D > 1e-12. Repeated copies assume IID preparation and a fixed single-copy measurement.',
        'pareto_conventions': 'Max W_min, max standardized minimum gap, min paired D at Jt=.95, max initial passing sample Jt, '
                             'min worst minimum over both declarations of one-shot adversarial acceptance at zero.',
        'disorder_transfer': {'requested': include_transfer, 'checkpoint': 'experiment_004_disorder_transfer.csv',
                              'independent_seeds': list(SEEDS[1:]), 'mus': MUS, 'etas': ETAS,
                              'configurations': len({(r['seed'], r['eta'], r['mu']) for r in robustness if r['status'] == 'ok'}),
                              'configuration_failures': [r for r in robustness if r['status'] != 'ok'],
                              'recalibration': 'Honest angles recalibrated on each fixed candidate. Per-instance maximin extraction separate.'},
        'candidate_details': {k: {key: value for key, value in v.items() if key not in ('temporal','adversarial','hiding')}
                              for k, v in dynamics.items()},
        'pareto': pareto, 'figures': plots, 'runtime_seconds': perf_counter() - started, 'phases': phases,
        'repository_commit': repository_commit(), 'numpy_version': np.__version__, 'scipy_version': scipy.__version__,
    }
    (output/'experiment_004_metadata.json').write_text(json.dumps(metadata, allow_nan=False, indent=2)+'\n', encoding='utf-8')
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', default=ROOT/'results', type=Path)
    parser.add_argument('--early-step', type=float, default=.01)
    parser.add_argument('--skip-transfer', action='store_true', help='Only write the baseline-parameter transfer records')
    args = parser.parse_args()
    metadata = run(args.output_dir, args.early_step, not args.skip_transfer)
    print(f'Experiment 004 finished in {metadata["runtime_seconds"]:.1f} s')


if __name__ == '__main__':
    main()
