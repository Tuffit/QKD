"""Temporal verification, concrete Alice instruments, and pre-opening leakage."""

from itertools import product

import numpy as np

from experiment_001 import check_residuals, commutator
from experiments.experiment_002_temporal_commitment import Branch, evolve_branches, expectation_series
from experiments.experiment_003_fermionic_access import norm_distance, repeated_guessing
from experiments.experiment_004_access import ensemble_distance, reduced_distances, validate_expectations
from experiments.experiment_004_static import POVM_OUTCOMES, SIGN_TOL, TOL, moments, protocol, tv
from symmetry import _sparse_max_abs


REPORT_TIMES = (0., .01, .03, .04, .1, .5, .95, .96, 1., 5., 10., 20., 50., 100.)
COPY_COUNTS = (1, 100, 10000, 1000000)
APPROXIMATE = ((2**-.5, 2**-.5), (.9, np.sqrt(1 - .9**2)), (np.sqrt(1 - .9**2), .9))


def projectors(unit, alice):
    return [{m: 0.5 * (unit + m*A) for m in POVM_OUTCOMES} for A in alice]


def sequential(P, order):
    first, second = order
    return {(m0, m1): P[second][(m0, m1)[second]] @ P[first][(m0, m1)[first]]
            for m0, m1 in product(POVM_OUTCOMES, repeat=2)}


def square_root_joint(unit, alice, lambdas):
    radius = np.linalg.norm(lambdas)
    if radius > 1 + TOL or min(lambdas) < 0:
        raise ValueError('Incompatible joint-measurement sharpness')
    radius = min(radius, 1.)  # roundoff on the boundary of the compatibility disk
    r_plus, r_minus = np.sqrt(1 + radius), np.sqrt(1 - radius)
    u, v = (r_plus + r_minus) / 4, (r_plus - r_minus) / 4
    instrument, effects = {}, {}
    for outcomes in product(POVM_OUTCOMES, repeat=2):
        signal = sum((m*l*A for m, l, A in zip(outcomes, lambdas, alice)), 0 * unit)
        effects[outcomes] = (unit + signal) / 4
        instrument[outcomes] = u * unit + (v / radius) * signal if radius else 0.5 * unit
    return instrument, effects


def kraus_residual(unit, operators):
    return _sparse_max_abs(sum((K.getH() @ K for K in operators), 0 * unit) - unit)


def selected_indices(times, samples=REPORT_TIMES):
    return np.flatnonzero(np.isin(times, samples))


def merge(checks, **new):
    for name, value in new.items():
        value = float(value)
        if not np.isfinite(value):
            raise ValueError(f'Nonfinite residual for {name}')
        checks[name] = max(value, checks.get(name, 0.))


def density(factors):
    return factors @ factors.conj().T


def taylor_coefficients(H, honest):
    delta = density(honest[0][0]) - density(honest[1][0])
    first = -1j * commutator(H, delta)
    second = (-.5j) * commutator(H, first)
    return delta, first, second


def branches_for(protocol_matrices, unit, g, g_of_t, propagate, d, commuting, checks):
    A0, A1 = protocol_matrices[:2]
    P = projectors(unit, (A0, A1))
    def prepare(instrument, use_bit):
        merge(checks, instrument_completeness=kraus_residual(unit, instrument.values()))
        return [(outcome[use_bit], propagate(K @ g)) for outcome, K in instrument.items()]

    def initial(measured):
        return prepare({(m,): p for m, p in P[measured].items()}, 0)

    honest = initial(d)
    yield 'honest', honest
    yield 'crossed', initial(1-d)
    for name, order in (('sequential_0_then_1', (0, 1)), ('sequential_1_then_0', (1, 0))):
        yield name, prepare(sequential(P, order), d)
    if commuting:
        yield 'commuting_joint', prepare(sequential(P, (0, 1)), d)
    yield 'random_outcome', [(m, g_of_t / np.sqrt(2)) for m in POVM_OUTCOMES]
    delayed = [(m, P[d][m] @ g_of_t) for m in POVM_OUTCOMES]
    yield 'delayed_local_measurement', delayed

    # The coherent A0 isometry writes the outcome into a private qubit. Reading Z
    # selects its columns. Undoing that local isometry at opening is allowed even
    # when the intermediate global dynamics do not commute with it.
    ancilla = dict(initial(0))
    yield 'coherent_A0_Z_readout', list(ancilla.items())
    yield 'coherent_A0_X_readout', [(m, (ancilla[1] + m*ancilla[-1]) / np.sqrt(2)) for m in POVM_OUTCOMES]
    undone = [P[0][1] @ ancilla[1] + P[0][-1] @ ancilla[-1],
              P[0][-1] @ ancilla[1] + P[0][1] @ ancilla[-1]]
    yield 'coherent_A0_erase_choose', [(m, P[d][m] @ ket) for m, ket in product(POVM_OUTCOMES, undone)]
    if not commuting:
        for label, lambdas in zip(('approx_symmetric', 'approx_favor_0', 'approx_favor_1'), APPROXIMATE):
            instrument, effects = square_root_joint(unit, (A0, A1), lambdas)
            merge(checks, povm_effect_completeness=_sparse_max_abs(sum(effects.values(), 0*unit) - unit),
                  povm_square_root=max(_sparse_max_abs(K.getH() @ K - effects[outcome]) for outcome, K in instrument.items()),
                  povm_analytic_negative_eigenvalue=max(0., (float(np.linalg.norm(lambdas)) - 1.) / 4))
            yield label, prepare(instrument, d)


def analyze_strategy(branches, B, H_B, angle, meter, positions):
    c, s = np.cos(angle), np.sin(angle)
    pre = post = kappa = xi = probability = 0.
    joint = np.zeros((len(meter.levels), len(positions), 2))
    by_outcome = {m: [] for m in POVM_OUTCOMES}
    derivative, conjugated = 1j * commutator(H_B, B), B @ H_B @ B - H_B
    for outcome, psi in branches:
        phi = c*psi - 1j*outcome*s*(B @ psi)
        pre = pre + expectation_series(H_B, psi)
        post = post + expectation_series(H_B, phi)
        kappa = kappa + outcome*expectation_series(derivative, psi)
        xi = xi + expectation_series(conjugated, psi)
        probability = probability + np.sum(abs(psi)**2, axis=0)
        outcome_index = POVM_OUTCOMES.index(outcome)
        joint[:, :, outcome_index] += meter.distribution(phi[:, positions])
        by_outcome[outcome].append(psi[:, positions].T)
    result = {'E_pre': pre.real, 'E_post': post.real, 'W': (pre - post).real, 'kappa': kappa.real, 'xi': xi.real}
    checks = {'strategy_probability': np.max(abs(probability - 1)),
              'temporal_energy_formula': np.max(abs(post - pre - (s*s*xi - s*c*kappa))),
              'temporal_imaginary_expectation': max(np.max(np.abs(r.imag)) for r in (pre, post, kappa, xi)),
              'spectral_probability': np.max(abs(joint.sum(axis=(0, 2)) - 1)),
              'spectral_mean': np.max(abs(np.einsum('etm,e->t', joint, meter.levels) - post[positions].real))}
    by_outcome = {m: np.stack(components, axis=-1) for m, components in by_outcome.items()}
    return result, joint, by_outcome, checks


def run_temporal(config, record, meter, times, early_log, algebras):
    matrices, angles = protocol(config, record)
    A0, A1, B0, B1 = matrices
    g = config.ground
    symmetry_times = times[times <= 1.]
    full_times = np.unique(np.r_[-symmetry_times, times, early_log, .95])
    scan_positions = np.searchsorted(full_times, times)
    zero = np.searchsorted(full_times, 0.)
    samples = np.unique(np.r_[0, selected_indices(times), len(times)-1])
    sample_positions = scan_positions[samples]
    checks = {}
    initial = np.column_stack([g, A0 @ g, A1 @ g, A0 @ (A1 @ g)])
    initial_inverse = np.linalg.pinv(initial)
    basis = [Branch((None, None), 1., ket) for ket in initial.T]
    evolved = evolve_branches(config, {'basis': basis}, full_times)['basis']
    wide = np.stack(evolved, axis=-1).reshape(-1, len(basis))

    def propagate(ket):
        coefficients = initial_inverse @ ket
        merge(checks, instrument_span=np.linalg.norm(initial @ coefficients - ket))
        return (wide @ coefficients).reshape(len(g), len(full_times))

    ground_series = evolved[0] * np.vdot(evolved[0][:, zero], g)
    results, rows, factors = {}, [], []
    for d, B in enumerate((B0, B1)):
        for name, branches in branches_for(matrices, config.parts.unit, g, ground_series, propagate, d,
                                           record['commutator_max'] <= TOL, checks):
            obs, joint, cq, residuals = analyze_strategy(branches, B, config.H_B, angles[d], meter, sample_positions)
            merge(checks, **residuals)
            results[name, d] = obs
            if name == 'honest':
                honest_joint, honest_cq, honest_obs = joint, cq, obs
                factors.append(np.stack([ket.T for _, ket in branches], axis=-1))
                values = expectation_series(config.H, branches[0][1]) + expectation_series(config.H, branches[1][1])
                merge(checks, invariant_full_energy=np.max(abs(values - values[zero])))
            for j, idx in enumerate(sample_positions):
                p, honest = joint[:, j, :], honest_joint[:, j, :]
                moments_j = moments(meter.levels, p)
                cq_gap = (sum(float(ensemble_distance(cq[m][j], honest_cq[m][j])) for m in POVM_OUTCOMES)
                          if name in ('delayed_local_measurement', 'coherent_A0_erase_choose') else None)
                if cq_gap is not None and full_times[idx] == 0.:
                    merge(checks, delayed_zero_honest_conditional_ensemble=cq_gap)
                e_tv, joint_tv = tv(p.sum(axis=1), honest.sum(axis=1)), tv(p, honest)
                rows.append({'candidate': record['candidate'], 'Jt': full_times[idx], 'declared_bit': d,
                             'strategy': name, 'E_pre': obs['E_pre'][idx], 'E_post': moments_j[0], 'W': obs['W'][idx],
                             'variance_E_post': moments_j[1], 'std_E_post': moments_j[2],
                             'mean_E_post_sign_agrees': bool(np.sign(obs['E_post'][idx]) == np.sign(honest_obs['E_post'][idx])),
                             'mean_W_sign_agrees': bool(np.sign(obs['W'][idx]) == np.sign(honest_obs['W'][idx])),
                             'energy_TV_vs_honest': e_tv, 'joint_TV_vs_honest': joint_tv,
                             'distribution_matches_honest': joint_tv <= SIGN_TOL,
                             'P_accept_E_post_negative': float(p[meter.levels < -SIGN_TOL].sum()),
                             'global_conditional_ensemble_D_vs_honest': cq_gap,
                             'E_post_levels': meter.levels.tolist(), 'joint_m_minus_plus': p.tolist()})

    honest = [results['honest', d] for d in range(2)]
    crossed = [results['crossed', d] for d in range(2)]
    w_flags = np.logical_and.reduce([(h['W'] > SIGN_TOL) & (c['W'] <= SIGN_TOL) for h, c in zip(honest, crossed)])
    e_flags = np.logical_and.reduce([(h['E_post'] < -SIGN_TOL) & (c['E_post'] > SIGN_TOL) for h, c in zip(honest, crossed)])
    # Honest channels are even under Theta time reversal, crossed channels odd.
    plus, minus = (np.searchsorted(full_times, sign * symmetry_times) for sign in (1, -1))
    parity_by_channel = {}
    for name, series, sign in (('honest', honest, 1), ('crossed', crossed, -1)):
        for d, obs in enumerate(series):
            residual = np.max(abs(obs['kappa'][plus] - sign * obs['kappa'][minus]))
            parity_by_channel[f'{name}_{d}'] = float(residual)
            merge(checks, temporal_kappa_theta=residual)
    failures = np.flatnonzero(~w_flags[scan_positions])
    last_pass = int(failures[0]-1) if len(failures) else len(times)-1
    duration = float(times[last_pass]) if last_pass >= 0 else 0.
    temporal_rows = [
        {'candidate': record['candidate'], 'Jt': t, 'strategy': name, 'declared_bit': d,
         **{field: series[i] for field, series in obs.items()},
         'honest_crossed_E_post_signs': bool(e_flags[i]), 'honest_crossed_W_signs': bool(w_flags[i]),
         'honest_crossed_E_post_gap': crossed[d]['E_post'][i] - honest[d]['E_post'][i],
         'honest_crossed_W_gap': honest[d]['W'][i] - crossed[d]['W'][i],
         'W_sign_agrees_with_honest': bool(np.sign(obs['W'][i]) == np.sign(honest[d]['W'][i]))}
        for name, d in results for obs in [results[name, d]] for t, i in zip(times, scan_positions)
    ]
    hiding_rows, hide_summary = hiding(config, record, algebras, factors, ground_series, full_times, early_log,
                                      scan_positions, sample_positions, zero, times, last_pass, checks)
    check_residuals(checks, TOL)
    return {'temporal': temporal_rows, 'adversarial': rows, 'hiding': hiding_rows, 'duration': duration,
            'first_W_loss': float(times[failures[0]]) if len(failures) else None,
            'W_passing_samples': int(w_flags[scan_positions].sum()),
            'theta_residuals': parity_by_channel, 'hiding_summary': hide_summary, 'validation': checks}


def hiding(config, record, algebras, factors, ground, full_times, early_log, scan_positions, sample_positions,
           zero, times, last_pass, checks):
    global_D = ensemble_distance(*factors)
    merge(checks, global_D_conservation=np.max(abs(global_D - global_D[zero])))
    coefficients = taylor_coefficients(config.H, [states[zero:zero+1] for states in factors])
    joint = config.parts.joint
    majoranas = (*joint['L'], *joint['R'])
    early_indices = np.searchsorted(full_times, early_log)
    cutoff = np.searchsorted(full_times, .95)
    report = np.unique(np.r_[scan_positions, early_indices, cutoff])
    selected = set(sample_positions)
    rows, summary = [], {}
    for label, algebra in algebras.items():
        rho0, rho1, D, probabilities, validation = reduced_distances(algebra, *factors)
        for bit, rho in enumerate((rho0, rho1)):
            merge(checks, reduction_expectations=validate_expectations(algebra, majoranas, factors[bit][sample_positions],
                                                                       rho[sample_positions]),
                  reduction_trace=np.max(abs(np.trace(rho, axis1=-2, axis2=-1) - 1)),
                  reduction_psd=max(0., -float(np.linalg.eigvalsh(rho).min())))
            if label == 'III' and config.eta == 1.:
                local_terms = dict(algebra.basis)
                H_B = sum(config.mu/2 * local_terms[i, config.parts.n+i]
                          for i in range(config.parts.a, config.parts.n)).toarray()
                H_B -= config.shift_B * np.eye(algebra.dimension)
                directly = factors[bit][sample_positions]
                ket_columns = directly.transpose(1, 0, 2).reshape(config.H.shape[0], -1)
                global_mean = np.sum(ket_columns.conj() * (config.H_B @ ket_columns), axis=0).reshape(len(sample_positions), -1).sum(axis=1)
                local_mean = np.einsum('tij,ji->t', rho[sample_positions], H_B)
                merge(checks, consistent_access_H_B_expectation=np.max(abs(global_mean - local_mean)))
        bare = algebra.ensemble(ground.T[:, :, None])
        zero_gap = max(float(norm_distance(rho[zero] - bare[zero])) for rho in (rho0, rho1))
        merge(checks, zero_delay_hiding=max(zero_gap, D[zero]), exceeds_global_D=max(0., float(np.max(D - global_D))),
              **{f'hiding_{key}': value for key, value in validation.items()})
        local = np.asarray([algebra.restriction(matrix) for matrix in coefficients])
        coefficient_norms = norm_distance(local)
        t = full_times[early_indices] / 1.
        predicted = local[0] + t[:, None, None]*local[1] + t[:, None, None]**2*local[2]
        error = norm_distance(rho0[early_indices] - rho1[early_indices] - predicted)
        fit = (t <= 1e-3) & (D[early_indices] > SIGN_TOL)
        exponent = float(np.polyfit(np.log(t[fit]), np.log(D[early_indices][fit]), 1)[0]) if fit.sum() >= 3 else None
        early_errors = dict(zip(early_indices, error))
        max_interval = float(D[scan_positions[:last_pass+1]].max()) if last_pass >= 0 else None
        summary[label] = {'initial_D': float(D[zero]), 'D_at_point95': float(D[cutoff]), 'max_D_in_initial_W_interval': max_interval,
                          'fitted_power': exponent, 'fit_count': int(fit.sum()), 'expansion_coefficients_half_trace_norm': coefficient_norms.tolist(),
                          'max_short_time_quadratic_remainder': float(error.max()), 'max_D': float(D[scan_positions].max())}
        for i in report:
            p0, p1 = probabilities[:, 0, i]
            repeated = {f'P_guess_K{K}': repeated_guessing(p0, p1, K) if i in selected else None for K in COPY_COUNTS}
            rows.append({'candidate': record['candidate'], 'Jt': full_times[i], 'model': label, 'D': D[i], 'global_D': global_D[i],
                         'P_guess': 0.5*(1 + D[i]), 'P_guess0_given_bit0': p0, 'P_guess0_given_bit1': p1,
                         'delayed_vs_honest_bit0_D': float(norm_distance(bare[i] - rho0[i])),
                         'delayed_vs_honest_bit1_D': float(norm_distance(bare[i] - rho1[i])),
                         'D0': coefficient_norms[0], 'D_linear_coeff': coefficient_norms[1], 'D_quadratic_coeff': coefficient_norms[2],
                         'fitted_power': exponent, 'second_order_error_D': early_errors.get(i),
                         'supports_H_B': set(config.energy_support).issubset(algebra.indices), **repeated})
    return rows, summary
