import os
import csv
import json
import time
import argparse
import datetime
import warnings
from itertools import combinations
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import scipy
import scipy.sparse

from syk_hamiltonian import generate_couplings
from mq_imbalanced import joint_majorana_operators, h_eta_register_pairing, ground_state_and_gap_mq
from symmetry import theta_operator, theta_parity, build_sigma_bilinear, build_sigma_quartic, _sparse_max_abs
from qet_protocol import (
    build_local_hamiltonians,
    verify_locality_condition,
    compute_xi_kappa,
    optimal_theta_closed_form,
    alice_injected_energy,
    energy_extracted_at_theta,
    run_qet,
)

NQ = 4
N_MODES = 2 * NQ
J = 1.0
SEED = 7
ETAS = np.round(np.linspace(0.0, 1.0, 11), 10)
MUS = np.geomspace(0.02, 5.0, 16)
PARTITIONS = (2, 3, 4, 5, 6)
# (eta, mu) points requested by Fig 4 and by the standard-point validation that are not
# on the mu grid (geomspace(0.02, 5, 16) contains neither 0.3 nor 0.1). They are scanned
# with the same code and stored with on_grid=False; they never enter the heatmaps.
EXTRA_POINTS = ((0.0, 0.3), (1.0, 0.1))
DISORDER_SEEDS = (7, 11, 13, 17, 19)

GAP_MIN = 1e-8
KAPPA_SAME_PARITY_TOL = 1e-13
COMMUTE_RTOL = 1e-12
LOCALITY_ATOL = 1e-10          # default of verify_locality_condition
NOISE_FLOOR_REL = 1e-13        # same criterion as run_qet
RESOLVED_FACTOR = 10.0         # same criterion as run_qet
E_A_MIN = 1e-14                # same criterion as run_qet for the efficiency
VALIDATION_TOL_REL = 1e-15
GS_OVERLAP_TOL = 1e-10
VALIDATION_RNG_SEED = 20261111
N_VALIDATION = 20
GS_CHECK_POINTS = ((0.0, float(MUS[7])), (0.5, float(MUS[0])), (1.0, float(MUS[15])))

STANDARD = {
    'eta': 0.0, 'mu': 0.3, 'a': 4,
    'type_A': 'quartic', 'idx_A': (0, 1, 2, 3),
    'type_B': 'bilinear', 'idx_B': (4, 5),
    'xi': 0.688, 'kappa': 2.468e-3, 'E_B': 2.212e-6,
}

RECORD_FIELDS = (
    'seed', 'eta', 'mu', 'a', 'type_A', 'idx_A', 'type_B', 'idx_B', 'parity_A', 'parity_B',
    'opposite_parity', 'xi', 'kappa', 'E_B', 'E_A', 'efficiency', 'theta_opt', 'gap', 'E0',
    'noise_floor', 'closed_form_discrepancy', 'E_B_resolved', 'valid', 'on_grid',
)

TYPE_SHORT = {'bilinear': 'b', 'quartic': 'q'}


def partition_modes(a):
    if not (0 < a < N_MODES):
        raise ValueError(f"a must be in 1..{N_MODES - 1}, got {a}")
    return tuple(range(a)), tuple(range(a, N_MODES))


def make_context(seed=SEED):
    joint = joint_majorana_operators(NQ)
    couplings = generate_couplings(N_MODES, J=J, seed=seed)
    return {
        'seed': seed,
        'joint': joint,
        'couplings': couplings,
        'U_theta': theta_operator(joint),
        'ops': {},
    }


def admissible_operators(a, side, joint_chi=None):
    # side 'A': Alice, Majoranas chi^L_i with i in M_A = {0..a-1}.
    # side 'B': Bob,   Majoranas chi^R_i with i in M_B = {a..N-1}.
    if side not in ('A', 'B'):
        raise ValueError(f"side must be 'A' or 'B', got {side}")
    if joint_chi is None:
        joint_chi = joint_majorana_operators(NQ)
    modes_A, modes_B = partition_modes(a)
    chi = joint_chi['L'] if side == 'A' else joint_chi['R']
    modes = modes_A if side == 'A' else modes_B
    ops = []
    for idx in combinations(modes, 2):
        ops.append(('bilinear', idx, build_sigma_bilinear(chi, idx)))
    for idx in combinations(modes, 4):
        ops.append(('quartic', idx, build_sigma_quartic(chi, idx)))
    return ops


def _operators_with_parity(ctx, a, side):
    key = (a, side)
    if key not in ctx['ops']:
        ops = admissible_operators(a, side, ctx['joint'])
        ctx['ops'][key] = [(t, idx, s, theta_parity(s, ctx['U_theta'])) for t, idx, s in ops]
    return ctx['ops'][key]


def dense_ground_state(H):
    w, v = np.linalg.eigh(H.toarray())
    return {'ground_state': v[:, 0], 'E0': float(w[0]), 'gap': float(w[1] - w[0])}


def operator_norm(M):
    return float(np.linalg.norm(M.toarray(), 2))


def alice_commutes_with_HB(sigma_A, H_B, norm_HB=None, rtol=COMMUTE_RTOL):
    if norm_HB is None:
        norm_HB = operator_norm(H_B)
    comm = sigma_A @ H_B - H_B @ sigma_A
    value = _sparse_max_abs(comm)
    threshold = rtol * norm_HB
    return bool(value < threshold), value, threshold


def xi_kappa_strict(gs, H, H_B, sigma_A, sigma_B):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        res = compute_xi_kappa(gs, H, H_B, sigma_A, sigma_B)
    relevant = [w for w in caught if 'kappa has non-negligible imaginary part' in str(w.message)]
    if relevant:
        raise RuntimeError(f"compute_xi_kappa: {relevant[0].message}")
    return res


def idx_str(idx):
    return '-'.join(str(i) for i in idx)


def op_label(t, idx):
    return f"{TYPE_SHORT[t]}{''.join(str(i) for i in idx)}"


def scan_point(eta, mu, seed=SEED, partitions=PARTITIONS, gap_min=GAP_MIN, on_grid=True, context=None):
    ctx = context if context is not None else make_context(seed)
    seed = ctx['seed']
    joint, c = ctx['joint'], ctx['couplings']

    H = h_eta_register_pairing(joint, c, c, eta, mu)
    diag = dense_ground_state(H)
    gs, E0, gap = diag['ground_state'], diag['E0'], diag['gap']
    valid = bool(gap >= gap_min)

    E_A_cache = {}
    records = []
    nan = float('nan')

    for a in partitions:
        modes_A, modes_B = partition_modes(a)
        ops_A = _operators_with_parity(ctx, a, 'A')
        ops_B = _operators_with_parity(ctx, a, 'B')

        if valid:
            loc = build_local_hamiltonians(joint, c, c, eta, mu, modes_A, modes_B, gs)
            if _sparse_max_abs(loc['H_rest']) != 0.0:
                raise RuntimeError(f"H_rest != 0 for a={a} (eta={eta}, mu={mu})")
            H_B = loc['H_B']
            norm_HB = operator_norm(H_B)

        for tA, iA, sA, pA in ops_A:
            for tB, iB, sB, pB in ops_B:
                ctx_str = (f"seed={seed}, eta={eta}, mu={mu}, a={a}, "
                           f"sigma_A={tA}{iA}, sigma_B={tB}{iB}")
                rec = {
                    'seed': seed, 'eta': float(eta), 'mu': float(mu), 'a': a,
                    'type_A': tA, 'idx_A': iA, 'type_B': tB, 'idx_B': iB,
                    'parity_A': pA, 'parity_B': pB, 'opposite_parity': bool(pA != pB),
                    'gap': gap, 'E0': E0, 'valid': valid, 'on_grid': bool(on_grid),
                }
                if not valid:
                    rec.update({k: nan for k in ('xi', 'kappa', 'E_B', 'E_A', 'efficiency', 'theta_opt',
                                                 'noise_floor', 'closed_form_discrepancy')})
                    rec['E_B_resolved'] = False
                    records.append(rec)
                    continue

                if not verify_locality_condition(H, H_B, sB, atol=LOCALITY_ATOL):
                    raise RuntimeError(f"locality (a) [H, sigma_B] != [H_B, sigma_B]: {ctx_str}")
                ok_b, val_b, thr_b = alice_commutes_with_HB(sA, H_B, norm_HB)
                if not ok_b:
                    raise RuntimeError(
                        f"locality (b) [sigma_A, H_B] != 0: max|.|={val_b:.3e} >= {thr_b:.3e}: {ctx_str}")

                try:
                    corr = xi_kappa_strict(gs, H, H_B, sA, sB)
                except RuntimeError as exc:
                    raise RuntimeError(f"{exc}: {ctx_str}") from None
                xi, kappa = corr['xi'], corr['kappa']

                if pA == pB and abs(kappa) >= KAPPA_SAME_PARITY_TOL:
                    raise RuntimeError(
                        f"same-parity pair with |kappa|={abs(kappa):.3e} >= {KAPPA_SAME_PARITY_TOL}: {ctx_str}")

                try:
                    closed = optimal_theta_closed_form(xi, kappa, sign=+1)
                except ValueError as exc:
                    raise RuntimeError(f"closed form undefined ({exc}): {ctx_str}") from None
                E_B = -closed['energy_predicted']
                noise_floor = NOISE_FLOOR_REL * max(1.0, abs(xi))
                E_direct = energy_extracted_at_theta(gs, H_B, sA, sB, closed['theta'])
                discrepancy = abs(E_direct - closed['energy_predicted'])
                if discrepancy > noise_floor:
                    raise RuntimeError(
                        f"closed form inconsistent with direct evaluation: {discrepancy:.3e} > "
                        f"{noise_floor:.3e}: {ctx_str}")

                if iA not in E_A_cache:
                    E_A_cache[iA] = alice_injected_energy(gs, H, sA)
                E_A = E_A_cache[iA]
                efficiency = float(E_B / E_A) if E_A > E_A_MIN else nan

                rec.update({
                    'xi': xi, 'kappa': kappa, 'E_B': E_B, 'E_A': E_A, 'efficiency': efficiency,
                    'theta_opt': closed['theta'], 'noise_floor': noise_floor,
                    'closed_form_discrepancy': discrepancy,
                    'E_B_resolved': bool(E_B > RESOLVED_FACTOR * noise_floor),
                })
                records.append(rec)

    return records


def records_to_arrays(records):
    cols = {}
    for f in RECORD_FIELDS:
        vals = [r[f] for r in records]
        if f in ('idx_A', 'idx_B'):
            cols[f] = np.array([idx_str(v) for v in vals], dtype='<U16')
        elif f in ('type_A', 'type_B'):
            cols[f] = np.array(vals, dtype='<U8')
        elif f in ('E_B_resolved', 'valid', 'on_grid', 'opposite_parity'):
            cols[f] = np.array(vals, dtype=bool)
        elif f in ('seed', 'a', 'parity_A', 'parity_B'):
            cols[f] = np.array(vals, dtype=np.int64)
        else:
            cols[f] = np.array(vals, dtype=np.float64)
    return cols


def reduce_max(cols, a, quantity='E_B', etas=ETAS, mus=MUS):
    # Cell value = max over opposite-parity pairs of `quantity` at (eta, mu, a).
    # status: 0 resolved, 1 unresolved (the maximizing pair has E_B_resolved=False,
    # or the quantity is undefined for every pair), 2 invalid (gap < GAP_MIN).
    n_e, n_m = len(etas), len(mus)
    value = np.full((n_e, n_m), np.nan)
    raw = np.full((n_e, n_m), np.nan)
    status = np.full((n_e, n_m), 1, dtype=int)
    arg_A = np.full((n_e, n_m), '', dtype='<U16')
    arg_B = np.full((n_e, n_m), '', dtype='<U16')
    base = cols['on_grid'] & (cols['a'] == a) & cols['opposite_parity']
    for i, eta in enumerate(etas):
        m_eta = base & np.isclose(cols['eta'], eta, rtol=0, atol=1e-12)
        for j, mu in enumerate(mus):
            m = np.flatnonzero(m_eta & np.isclose(cols['mu'], mu, rtol=1e-12, atol=0))
            if m.size == 0:
                raise RuntimeError(f"no records for eta={eta}, mu={mu}, a={a}")
            if not cols['valid'][m].all():
                status[i, j] = 2
                continue
            q = cols[quantity][m]
            if np.all(np.isnan(q)):
                continue
            k = m[np.nanargmax(q)]
            raw[i, j] = cols[quantity][k]
            arg_A[i, j] = f"{TYPE_SHORT[cols['type_A'][k]]}{cols['idx_A'][k].replace('-', '')}"
            arg_B[i, j] = f"{TYPE_SHORT[cols['type_B'][k]]}{cols['idx_B'][k].replace('-', '')}"
            if cols['E_B_resolved'][k]:
                value[i, j] = raw[i, j]
                status[i, j] = 0
    return {'value': value, 'raw': raw, 'status': status, 'arg_A': arg_A, 'arg_B': arg_B}


def _metadata(seed, etas, mus, partitions, extra_points, extra=None):
    meta = {
        'seed': seed, 'J': J, 'Nq': NQ, 'n_majorana_per_side': N_MODES, 'dim': 2 ** (2 * NQ),
        'couplings': 'generate_couplings(8, J, seed); couplings_L == couplings_R',
        'etas': [float(x) for x in etas], 'mus': [float(x) for x in mus],
        'mu_grid': 'np.geomspace(0.02, 5.0, 16)', 'partitions': list(partitions),
        'extra_points_off_grid': [list(p) for p in extra_points],
        'tolerances': {
            'gap_min': GAP_MIN, 'kappa_same_parity': KAPPA_SAME_PARITY_TOL,
            'commute_b_rtol_vs_opnorm_HB': COMMUTE_RTOL, 'locality_a_atol': LOCALITY_ATOL,
            'noise_floor_rel': NOISE_FLOOR_REL, 'resolved_factor': RESOLVED_FACTOR,
            'E_A_min_for_efficiency': E_A_MIN, 'validation_tol_rel': VALIDATION_TOL_REL,
            'gs_overlap_tol': GS_OVERLAP_TOL,
        },
        'date': datetime.datetime.now().isoformat(timespec='seconds'),
        'numpy': np.__version__, 'scipy': scipy.__version__,
    }
    if extra:
        meta.update(extra)
    return meta


def save_results(cols, meta, prefix, grids=None):
    os.makedirs(os.path.dirname(prefix) or '.', exist_ok=True)
    payload = dict(cols)
    if grids:
        payload.update(grids)
    payload['meta_json'] = np.array(json.dumps(meta))
    np.savez_compressed(prefix + '.npz', **payload)
    with open(prefix + '.csv', 'w', newline='') as fh:
        for k, v in meta.items():
            fh.write(f"# {k}: {json.dumps(v)}\n")
        w = csv.writer(fh)
        w.writerow(RECORD_FIELDS)
        n = len(cols['eta'])
        for r in range(n):
            row = []
            for f in RECORD_FIELDS:
                v = cols[f][r]
                if isinstance(v, (np.floating, float)):
                    row.append(repr(float(v)))
                elif isinstance(v, np.bool_):
                    row.append(str(bool(v)))
                else:
                    row.append(str(v))
            w.writerow(row)


def load_results(path):
    with np.load(path, allow_pickle=False) as d:
        out = {k: d[k] for k in d.files}
    out['meta'] = json.loads(str(out.pop('meta_json')))
    return out


_WORKER = {}


def _init_worker(seed):
    _WORKER.clear()
    _WORKER.update(make_context(seed))


def _point_task(args):
    eta, mu, partitions, on_grid = args
    return scan_point(eta, mu, partitions=partitions, on_grid=on_grid, context=_WORKER)


def _run_qet_task(args):
    eta, mu, a, tA, iA, tB, iB = args
    modes_A, modes_B = partition_modes(a)
    c = _WORKER['couplings']
    res = run_qet(_WORKER['joint'], c, c, eta, mu, modes_A, modes_B, iA, iB, tA, tB)
    return {k: res[k] for k in ('xi', 'kappa', 'E_B', 'E_A', 'gap', 'E_B_resolved', 'noise_floor')}


def _gs_check_task(args):
    eta, mu = args
    c = _WORKER['couplings']
    H = h_eta_register_pairing(_WORKER['joint'], c, c, eta, mu)
    dense = dense_ground_state(H)
    sparse = ground_state_and_gap_mq(H)
    overlap = float(abs(np.vdot(dense['ground_state'], sparse['ground_state'])))
    return {
        'eta': eta, 'mu': mu, 'overlap': overlap,
        'dE0': abs(dense['E0'] - float(np.real(sparse['eigenvalues'][0]))),
        'dgap': abs(dense['gap'] - float(np.real(sparse['gap']))),
    }


def _set_single_thread_blas():
    for var in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ.setdefault(var, '1')


def _scan_records(pool, etas, mus, partitions, extra_points):
    tasks = [(float(e), float(m), tuple(partitions), True) for e in etas for m in mus]
    tasks += [(float(e), float(m), tuple(partitions), False) for e, m in extra_points]
    records = []
    for recs in pool.map(_point_task, tasks, chunksize=1):
        records.extend(recs)
    return records


def _grids(cols, etas, mus):
    n_e, n_m = len(etas), len(mus)
    gap = np.full((n_e, n_m), np.nan)
    E0 = np.full((n_e, n_m), np.nan)
    valid = np.zeros((n_e, n_m), dtype=bool)
    on = cols['on_grid']
    for i, e in enumerate(etas):
        for j, m in enumerate(mus):
            k = np.flatnonzero(on & np.isclose(cols['eta'], e, rtol=0, atol=1e-12)
                               & np.isclose(cols['mu'], m, rtol=1e-12, atol=0))[0]
            gap[i, j], E0[i, j], valid[i, j] = cols['gap'][k], cols['E0'][k], cols['valid'][k]
    return {'grid_eta': np.asarray(etas, float), 'grid_mu': np.asarray(mus, float),
            'grid_gap': gap, 'grid_E0': E0, 'grid_valid': valid}


def _find(cols, eta, mu, a, tA, iA, tB, iB, on_grid):
    m = np.flatnonzero(
        (cols['on_grid'] == on_grid) & np.isclose(cols['eta'], eta, rtol=0, atol=1e-12)
        & np.isclose(cols['mu'], mu, rtol=1e-12, atol=0) & (cols['a'] == a)
        & (cols['type_A'] == tA) & (cols['idx_A'] == idx_str(iA))
        & (cols['type_B'] == tB) & (cols['idx_B'] == idx_str(iB)))
    if m.size != 1:
        raise RuntimeError(f"expected one record, found {m.size}")
    return int(m[0])


def _validate(pool, cols):
    on = np.flatnonzero(cols['on_grid'] & cols['valid'] & cols['opposite_parity'])
    rng = np.random.default_rng(VALIDATION_RNG_SEED)
    chosen = [int(k) for k in rng.choice(on, size=N_VALIDATION, replace=False)]
    s = STANDARD
    k_std = _find(cols, s['eta'], s['mu'], s['a'], s['type_A'], s['idx_A'], s['type_B'], s['idx_B'], False)
    picks = chosen + [k_std]

    def idx_tuple(sv):
        return tuple(int(x) for x in sv.split('-'))

    tasks = [(float(cols['eta'][k]), float(cols['mu'][k]), int(cols['a'][k]),
              str(cols['type_A'][k]), idx_tuple(str(cols['idx_A'][k])),
              str(cols['type_B'][k]), idx_tuple(str(cols['idx_B'][k]))) for k in picks]
    results = list(pool.map(_run_qet_task, tasks, chunksize=1))

    rows = []
    for k, t, r in zip(picks, tasks, results):
        xi = float(cols['xi'][k])
        diff = abs(float(cols['E_B'][k]) - r['E_B'])
        tol = VALIDATION_TOL_REL * max(1.0, abs(xi))
        rows.append({
            'eta': t[0], 'mu': t[1], 'a': t[2], 'sigma_A': op_label(t[3], t[4]),
            'sigma_B': op_label(t[5], t[6]), 'standard': k == k_std,
            'xi_scan': xi, 'xi_run_qet': r['xi'], 'kappa_scan': float(cols['kappa'][k]),
            'kappa_run_qet': r['kappa'], 'E_B_scan': float(cols['E_B'][k]), 'E_B_run_qet': r['E_B'],
            'abs_diff_E_B': diff, 'tol': tol, 'pass': bool(diff < tol),
        })
        if not diff < tol:
            raise RuntimeError(f"scan vs run_qet mismatch: {rows[-1]}")

    std = rows[-1]
    checks = {
        'xi': (std['xi_scan'], s['xi'], 5e-4),
        'kappa': (std['kappa_scan'], s['kappa'], 5e-7),
        'E_B': (std['E_B_scan'], s['E_B'], 5e-10),
    }
    for name, (got, ref, tol) in checks.items():
        if abs(got - ref) > tol:
            raise RuntimeError(f"standard point: {name}={got} does not reproduce {ref}")
    return rows


def run_scan(seed=SEED, etas=ETAS, mus=MUS, partitions=PARTITIONS, extra_points=EXTRA_POINTS,
             out_prefix=None, n_workers=None, validate=True):
    _set_single_thread_blas()
    if out_prefix is None:
        out_prefix = os.path.join('results', f'qet_scan_seed{seed}')
    os.makedirs(os.path.dirname(out_prefix) or '.', exist_ok=True)
    n_workers = n_workers or min(os.cpu_count() or 1, 16)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(seed,)) as pool:
        records = _scan_records(pool, etas, mus, partitions, extra_points)
        t_scan = time.time() - t0
        cols = records_to_arrays(records)

        extra = {'scan_wall_time_s': t_scan, 'n_workers': n_workers, 'n_records': len(records)}
        same = (~cols['opposite_parity']) & cols['valid']
        extra['worst_abs_kappa_same_parity'] = float(np.max(np.abs(cols['kappa'][same]))) if same.any() else None

        if validate:
            gs_checks = list(pool.map(_gs_check_task, GS_CHECK_POINTS))
            for g in gs_checks:
                if not g['overlap'] > 1 - GS_OVERLAP_TOL:
                    raise RuntimeError(f"dense vs ground_state_and_gap_mq mismatch: {g}")
            val_rows = _validate(pool, cols)
            extra['gs_checks'] = gs_checks
            extra['validation_rng_seed'] = VALIDATION_RNG_SEED
            extra['validation_worst_abs_diff_E_B'] = max(r['abs_diff_E_B'] for r in val_rows)
            extra['validation_worst_ratio_to_tol'] = max(r['abs_diff_E_B'] / r['tol'] for r in val_rows)
            with open(out_prefix + '_validation.csv', 'w', newline='') as fh:
                w = csv.DictWriter(fh, fieldnames=list(val_rows[0].keys()))
                w.writeheader()
                w.writerows(val_rows)
    extra['total_wall_time_s'] = time.time() - t0

    meta = _metadata(seed, etas, mus, partitions, extra_points, extra)
    save_results(cols, meta, out_prefix, grids=_grids(cols, etas, mus))
    return cols, meta


def run_disorder(seeds=DISORDER_SEEDS, a=4, etas=ETAS, mus=MUS, out_prefix=None, n_workers=None,
                 reference_path=None):
    _set_single_thread_blas()
    if out_prefix is None:
        out_prefix = os.path.join('results', f'qet_scan_disorder_a{a}')
    n_workers = n_workers or min(os.cpu_count() or 1, 16)
    t0 = time.time()
    maps, status, arg_A, arg_B, gaps, all_cols = [], [], [], [], [], []
    for seed in seeds:
        with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(seed,)) as pool:
            records = _scan_records(pool, etas, mus, (a,), ())
        cols = records_to_arrays(records)
        all_cols.append(cols)
        red = reduce_max(cols, a, 'E_B', etas, mus)
        maps.append(np.log10(red['value']))
        status.append(red['status'])
        arg_A.append(red['arg_A'])
        arg_B.append(red['arg_B'])
        gaps.append(_grids(cols, etas, mus)['grid_gap'])
    maps = np.array(maps)
    status = np.array(status)

    # Mean and sample std (ddof=1) only where all seeds are valid and resolved; no filling.
    complete = np.all(status == 0, axis=0)
    n_available = np.sum(status == 0, axis=0)
    mean = np.where(complete, np.mean(maps, axis=0), np.nan)
    std = np.where(complete, np.std(maps, axis=0, ddof=1), np.nan)

    peaks = []
    for s_i, seed in enumerate(seeds):
        m = np.where(status[s_i] == 0, maps[s_i], -np.inf)
        i, j = np.unravel_index(np.argmax(m), m.shape)
        peaks.append({'seed': seed, 'eta': float(etas[i]), 'mu': float(mus[j]),
                      'log10_E_B': float(maps[s_i][i, j]), 'sigma_A': str(arg_A[s_i][i, j]),
                      'sigma_B': str(arg_B[s_i][i, j])})

    reference_check = None
    if reference_path and os.path.exists(reference_path) and SEED in seeds:
        ref = load_results(reference_path)
        mine = all_cols[list(seeds).index(SEED)]
        sel = ref['on_grid'] & (ref['a'] == a)
        same_order = all(np.array_equal(ref[f][sel], mine[f]) for f in ('eta', 'mu', 'idx_A', 'idx_B'))
        reference_check = {
            'same_records_as_main_scan': bool(same_order),
            'max_abs_diff_E_B': float(np.nanmax(np.abs(ref['E_B'][sel] - mine['E_B']))) if same_order else None,
        }

    meta = _metadata(None, etas, mus, (a,), (), {
        'seeds': list(seeds), 'a': a, 'quantity': 'log10(max over opposite-parity pairs of E_B)',
        'mean_std_rule': 'computed only where all seeds are valid and resolved; std with ddof=1',
        'peaks': peaks, 'reference_check_seed7': reference_check,
        'wall_time_s': time.time() - t0,
    })
    os.makedirs(os.path.dirname(out_prefix) or '.', exist_ok=True)
    np.savez_compressed(
        out_prefix + '.npz', seeds=np.array(seeds), grid_eta=np.asarray(etas, float),
        grid_mu=np.asarray(mus, float), log10_max_E_B=maps, status=status,
        arg_A=np.array(arg_A), arg_B=np.array(arg_B), gap=np.array(gaps),
        mean=mean, std=std, n_available=n_available, meta_json=np.array(json.dumps(meta)))
    with open(out_prefix + '.csv', 'w', newline='') as fh:
        for k, v in meta.items():
            fh.write(f"# {k}: {json.dumps(v)}\n")
        w = csv.writer(fh)
        w.writerow(['eta', 'mu'] + [f'log10_max_E_B_seed{s}' for s in seeds]
                   + [f'status_seed{s}' for s in seeds] + ['n_available', 'mean', 'std'])
        for i, e in enumerate(etas):
            for j, m in enumerate(mus):
                w.writerow([repr(float(e)), repr(float(m))]
                           + [repr(float(maps[s, i, j])) for s in range(len(seeds))]
                           + [int(status[s, i, j]) for s in range(len(seeds))]
                           + [int(n_available[i, j]), repr(float(mean[i, j])), repr(float(std[i, j]))])
    return meta


from syk_hamiltonian import syk_hamiltonian
from mq_imbalanced import coupling_hamiltonian

ETA_C_MAX = 3.0
ETA_C_TOL = 1e-6
ETA_C_OVERLAP_TOL = 1e-10


def hamiltonian_parts(ctx):
    if 'H_parts' not in ctx:
        joint, c = ctx['joint'], ctx['couplings']
        ctx['H_parts'] = (syk_hamiltonian(joint['L'], c), syk_hamiltonian(joint['R'], c),
                          coupling_hamiltonian(joint))
    return ctx['H_parts']


def hamiltonian_eta_mu(ctx, eta, mu):
    # Same expression and operation order as h_eta_register_pairing, with cached parts.
    H_L, H_R, H_LR = hamiltonian_parts(ctx)
    return (1 + eta) * H_L + (1 - eta) * H_R + mu * H_LR


def eta_c(mu, seed=SEED, context=None, eta_max=ETA_C_MAX, tol=ETA_C_TOL, overlap_tol=ETA_C_OVERLAP_TOL):
    # First eta > 0 at which the dense ground state stops being g(0). The predicate
    # "|<g(0)|g(eta)>| > 1 - overlap_tol" is monotone in eta because g(0) is an eigenstate
    # of H(eta) for every eta and the ground energy is concave in eta, so once another
    # level drops below E0 it stays below; bisection is therefore well defined.
    ctx = context if context is not None else make_context(seed)
    d0 = dense_ground_state(hamiltonian_eta_mu(ctx, 0.0, mu))
    g0 = d0['ground_state']

    def probe(eta):
        d = dense_ground_state(hamiltonian_eta_mu(ctx, eta, mu))
        return d, float(abs(np.vdot(g0, d['ground_state'])))

    d_hi, ov_hi = probe(eta_max)
    out = {'mu': float(mu), 'seed': ctx['seed'], 'E0': d0['E0'], 'gap_eta0': d0['gap'],
           'eta_max': eta_max, 'tol': tol, 'overlap_tol': overlap_tol}
    if ov_hi > 1 - overlap_tol:
        out.update({'crossed': False, 'eta_c': float('nan'), 'eta_lo': eta_max, 'eta_hi': float('nan'),
                    'gap_before': d_hi['gap'], 'overlap_after': float('nan'), 'n_iter': 0})
        return out

    lo, hi, d_lo, ov_after, n = 0.0, eta_max, d0, ov_hi, 0
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        d, ov = probe(mid)
        if ov > 1 - overlap_tol:
            lo, d_lo = mid, d
        else:
            hi, ov_after = mid, ov
        n += 1
    out.update({'crossed': True, 'eta_c': 0.5 * (lo + hi), 'eta_lo': lo, 'eta_hi': hi,
                'gap_before': d_lo['gap'], 'E0_before': d_lo['E0'], 'overlap_after': ov_after, 'n_iter': n})
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--workers', type=int, default=None)
    p.add_argument('--skip-main', action='store_true')
    p.add_argument('--skip-disorder', action='store_true')
    args = p.parse_args()
    if not args.skip_main:
        _, meta = run_scan(n_workers=args.workers)
        print(f"main scan: {meta['n_records']} records, scan {meta['scan_wall_time_s']:.1f}s, "
              f"total {meta['total_wall_time_s']:.1f}s", flush=True)
    if not args.skip_disorder:
        meta = run_disorder(n_workers=args.workers,
                            reference_path=os.path.join('results', f'qet_scan_seed{SEED}.npz'))
        print(f"disorder: {meta['wall_time_s']:.1f}s", flush=True)


if __name__ == '__main__':
    main()
