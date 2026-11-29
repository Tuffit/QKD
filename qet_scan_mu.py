import os
import csv
import json
import time
import argparse
import datetime
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import scipy

from qet_protocol import expectation, optimal_theta_closed_form, run_qet
import qet_scan as qs

MUS_FINE = np.geomspace(0.02, 1.0, 40)
ETA_PROBES = (0.0, 1.0)
DELTA = 1e-3
XI_LINEAR_TOL_REL = 1e-13
KAPPA_ETA_TOL = 1e-13
VALIDATION_ETAS = ('0', '0.5', 'eta_c-delta')
VALIDATION_RNG_SEED = 20261112
N_VALIDATION = 10
DISORDER_SEEDS = (7, 11, 13, 17, 19)
DISORDER_PARTITIONS = (4, 6)
TAGS = ('eta0', 'eta1', 'etac')

FIELDS = (
    'seed', 'mu', 'a', 'type_A', 'idx_A', 'type_B', 'idx_B', 'kappa', 'c', 's', 'E_A_eta0',
    'eta_c', 'eta_c_found', 'gap_before_crossing',
    'eta_eta0', 'eta_eta1', 'eta_etac',
    'xi_eta0', 'xi_eta1', 'xi_etac',
    'E_B_eta0', 'E_B_eta1', 'E_B_etac',
    'ratio_eta0', 'ratio_eta1', 'ratio_etac',
    'resolved_eta0', 'resolved_eta1', 'resolved_etac',
    'same_state_eta0', 'same_state_eta1', 'same_state_etac',
    'gap_eta0', 'gap_eta1', 'gap_etac',
    'valid_eta0', 'valid_eta1', 'valid_etac',
)
STR_FIELDS = {'type_A': '<U8', 'type_B': '<U8', 'idx_A': '<U16', 'idx_B': '<U16'}
BOOL_PREFIXES = ('eta_c_found', 'resolved_', 'same_state_', 'valid_')
INT_FIELDS = ('seed', 'a')

_W = {}


def _init_worker(seed):
    _W.clear()
    _W.update(qs.make_context(seed))


def _coupling_B(ctx, mu, a):
    joint = ctx['joint']
    _, modes_B = qs.partition_modes(a)
    out = None
    for i in modes_B:
        term = 1j * mu * (joint['L'][i] @ joint['R'][i])
        out = term if out is None else out + term
    return out


def xi_components(ctx, gs, mu, a, sigma_B):
    # xi(eta) = c + (1 - eta) s for every eta below eta_c, with
    #   s = <sigma_B H_R sigma_B> - <H_R>,  c = <sigma_B C_B sigma_B> - <C_B>,
    #   C_B = i mu sum_{j in M_B} chi^L_j chi^R_j  (the coupling block of H_B).
    _, H_R, _ = qs.hamiltonian_parts(ctx)
    C_B = _coupling_B(ctx, mu, a)
    s = expectation(sigma_B @ H_R @ sigma_B, gs) - expectation(H_R, gs)
    c = expectation(sigma_B @ C_B @ sigma_B, gs) - expectation(C_B, gs)
    return c, s


def _key(r):
    return (r['a'], r['type_A'], r['idx_A'], r['type_B'], r['idx_B'])


def mu_point(mu, partitions=qs.PARTITIONS, context=None, seed=qs.SEED, delta=DELTA):
    ctx = context if context is not None else qs.make_context(seed)
    ec = qs.eta_c(mu, context=ctx)
    g0 = qs.dense_ground_state(qs.hamiltonian_eta_mu(ctx, 0.0, mu))['ground_state']

    etas = {'eta0': 0.0, 'eta1': 1.0}
    if ec['crossed'] and ec['eta_c'] - delta > 0:
        etas['etac'] = ec['eta_c'] - delta

    per_eta = {}
    same_state = {}
    for tag, eta in etas.items():
        d = qs.dense_ground_state(qs.hamiltonian_eta_mu(ctx, eta, mu))
        same_state[tag] = bool(abs(np.vdot(g0, d['ground_state'])) > 1 - qs.ETA_C_OVERLAP_TOL)
        recs = qs.scan_point(eta, mu, partitions=partitions, on_grid=False, context=ctx)
        per_eta[tag] = {_key(r): r for r in recs if r['opposite_parity']}

    sB_by_key = {}
    for a in partitions:
        for t, idx, s, _ in qs._operators_with_parity(ctx, a, 'B'):
            sB_by_key[(a, t, idx)] = s

    cs_cache = {}
    nan = float('nan')
    out = []
    for k, r0 in per_eta['eta0'].items():
        a = k[0]
        rec = {
            'seed': ctx['seed'], 'mu': float(mu), 'a': a,
            'type_A': k[1], 'idx_A': k[2], 'type_B': k[3], 'idx_B': k[4],
            'E_A_eta0': r0['E_A'], 'eta_c': ec['eta_c'], 'eta_c_found': bool(ec['crossed']),
            'gap_before_crossing': ec['gap_before'] if ec['crossed'] else nan,
        }
        if not r0['valid']:
            raise RuntimeError(f"eta=0 ground state not valid at mu={mu}")
        if (a, k[3], k[4]) not in cs_cache:
            cs_cache[(a, k[3], k[4])] = xi_components(ctx, g0, mu, a, sB_by_key[(a, k[3], k[4])])
        c, s = cs_cache[(a, k[3], k[4])]
        rec['c'], rec['s'] = c, s
        kappa0 = r0['kappa']
        rec['kappa'] = kappa0

        for tag in TAGS:
            if tag not in etas:
                for f in ('eta', 'xi', 'E_B', 'ratio', 'gap'):
                    rec[f'{f}_{tag}'] = nan
                rec[f'resolved_{tag}'] = False
                rec[f'same_state_{tag}'] = False
                rec[f'valid_{tag}'] = False
                continue
            r = per_eta[tag][k]
            eta = etas[tag]
            ctx_str = f"seed={ctx['seed']}, mu={mu}, eta={eta}, pair={k}"
            rec[f'eta_{tag}'] = eta
            rec[f'xi_{tag}'] = r['xi']
            rec[f'E_B_{tag}'] = r['E_B']
            rec[f'gap_{tag}'] = r['gap']
            rec[f'valid_{tag}'] = r['valid']
            rec[f'resolved_{tag}'] = r['E_B_resolved']
            rec[f'same_state_{tag}'] = same_state[tag]
            rec[f'ratio_{tag}'] = r['E_B'] / (abs(kappa0) / 2)
            if not r['valid']:
                raise RuntimeError(f"gap below threshold: {ctx_str}")
            if same_state[tag]:
                if abs(r['kappa'] - kappa0) >= KAPPA_ETA_TOL:
                    raise RuntimeError(f"kappa depends on eta: |dkappa|={abs(r['kappa'] - kappa0):.3e}: {ctx_str}")
                pred = c + (1 - eta) * s
                if abs(r['xi'] - pred) >= XI_LINEAR_TOL_REL * max(1.0, abs(r['xi'])):
                    raise RuntimeError(f"xi != c + (1-eta) s: |diff|={abs(r['xi'] - pred):.3e}: {ctx_str}")
                if r['xi'] < 0:
                    raise RuntimeError(f"xi < 0 below eta_c: xi={r['xi']}: {ctx_str}")
                if rec[f'ratio_{tag}'] > 1:
                    raise RuntimeError(f"E_B > |kappa|/2 below eta_c: ratio={rec[f'ratio_{tag}']}: {ctx_str}")
        out.append(rec)
    return {'records': out, 'eta_c': ec}


def _mu_task(args):
    mu, partitions = args
    return mu_point(mu, partitions=partitions, context=_W)


def _eta_c_task(mu):
    return qs.eta_c(mu, context=_W)


def _validation_task(args):
    mu, eta, a, tA, iA, tB, iB = args
    modes_A, modes_B = qs.partition_modes(a)
    c = _W['couplings']
    r = run_qet(_W['joint'], c, c, eta, mu, modes_A, modes_B, iA, iB, tA, tB)
    return {k: r[k] for k in ('xi', 'kappa', 'E_B', 'gap')}


def to_columns(records, fields=FIELDS):
    cols = {}
    for f in fields:
        vals = [r[f] for r in records]
        if f in STR_FIELDS:
            if f.startswith('idx'):
                vals = [qs.idx_str(v) for v in vals]
            cols[f] = np.array(vals, dtype=STR_FIELDS[f])
        elif f.startswith(BOOL_PREFIXES):
            cols[f] = np.array(vals, dtype=bool)
        elif f in INT_FIELDS:
            cols[f] = np.array(vals, dtype=np.int64)
        else:
            cols[f] = np.array(vals, dtype=np.float64)
    return cols


def save_table(cols, fields, meta, prefix, extra_arrays=None):
    os.makedirs(os.path.dirname(prefix) or '.', exist_ok=True)
    payload = dict(cols)
    if extra_arrays:
        payload.update(extra_arrays)
    payload['meta_json'] = np.array(json.dumps(meta))
    np.savez_compressed(prefix + '.npz', **payload)
    with open(prefix + '.csv', 'w', newline='') as fh:
        for k, v in meta.items():
            fh.write(f"# {k}: {json.dumps(v)}\n")
        w = csv.writer(fh)
        w.writerow(fields)
        for i in range(len(cols[fields[0]])):
            row = []
            for f in fields:
                v = cols[f][i]
                if isinstance(v, np.floating):
                    row.append(repr(float(v)))
                elif isinstance(v, np.bool_):
                    row.append(str(bool(v)))
                else:
                    row.append(str(v))
            w.writerow(row)


def _meta(extra):
    meta = {
        'Nq': qs.NQ, 'J': qs.J, 'couplings': 'generate_couplings(8, J, seed); couplings_L == couplings_R',
        'tolerances': {
            'eta_c_bisection_tol': qs.ETA_C_TOL, 'eta_c_overlap_tol': qs.ETA_C_OVERLAP_TOL,
            'eta_c_range': [0.0, qs.ETA_C_MAX], 'delta': DELTA,
            'xi_linear_tol_rel': XI_LINEAR_TOL_REL, 'kappa_eta_tol': KAPPA_ETA_TOL,
            'gap_min': qs.GAP_MIN, 'kappa_same_parity': qs.KAPPA_SAME_PARITY_TOL,
            'noise_floor_rel': qs.NOISE_FLOOR_REL, 'resolved_factor': qs.RESOLVED_FACTOR,
            'validation_tol_rel': qs.VALIDATION_TOL_REL,
        },
        'date': datetime.datetime.now().isoformat(timespec='seconds'),
        'numpy': np.__version__, 'scipy': scipy.__version__,
    }
    meta.update(extra)
    return meta


def _validate(pool, cols):
    rng = np.random.default_rng(VALIDATION_RNG_SEED)
    picks = [int(k) for k in rng.choice(len(cols['mu']), size=N_VALIDATION, replace=False)]

    def idx_tuple(s):
        return tuple(int(x) for x in s.split('-'))

    jobs, meta_jobs = [], []
    for k in picks:
        base = (int(cols['a'][k]), str(cols['type_A'][k]), idx_tuple(str(cols['idx_A'][k])),
                str(cols['type_B'][k]), idx_tuple(str(cols['idx_B'][k])))
        mu = float(cols['mu'][k])
        kappa, c, s = float(cols['kappa'][k]), float(cols['c'][k]), float(cols['s'][k])
        xi_half = c + 0.5 * s
        targets = {
            '0': (0.0, float(cols['E_B_eta0'][k]), float(cols['xi_eta0'][k])),
            '0.5': (0.5, -optimal_theta_closed_form(xi_half, kappa)['energy_predicted'], xi_half),
        }
        if np.isfinite(cols['eta_etac'][k]):
            targets['eta_c-delta'] = (float(cols['eta_etac'][k]), float(cols['E_B_etac'][k]),
                                      float(cols['xi_etac'][k]))
        for label, (eta, e_scan, xi) in targets.items():
            jobs.append((mu, eta) + base)
            meta_jobs.append((k, label, eta, e_scan, xi))
    results = list(pool.map(_validation_task, jobs, chunksize=1))

    rows = []
    for (k, label, eta, e_scan, xi), job, r in zip(meta_jobs, jobs, results):
        diff = abs(e_scan - r['E_B'])
        tol = qs.VALIDATION_TOL_REL * max(1.0, abs(xi))
        row = {'record': k, 'mu': job[0], 'eta_label': label, 'eta': eta, 'a': job[2],
               'sigma_A': qs.op_label(job[3], job[4]), 'sigma_B': qs.op_label(job[5], job[6]),
               'E_B_scan': e_scan, 'E_B_run_qet': r['E_B'], 'xi_scan': xi, 'xi_run_qet': r['xi'],
               'abs_diff_E_B': diff, 'tol': tol, 'pass': bool(diff < tol),
               'E_B_source': 'closed form with c + (1-eta) s' if label == '0.5' else 'scan_point'}
        rows.append(row)
    failed = [r for r in rows if not r['pass']]
    if failed:
        raise RuntimeError(f"run_qet validation failed: {failed}")
    return rows


def run_mu_fine(seed=qs.SEED, mus=MUS_FINE, grid_mus=qs.MUS, partitions=qs.PARTITIONS,
                out_prefix=None, n_workers=None, validate=True):
    qs._set_single_thread_blas()
    out_prefix = out_prefix or os.path.join('results', f'qet_scan_mu_fine_seed{seed}')
    os.makedirs(os.path.dirname(out_prefix) or '.', exist_ok=True)
    n_workers = n_workers or min(os.cpu_count() or 1, 16)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(seed,)) as pool:
        outs = list(pool.map(_mu_task, [(float(m), tuple(partitions)) for m in mus], chunksize=1))
        t_scan = time.time() - t0
        grid_ec = list(pool.map(_eta_c_task, [float(m) for m in grid_mus], chunksize=1))
        records = [r for o in outs for r in o['records']]
        cols = to_columns(records)
        val_rows = _validate(pool, cols) if validate else []
    ec_fine = [o['eta_c'] for o in outs]

    extra = {
        'seed': seed, 'mus': [float(m) for m in mus], 'mu_grid': 'np.geomspace(0.02, 1.0, 40)',
        'partitions': list(partitions), 'n_records': len(records),
        'validation_rng_seed': VALIDATION_RNG_SEED,
        'validation_worst_abs_diff_E_B': max((r['abs_diff_E_B'] for r in val_rows), default=None),
        'validation_worst_ratio_to_tol': max((r['abs_diff_E_B'] / r['tol'] for r in val_rows), default=None),
        'scan_wall_time_s': t_scan, 'total_wall_time_s': time.time() - t0, 'n_workers': n_workers,
    }
    ec_arrays = {
        'fine_mu': np.asarray(mus, float),
        'fine_eta_c': np.array([e['eta_c'] for e in ec_fine]),
        'fine_eta_c_found': np.array([e['crossed'] for e in ec_fine]),
        'fine_gap_before': np.array([e['gap_before'] if e['crossed'] else np.nan for e in ec_fine]),
        'grid_mu': np.asarray(grid_mus, float),
        'grid_eta_c': np.array([e['eta_c'] for e in grid_ec]),
        'grid_eta_c_found': np.array([e['crossed'] for e in grid_ec]),
        'grid_eta_lo': np.array([e['eta_lo'] for e in grid_ec]),
        'grid_eta_hi': np.array([e['eta_hi'] for e in grid_ec]),
        'grid_gap_before': np.array([e['gap_before'] if e['crossed'] else np.nan for e in grid_ec]),
        'grid_gap_eta0': np.array([e['gap_eta0'] for e in grid_ec]),
    }
    save_table(cols, FIELDS, _meta(extra), out_prefix, ec_arrays)

    with open(out_prefix + '_eta_c.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['set', 'mu', 'crossed', 'eta_c', 'eta_lo', 'eta_hi', 'gap_before_crossing', 'gap_eta0',
                    'overlap_after', 'n_iter'])
        for name, lst in (('grid16', grid_ec), ('fine40', ec_fine)):
            for e in lst:
                w.writerow([name, repr(e['mu']), e['crossed'], repr(e['eta_c']), repr(e['eta_lo']),
                            repr(e['eta_hi']), repr(e['gap_before']), repr(e['gap_eta0']),
                            repr(e['overlap_after']), e['n_iter']])
    if val_rows:
        with open(out_prefix + '_validation.csv', 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(val_rows[0].keys()))
            w.writeheader()
            w.writerows(val_rows)
    return cols, extra


DIS_FIELDS = ('seed', 'mu', 'a', 'type_A', 'idx_A', 'type_B', 'idx_B', 'kappa', 'xi', 'E_B',
              'E_B_resolved', 'valid')


def _kappa_task(args):
    mu, partitions = args
    recs = qs.scan_point(0.0, mu, partitions=partitions, on_grid=False, context=_W)
    return [{f: r[f] for f in DIS_FIELDS} for r in recs if r['opposite_parity']]


def run_mu_fine_disorder(seeds=DISORDER_SEEDS, mus=MUS_FINE, partitions=DISORDER_PARTITIONS,
                         out_prefix=None, n_workers=None):
    # kappa does not depend on eta below eta_c (checked in run_mu_fine), so it is computed at eta=0.
    qs._set_single_thread_blas()
    out_prefix = out_prefix or os.path.join('results', 'qet_scan_mu_fine_disorder')
    n_workers = n_workers or min(os.cpu_count() or 1, 16)
    t0 = time.time()
    records = []
    for seed in seeds:
        with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(seed,)) as pool:
            for recs in pool.map(_kappa_task, [(float(m), tuple(partitions)) for m in mus], chunksize=1):
                records.extend(recs)
    cols = {}
    for f in DIS_FIELDS:
        vals = [r[f] for r in records]
        if f in STR_FIELDS:
            vals = [qs.idx_str(v) for v in vals] if f.startswith('idx') else vals
            cols[f] = np.array(vals, dtype=STR_FIELDS[f])
        elif f in ('E_B_resolved', 'valid'):
            cols[f] = np.array(vals, dtype=bool)
        elif f in INT_FIELDS:
            cols[f] = np.array(vals, dtype=np.int64)
        else:
            cols[f] = np.array(vals, dtype=np.float64)
    extra = {'seeds': list(seeds), 'mus': [float(m) for m in mus], 'partitions': list(partitions),
             'eta': 0.0, 'wall_time_s': time.time() - t0, 'n_records': len(records)}
    save_table(cols, DIS_FIELDS, _meta(extra), out_prefix)
    return cols, extra


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--workers', type=int, default=None)
    p.add_argument('--skip-main', action='store_true')
    p.add_argument('--skip-disorder', action='store_true')
    args = p.parse_args()
    if not args.skip_main:
        _, extra = run_mu_fine(n_workers=args.workers)
        print(f"mu fine scan: {extra['n_records']} records, scan {extra['scan_wall_time_s']:.1f}s, "
              f"total {extra['total_wall_time_s']:.1f}s", flush=True)
    if not args.skip_disorder:
        _, extra = run_mu_fine_disorder(n_workers=args.workers)
        print(f"mu fine disorder: {extra['n_records']} records, {extra['wall_time_s']:.1f}s", flush=True)


if __name__ == '__main__':
    main()
