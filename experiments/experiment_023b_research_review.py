"""Experiment 023B. Reproduce the review in a separate output namespace."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
from time import perf_counter

import numpy as np
import scipy
import matplotlib
from experiments.experiment_023b_physics import physics, budgets
from experiments.experiment_023b_channels import channels, corrections
from experiments.experiment_023b_clock import clock_trials
from experiments.experiment_023b_ensemble import replay

ROOT = Path(__file__).resolve().parents[1]
REVISION = 'cdbf4803f27d02fb3ec74b540cd0a68c9b3d90df'
PREFIX = 'experiment_023b_'
TOL = 5.e-10
INPUTS = set()


def read(name):
    path = ROOT/'results'/f'experiment_{name}.csv'
    INPUTS.add(path)
    with path.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))


def sha(path):
    return hashlib.sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest()


def source_inventory(data):
    for prefix in ('015b','017','018','019','020','021','022','023'):
        for folder in ('experiments','results'):
            for path in sorted((ROOT/folder).glob(f'experiment_{prefix}_*')):
                if path.suffix not in ('.py','.md','.json','.csv'):
                    continue
                if path.suffix=='.json':
                    json.loads(path.read_text(encoding='utf-8'))
                data['inventory'].append(dict(path=path.relative_to(ROOT).as_posix(),
                    sha256_lf=sha(path),bytes_on_disk=path.stat().st_size,
                    scope='corrected live scheduler' if path.name=='experiment_022_protocol.py'
                    else 'numerical input' if path in INPUTS else 'historical source or supporting artifact'))


def write(output,key,rows):
    fields = dict.fromkeys(k for row in rows for k in row)
    with (output/f'{PREFIX}{key}.csv').open('w',encoding='utf-8',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=fields,lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def run(output):
    start = perf_counter()
    output.mkdir(parents=True,exist_ok=True)
    data = defaultdict(list)
    tests = defaultdict(float)
    def check(label,value):
        if not np.isfinite(value) or value<0:
            raise ValueError(label)
        tests[label] = max(tests[label],float(value))
    dims = channels(data,check,read)
    physics(data,check,read,dims)
    budgets(data,check,read,dims)
    clock_trials(data,check)
    corrections(data,check,read)
    for key,rows in data.items():
        write(output,key,rows)
    print('Physical, clock, coding and correction checks',dict(tests),flush=True)
    results,diagnostics = replay()
    data.update(results)
    for key,value in diagnostics.items():
        check('015b_'+key,value)
    check('015b_replay',max(x['max_replay_delta'] for x in results['ensemble']))
    source_inventory(data)
    for key in (*results,'inventory'):
        write(output,key,data[key])
    from experiments.experiment_023b_figures import render
    files = render(data,output)
    limits = {'decimal_repeat':1e-30,'023_dense':1e-12,'full_link':1e-12,'precision':1e-12}
    meta = dict(baseline_revision=REVISION,revision_at_execution=subprocess.check_output(
        ['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        changes='023B sources and minimal live scheduler correction in experiment_022_protocol.py',
        platform=platform.platform(),python=platform.python_version(),numpy=np.__version__,
        matplotlib=matplotlib.__version__,scipy=scipy.__version__,
        blas_threads=os.getenv('OPENBLAS_NUM_THREADS'),
        precision='binary64 / complex128, Decimal 90 digits for clocks, 35 and 55 for propagation, 60 for channels, 85 for risk, exact integer binomials and rational deadlines',
        tolerance=TOL,tolerance_exceptions=limits,maximum_residuals=dict(tests),
        failures=[k for k,v in tests.items() if v>limits.get(k,TOL)],
        paired_seeds=sorted({x['seed'] for x in results['exception_pairs']}),
        reference_seed=7,channel_seeds='SeedSequence([2001..2024, 20020])',clock_fixture_seed=23002,
        credentials='Opaque system-random capability values have no effect on numerical outputs',
        ensemble='Replay of archived physical construction and fitting. Independent scan of windows, spectral spacings and return curves. No new optimization.',
        rows={k:len(v) for k,v in data.items()},figures=files,
        source_sha256_lf={p.name:sha(p) for p in sorted((ROOT/'experiments').glob('*experiment_023b*.py'))},
        scheduler_sha256_lf=sha(ROOT/'experiments/experiment_022_protocol.py'),
        seconds=perf_counter()-start)
    (output/f'{PREFIX}metadata.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('Elapsed',meta['seconds'],'failures',meta['failures'])
    if meta['failures']:
        raise ArithmeticError('Review 023B residuals')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results')
    run(parser.parse_args().output_dir)
