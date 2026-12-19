"""Reproduce Experiment 024 without calling any historical experiment writer."""
import argparse
from collections import defaultdict
import csv
from fractions import Fraction
import hashlib
from importlib.metadata import version
import json
import math
import os
from pathlib import Path
import platform
import subprocess

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq

from experiments.experiment_024_enclosure import (
    Cut, S, T, ORDER, METHODS, bracket, coverage, compare, PI_HI)
from experiments.experiment_024_fock import SEED, TOL, attacks, check_parity
from experiments.experiment_024_comb import solve, SOLVER_TOL
from experiments.experiment_024_witness import phase_witness

ROOT = Path(__file__).resolve().parents[1]
PREFIX = "experiment_024_"
LENGTHS = (4, 8, 16, 32, 64, 128, 256)
BUDGETS = (1, 10, 100, 771, 1548, 10000, 100000)
TARGETS = (Fraction(1, 50), Fraction(1, 1000), Fraction(1, 1000000))
RATIOS = 1-2.**(-np.arange(1, 10))
ANGLES = np.arange(1, 9)*math.pi/16
ARCHIVE = "410ce9138c91714b1c352030c59f63443eae4751"


def references(length, m, eps):
    d = length-1
    p = -math.expm1(math.log1p(-eps)/m)
    return dict(general=length/4*(eps/m)**(1/d), factorial=length*(eps/(2*m))**(1/d),
                passive=length*math.asin(p**(0.5/d)), release=math.pi*length/2)


def baseline():
    with (ROOT/"results/experiment_023b_certificates.csv").open() as f:
        old = {r['config']: r for r in csv.DictReader(f)}
    rows = []
    for label, blocks in (("A", 0), ("B", 64)):
        n = 8*blocks+5 if blocks else 257
        diameter = 8*blocks+4 if blocks else 257
        m = (8-5)*diameter
        times = references(64, m, .02)
        err = max(abs(t-float(old[label]["quadratic" if k == "factorial" else k]))
                  for k, t in times.items())
        if err > 1e-10 or m != int(old[label]["M"]):
            raise ArithmeticError("023B regression")
        rows.append(dict(config=label, L=64, K=8, a=5, retained=3, payload=257,
                         n=n, diameter=diameter, M=m, omega=1/64, hbar=1, g_max=1,
                         epsilon=.02, max_abs_error=err,
                         **{k+"_est": v for k, v in times.items()}))
    return rows


def shared_phase(length, m, t, ratio, angle):
    """Equatorial qubit shared by every differing chain, plus all final rails."""
    x = np.asarray(t)/length
    a = np.sin(x)**(length-1)
    b = np.sin(x*ratio)**(length-1)
    c = np.cos(x*(1-ratio))**(length-1)
    z = np.expm1(1j*angle)
    q = abs(a+b*c*z)**2
    change = -a*a+2*b*(b-a*c)*z+b*b*(1-c*c)*z*z
    # No subtraction of nearly equal probabilities in the conclusive term.
    return -np.expm1(m*np.log1p(-q))+abs(np.exp(m*np.log1p(change)).imag)


def search(length, m, eps, passive):
    # Scan for the first sampled crossing. Refine each contender in that cell.
    grid = np.linspace(0, passive, 513)
    values = shared_phase(length, m, grid[:, None, None], RATIOS[:, None], ANGLES)
    hits = np.flatnonzero(values.max(axis=(1, 2)) >= eps)
    winner = (passive, 0., 0.)
    if len(hits):
        k = hits[0]
        for i, j in np.argwhere(values[k] >= eps):
            r, a = RATIOS[i], ANGLES[j]
            root = brentq(lambda t: shared_phase(length, m, t, r, a)-eps,
                          grid[k-1], grid[k], xtol=1e-12)
            winner = min(winner, (root, r, a))
    return winner


def diagnostics(cut, m, eps, roots):
    n = cut.length
    i = np.arange(1, n-1)
    w, v = eigh_tridiagonal(np.zeros(n-1), np.sqrt(i*(n-i))/n)
    def value(t):
        return math.sqrt(n-1)/n*quad(lambda s: abs((v[0]*v[-1])@np.exp(-1j*s*w)),
                                    0, t, epsabs=1e-13, epsrel=1e-12)[0]
    for method, target in (("integral", eps/(2*m)), ("parity", math.asinh(math.sqrt(eps/(2*m)))/2),
                           ("source", math.sqrt(eps/m)/2)):
        time = brentq(lambda t: value(t)-target, 0., n*math.pi/2, xtol=1e-12)
        yield dict(L=n, M=m, method=method, scipy_time_est=time,
                   scipy_pct_est=200*time/(n*math.pi), diff_from_low_est=time-roots[method]/T)


def sweep(data):
    for length in LENGTHS:
        print("Validating L =", length, flush=True)
        cut = Cut(length, math.ceil(PI_HI*length/2))
        for step, (x, r) in enumerate(cut.states):
            a, b = cut.energy(step*T)
            data["propagation"].append(dict(L=length, time=step, phase_power=length-2,
                                            center_units=x, radius_units=r, abs_f_plot=abs(x)/S))
            data["integrals"].append(dict(L=length, time=step, E_lo_units=a, E_hi_units=b,
                                          width_units=b-a, preceding_splits=cut.splits[step-1] if step else 0,
                                          E_plot=(a+b)/(2*S)))
        for m in BUDGETS:
            for eps in TARGETS:
                keys = dict(L=length, M=m, epsilon=float(eps))
                scale = dict(keys)
                times = {}
                for method in METHODS:
                    lo, hi = bracket(method, cut, m, eps)
                    if (compare(method, cut, m, eps, lo), compare(method, cut, m, eps, hi)) != (-1, 1):
                        raise ArithmeticError("Invalid bracket")
                    times[method] = lo
                    pl, ph = coverage(length, lo, hi)
                    row = dict(**keys, method=method, lo_ticks=lo, hi_ticks=hi,
                               lo_time=lo/T, hi_time=hi/T, lo_pct=pl, hi_pct=ph,
                               E_hi_at_lo_units=cut.energy(lo)[1],
                               E_lo_at_hi_units=cut.energy(hi)[0])
                    data["thresholds"].append(row)
                    scale[method+"_lo_pct"] = pl
                    if length == 64 and m in (771, 1548) and eps == TARGETS[0]:
                        data["integrated"].append(dict(config="A" if m == 771 else "B", **row))
                passive = references(length, m, float(eps))["passive"]
                t, r, angle = search(length, m, float(eps), passive)
                if t < times["source"]/T-1e-9:
                    raise ArithmeticError("Attack conflicts with certificate")
                scale.update(best_tested_time_est=t, best_tested_pct_est=200*t/(math.pi*length),
                             pulse_fraction_est=r, angle_rad_est=angle,
                             passive_minus_attack_est=passive-t)
                data["scaling"].append(scale)
                witness_time = math.ceil((t+1e-8)*T)
                phase = round(angle*16/math.pi)
                low, high = phase_witness(length, m, witness_time, Fraction(float(r)), phase)
                if low*eps.denominator <= S*eps.numerator or witness_time >= times["passive"]:
                    raise ArithmeticError("No validated advantage over passive readout")
                data["witnesses"].append(dict(**keys, pulse_ratio=float(r), phase_pi_over_16=phase,
                    deadline_ticks=witness_time, D_lo_units=low, D_hi_units=high,
                    upper_pct=coverage(length, witness_time, witness_time)[1]))
                data["multichain"].append(dict(**keys, source_lo_ticks=times["source"],
                    E_hi_units=cut.energy(times["source"])[1], hybrid_multiplier=4*m,
                    guaranteed_gain_ticks=times["source"]-times["factorial"]-2,
                    active_attack_D_at_source_est=shared_phase(length, m, times["source"]/T, r, angle),
                    attack_D_at_passive_est=shared_phase(length, m, passive, r, angle)))
                if length == 64 and m in (771, 1548) and eps == TARGETS[0]:
                    data["diagnostics"].extend(diagnostics(cut, m, float(eps), times))


def sha(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def run(output):
    output.mkdir(exist_ok=True, parents=True)
    data = defaultdict(list)
    data["baseline"] = baseline()
    data["parity"] = [check_parity(n) for n in (2, 3, 4)]
    sweep(data)
    data["controls"] = attacks()
    for row in data["controls"]:
        if row["strategy"] == "shared_phase" and row["L"] in (2, 4):
            expected = shared_phase(row["L"], row["M"], row["t"], .5, math.pi/4)
            if abs(row["D_est"]-expected) > TOL:
                raise ArithmeticError("Memory probe disagrees with full Fock state")
    for n, m in ((2, 1), (3, 1), (4, 1), (2, 2)):
        for t in sorted(set(r["t"] for r in data["controls"])):
            rows = [r for r in data["controls"] if (r["L"], r["M"], r["t"]) == (n, m, t)]
            data["attacks"].append(max(rows, key=lambda r: r["D_est"]))
    witnesses = []
    for t in (.5, 1., 2.):
        row, witness = solve(t, data["controls"])
        data["strategy"].append(row)
        witnesses.append(witness)
    (output/(PREFIX+"duals.json")).write_text(json.dumps(witnesses)+"\n", encoding="utf8")
    for name, rows in data.items():
        with (output/(PREFIX+name+".csv")).open("w", encoding="utf8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    from experiments.experiment_024_figures import render
    files = render(data, output)
    sources = sorted((ROOT/"experiments").glob("*experiment_024_*.py"))
    sources.append(ROOT/"results/experiment_023b_certificates.csv")
    cpu, memory = platform.processor(), "unknown"
    if Path("/proc/cpuinfo").exists():
        cpu = next((x.split(":")[-1].strip() for x in Path("/proc/cpuinfo").read_text().splitlines()
                    if "model name" in x), cpu)
        memory = Path("/proc/meminfo").read_text().splitlines()[0]
    meta = dict(archive_revision=ARCHIVE, head_at_run=subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        source_sha256_lf={str(p.relative_to(ROOT)): sha(p) for p in sources},
        artifacts_sha256_lf={p.name: sha(p) for p in sorted(output.glob(PREFIX+"*.csv"))+
                             [output/(PREFIX+"duals.json")]},
        platform=platform.platform(), cpu=cpu, memory=memory, logical_cpus=os.cpu_count(),
        blas_threads=os.environ.get("OPENBLAS_NUM_THREADS"), python=platform.python_version(),
        dependencies={k: version(k) for k in ["numpy", "scipy", "matplotlib", "cvxpy", "scs"]},
        baseline_abs_tol=1e-10, fock_tol=TOL, scs_tol=SOLVER_TOL, scs_max_iters=40000,
        sdp_residual_gate=2e-6, quad_abs=1e-13, quad_rel=1e-12, brent_xtol=1e-12,
        time_denominator=T, amplitude_and_E_denominator=S, taylor_order=ORDER,
        step=1, seed_base=SEED, controls_seed="base+100*L+M", parity_seed="base+L",
        random_controls_per_group=24, attack_grid_points=513, ratios=RATIOS.tolist(),
        angles=ANGLES.tolist(), rows={k: len(v) for k, v in data.items()}, figures=files)
    (output/(PREFIX+"metadata.json")).write_text(json.dumps(meta, indent=2, allow_nan=False)+"\n",
                                                 encoding="utf8")
    print(meta["rows"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT/"results")
    run(parser.parse_args().output_dir)
