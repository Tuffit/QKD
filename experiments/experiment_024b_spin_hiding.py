"""Run Experiment 024B. Read the pinned 024 archive without calling a historical writer."""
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
from scipy.linalg import expm
from experiments.experiment_024_enclosure import Cut, S, T, bracket, compare, coverage, coupling
from experiments.experiment_024_witness import phase_witness
from experiments.experiment_024b_spin import (
    ATOL, ODE_ATOL, ODE_RTOL, SEED, Z, X, chains, check, compression, couplings,
    decomposition, hopping, inputs, local, normalization, reverse_lower)
from experiments.experiment_024b_controls import DEVICES, evaluate
from experiments.experiment_024b_equivalence import dual_replay, equivalence

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = "6a624cd51469cd7708aecfbd7877ec2e6a6f85c9"
PREFIX = "experiment_024b_"
OLD = ROOT/"results"
INPUTS = set()


def digest(p):
    return hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def archive(name):
    path = OLD/("experiment_024_"+name)
    INPUTS.add(path)
    with path.open(encoding="utf8", newline="") as f:
        return json.load(f) if path.suffix == ".json" else list(csv.DictReader(f))


def certification():
    refs = archive("thresholds.csv")
    witnesses = archive("witnesses.csv")
    cuts = {}
    rows = []
    for n, m, eps in ((4, 1, "0.02"), (8, 10, "0.001"), (16, 100, "1e-06"),
                      (64, 771, "0.02"), (64, 1548, "0.02")):
        if n not in cuts:
            cuts[n] = Cut(n, math.ceil(1.58*n))
        cut = cuts[n]
        # Compare the independently constructed spin edges with directed archive units.
        for i, value in enumerate(couplings(n), 1):
            a = coupling(n, i)
            square = Fraction(i*(n-i), n*n)
            if not a*a <= square*S*S < (a+1)**2 or abs(value-a/S) > 3e-16:
                raise ArithmeticError("Different one-body hopping")
        def select(table):
            return next(r for r in table if int(r["L"]) == n and int(r["M"]) == m
                        and Fraction(r["epsilon"]) == Fraction(eps) and r.get("method", "source") == "source")
        ref, w = select(refs), select(witnesses)
        target = Fraction(eps)
        lo, hi = bracket("source", cut, m, target)
        pl, ph = coverage(n, lo, hi)
        if (lo != int(ref["lo_ticks"]) or hi != int(ref["hi_ticks"]) or pl != ref["lo_pct"]
                or ph != ref["hi_pct"] or compare("source", cut, m, target, lo) != -1
                or compare("source", cut, m, target, hi) != 1
                or cut.energy(lo)[1] != int(ref["E_hi_at_lo_units"])
                or cut.energy(hi)[0] != int(ref["E_lo_at_hi_units"])):
            raise ArithmeticError("Threshold mismatch")
        t, ratio, k = int(w["deadline_ticks"]), Fraction(w["pulse_ratio"]), int(w["phase_pi_over_16"])
        a, b = phase_witness(n, m, t, ratio, k)
        if (a != int(w["D_lo_units"]) or b != int(w["D_hi_units"]) or a <= target*S
                or coverage(n, t, t)[1] != w["upper_pct"]):
            raise ArithmeticError("Witness mismatch")
        rows.append(dict(config={771: "A", 1548: "B"}.get(m, "regression"), L=n, M=m,
                         epsilon=eps, root_lo_ticks=lo, root_hi_ticks=hi, E_hi_at_lo_units=cut.energy(lo)[1],
                         E_lo_at_hi_units=cut.energy(hi)[0], F_guarantee_pct=ref["lo_pct"],
                         S_guarantee_pct=pl, root_hi_pct=ph, archived_ratio=str(ratio),
                         angle_pi_over_16=k, witness_ticks=t, witness_lo_units=a, witness_hi_units=b,
                         F_limit_pct=w["upper_pct"], S_limit_pct=coverage(n, t, t)[1]))
    return rows


def outside_model():
    """Stress tests of assumptions. All distances in this table are numerical diagnostics."""
    rows = []
    t = .125
    for kind, n in (("occupation_superposition", 2), ("source_interior", 3),
                    ("global_parity_source_receiver", 2), ("source_reference", 2),
                    ("interrail_exchange", 3), ("nonquadratic_ZZ", 3), ("interior_access", 3)):
        cut, bridge, _ = chains(n)
        eye = np.eye(len(cut))
        a, b = inputs(n)
        x, y = eye[:, a], eye[:, b]
        extra = np.zeros_like(cut)
        width = 4
        closure = 0.
        if kind == "occupation_superposition":
            x, y = (x+eye[:, 0])/math.sqrt(2), (x-eye[:, 0])/math.sqrt(2)
        elif kind in ("source_interior", "global_parity_source_receiver"):
            other = eye[:, 2**(2*n-3)]
            x, y = (x+1j*other)/math.sqrt(2), (x-1j*other)/math.sqrt(2)
        elif kind == "source_reference":
            extra = 4*local(4, {0: (np.eye(2)-Z)/2, 2: X})
        elif kind in ("interrail_exchange", "nonquadratic_ZZ"):
            extra = hopping(6, 2, 3) if kind == "interrail_exchange" else local(6, {0: Z, 2: Z})
            basis = [reverse_lower(3, j, r) for j in (0, 1) for r in (0, 1)]
            h = extra@basis[2]-basis[2]@extra
            closure = np.linalg.norm(h-sum(v*np.vdot(v, h)/np.vdot(v, v) for v in basis))
        elif kind == "interior_access":
            width = 16
        u = expm(-1j*t*(cut+bridge+extra))
        def reduced(z):
            state = (u@z).reshape(-1, width)
            return state.T@state.conj()
        dist = abs(np.linalg.eigvalsh(reduced(x)-reduced(y))).sum()/2
        comparison = min(1., 4*(Cut(n, 1).energy(int(t*T))[1]/S)**2)
        rows.append(dict(case=kind, L=n, t=t, outside_assumptions=True, observed_est=dist,
                         original_cap_plot=comparison, commutator_outside_span=closure,
                         classification="violation_of_extension" if dist > comparison+ATOL else "proof_gap_only"))
    return rows


def save(folder, key, rows):
    with (folder/(PREFIX+key+".csv")).open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def run(folder):
    folder.mkdir(exist_ok=True, parents=True)
    data = defaultdict(list)
    data["normalization"] = [normalization(n) for n in (2, 3, 4, 8, 16, 32, 64)]
    for n in (2, 3, 4):
        for t in (.25, .875, 1.75):
            row, columns = decomposition(n, t)
            data["decomposition"].append(row)
            data["columns"].extend(columns)
        for t in (.5, 1.25):
            data["compression"].extend(compression(n, t))
    print("Spin identities and return blocks checked", flush=True)
    data["equivalence"] = [equivalence(n, m) for n, m in DEVICES]
    data["duals"] = [dual_replay(x) for x in archive("duals.json")]
    data["integrated"] = certification()
    data["scope"] = outside_model()
    evaluate(data, archive("controls.csv"))
    if data.get("violations"):
        save(folder, "violations", data["violations"])
        raise ArithmeticError("Unexpected excess retained for investigation")
    for key, rows in data.items():
        save(folder, key, rows)
    print({k: len(v) for k, v in data.items()}, flush=True)
    from experiments.experiment_024b_figures import render
    plots = render(data, folder)
    sources = list((ROOT/"experiments").glob("*experiment_024b_*.py"))
    sources += [ROOT/"experiments"/f"experiment_024_{k}.py" for k in ("enclosure", "witness", "fock", "comb")]
    cpu = platform.processor()
    if Path("/proc/cpuinfo").exists():
        cpu = next((s.split(":")[-1].strip() for s in Path("/proc/cpuinfo").read_text().splitlines()
                    if "model name" in s), cpu)
    meta = dict(archive_revision=ARCHIVE, revision_at_run=subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        sources_lf_sha256={p.relative_to(ROOT).as_posix(): digest(p) for p in sorted(sources+list(INPUTS))},
        table_lf_sha256={p.name: digest(p) for p in sorted(folder.glob(PREFIX+"*.csv"))},
        cpu=cpu, platform=platform.platform(), python=platform.python_version(),
        openblas_threads=os.environ.get("OPENBLAS_NUM_THREADS"),
        dependencies={p: version(p) for p in ("numpy", "scipy", "matplotlib", "cvxpy")},
        base_seed=SEED, unrestricted="base + 10*M", matched="24017 + 100*L + M",
        equivalence="base + L + 500*M", absolute_tolerance=ATOL, ode_method="DOP853",
        ode_rtol=ODE_RTOL, ode_atol=ODE_ATOL, hbar=1, g_max=1, time_denominator=T,
        amplitude_and_distance_denominator=S, control_violations=0,
        rows={k: len(v) for k, v in data.items()}, figures=plots)
    (folder/(PREFIX+"metadata.json")).write_text(json.dumps(meta, indent=2, allow_nan=False)+"\n",
                                               encoding="utf8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OLD)
    run(parser.parse_args().output_dir)
