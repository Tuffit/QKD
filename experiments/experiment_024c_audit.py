"""024C. Independent audit entry point. Historical code is data, never imported."""
import argparse
import ast
import csv
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import subprocess
import warnings

from experiments.experiment_024c_bounds import DEGREE, CLOCK, certify
from experiments.experiment_024c_checks import (SEED, LAYOUTS, TOL, lemma_samples,
    operator_checks, joint_trial, negative_controls, pulse_limit)
from experiments.experiment_024c_cones import SOLVE_TOL, TRIG, GRID, audit

ROOT = Path(__file__).resolve().parents[1]
PREFIX = "experiment_024c_"
PIN = "0f13eca0e8faeb30e8ad3191b58c70818e8b08f3"


def hashed(p):
    return hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def read(suffix):
    p = ROOT/"results"/("experiment_024_"+suffix)
    with p.open(encoding="utf8", newline="") as f:
        return json.load(f) if p.suffix == ".json" else list(csv.DictReader(f))


def inventory():
    declared = {}
    for tag in ("024", "024b"):
        p = ROOT/"results"/f"experiment_{tag}_metadata.json"
        metadata = json.loads(p.read_text(encoding="utf8"))
        for key in ("sources_lf_sha256", "source_sha256_lf", "table_lf_sha256", "artifacts_sha256_lf"):
            for name, value in metadata.get(key, {}).items():
                path = (ROOT if "/" in name else ROOT/"results")/name
                if path in declared and declared[path] != value:
                    raise ArithmeticError("Inconsistent digest records")
                declared[path] = value
    for tag in ("024", "024b"):
        for folder in ("experiments", "results"):
            for p in sorted((ROOT/folder).glob(f"*experiment_{tag}_*")):
                if not p.is_file() or p.suffix not in (".py", ".md", ".csv", ".json"):
                    continue
                text = p.read_text(encoding="utf8")
                if p.suffix == ".py":
                    ast.parse(text)
                elif p.suffix == ".json":
                    json.loads(text)
                elif p.suffix == ".csv":
                    with p.open(encoding="utf8", newline="") as f:
                        records = csv.reader(f)
                        n = len(next(records))
                        if any(len(row) != n for row in records):
                            raise ValueError(p)
                digest = hashed(p)
                if p in declared and digest != declared[p]:
                    raise ArithmeticError(f"Archive digest mismatch: {p.name}")
                yield dict(path=p.relative_to(ROOT).as_posix(), lines=len(text.splitlines()),
                           sha256_lf=digest, prior_hash_checked=p in declared)


def save(folder, key, rows):
    dest = folder/(PREFIX+key+".csv")
    with dest.open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    return hashed(dest)


def run(folder):
    folder.mkdir(exist_ok=True, parents=True)
    data = dict(inputs=list(inventory()), lemma=list(lemma_samples()), negative=list(negative_controls()),
                continuity=list(pulse_limit()))
    data["operators"] = [operator_checks(n, model, t) for n in (2, 3, 4)
                         for model in ("S", "Q") for t in (.0625, .625, 1.75)]
    data["circuits"] = [joint_trial(layout, j) for layout in LAYOUTS for j in range(8)]
    data["thresholds"] = certify(read("integrated.csv"))
    print("Reference calculations complete", flush=True)
    with warnings.catch_warnings(record=True) as notes:
        warnings.simplefilter("always")
        data["sdp"] = audit(read("duals.json"), read("strategy.csv"))
    tables = {key: save(folder, key, rows) for key, rows in data.items()}
    errors = {key: float(max(r["max_excess"] for r in data[key]))
              for key in ("lemma", "operators", "circuits", "continuity")}
    if any(x > TOL for x in errors.values()):
        raise ArithmeticError(errors)
    if list(inventory()) != data["inputs"]:
        raise ArithmeticError("Archive changed during run")
    source = sorted((ROOT/"experiments").glob("*experiment_024c_*.py"))
    cpu = platform.processor()
    if Path("/proc/cpuinfo").exists():
        cpu = next((s.partition(":")[2].strip() for s in Path("/proc/cpuinfo").read_text().splitlines()
                    if "model name" in s), cpu)
    meta = dict(archive=PIN, head=subprocess.check_output(["git", "rev-parse", "HEAD"],
        cwd=ROOT, text=True).strip(), python=platform.python_version(), platform=platform.platform(),
        cpu=cpu, dependencies={name: version(name) for name in ("numpy", "scipy", "cvxpy", "clarabel")},
        threads={s: os.environ.get(s) for s in ("OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS")},
        independence="No imports from 024 or 024B. Pinned sources are read as data.",
        seed=SEED, circuit_seed="base + trial + 100*sum(lengths) + 10*copies",
        continuity_seed=SEED+91, arithmetic=dict(global_degree=DEGREE, clock=CLOCK,
        sdp_denominator=GRID, trig_denominator=TRIG), diagnostics_tolerance=TOL,
        solver_requested_tolerance=SOLVE_TOL, warnings=sorted(set(str(x.message) for x in notes)),
        coverage=dict(guaranteed="exact rational", passive="exact rational",
                      early_opening_attack="outside audit scope", unrestricted_optimum="unresolved"),
        source_lf_sha256={p.name: hashed(p) for p in source}, table_lf_sha256=tables,
        rows={k:len(r) for k, r in data.items()}, max_excess=errors)
    (folder/(PREFIX+"metadata.json")).write_text(json.dumps(meta, allow_nan=False, indent=2)+"\n",
                                                encoding="utf8")
    print(meta["rows"], errors, meta["warnings"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT/"results")
    run(parser.parse_args().output_dir)
