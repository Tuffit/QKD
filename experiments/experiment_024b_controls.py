"""Fixed spin and mapped-qubit validation circuits for the 024B equivalence tests."""
import math
import numpy as np
from scipy.linalg import expm

from experiments.experiment_024_enclosure import Cut, S, T
from experiments.experiment_024_fock import strategies as archived_circuits
from experiments.experiment_024b_spin import (
    SEED, ATOL, X, Y, Z, I, HAD, N, local, tensor, check, chains, inputs, omega, ordering_sign)

TIMES = (.25, .5, 1., 1.5, 2., 2.5, 3.)
DEVICES = ((2, 1), (3, 1), (4, 1), (2, 2))


def haar(d, rng):
    q, r = np.linalg.qr(rng.normal(size=(d, d))+1j*rng.normal(size=(d, d)))
    return q*np.sign(r.diagonal().real)


def controlled(n, a, b, v):
    return local(n, {a: I-N})+local(n, {a: N, b: v})


def deterministic(gate):
    return lambda record: [gate]


def circuits(m, draws):
    """Two private qubits follow all terminal pairs. All schedules are chosen in advance."""
    n = 2*m+2
    rng = np.random.default_rng(SEED+10*m)
    one = lambda x: local(n, {0: x})
    rot = expm(-.53j*(X+2*Y-Z))
    cnot = controlled(n, 0, 1, X)
    memory = controlled(n, 0, n-1, X)
    swap = memory@controlled(n, n-1, 0, X)@memory
    for name, gate, fraction in (
        ("X", one(X), .25), ("Y", one(Y), .5), ("Z", one(Z), .75),
        ("Hadamard", one(HAD), .5), ("rotation", one(rot), .625),
        ("CNOT", cnot, .5), ("controlled_rotation", controlled(n, 1, 0, rot), .375),
        ("neutral_swap", swap, .75), ("coherent_copy", memory, .5),
        ("full_pair", tensor(haar(4, rng), np.eye(2**(n-2))), .5),
        ("initial_superposition", one(HAD), 0.),
        ("initial_fill", local(n, {j: X for j in range(2*m)}), 0.),
    ):
        yield name, [fraction], [deterministic(gate)]
    for name, adapt in (("repeated_X_basis", False), ("feedback", True)):
        def slot(record, adapt=adapt):
            p = [one((I+sign*X)/2) for sign in (1., -1.)]
            return [(controlled(n, n-1, 0, rot)@one(Y)@v
                     if adapt and (sum(record)+k) % 2 else memory@v) for k, v in enumerate(p)]
        yield name, [.125, .5, .875], [slot]*3
    for k in range(draws):
        points = ([.5], [.25, .75], [.125, .375, .625, .875])[k % 3]
        yield f"full_lab_{k:02}", points, [deterministic(haar(2**n, rng)) for _ in points]


def simulate(drifts, source, m, times, slots, initial=None, probe=False):
    """Full complex amplitudes indexed by device, two private qubits and hypothesis."""
    dim = len(next(iter(drifts.values())))
    lab = 4**(m+1)
    p = np.repeat([(-1)**x.bit_count() for x in range(4**m)], 4)
    states = np.zeros((dim, 4, 2), complex)
    for b, index in enumerate(source):
        states[index, :, b] = [1., 0., 0., 0.] if initial is None else initial
    blocks = {(): states}
    prev = noncomm = 0.
    for t, slot in zip(times, slots, strict=True):
        out = {}
        for key, v in blocks.items():
            y = (drifts[t-prev]@v.reshape(dim, -1)).reshape(-1, lab, 2)
            gates = slot(key)
            check(dict(completeness=np.linalg.norm(sum(g.conj().T@g for g in gates)-np.eye(lab))))
            for i, g in enumerate(gates):
                noncomm = max(noncomm, np.linalg.norm(g*(p[:, None]-p)))
                out[key+(i,)] = np.einsum("ij,ejk->eik", g, y)
        prev, blocks = t, out
    trace = np.zeros(2)
    d = extra = readout = 0.
    above = np.array([j.bit_count() > m for j in range(dim)])
    for v in blocks.values():
        x = drifts[1-prev]@v.reshape(dim, -1)
        extra += np.linalg.norm(x[above])**2/2
        a, b = x.reshape(-1, lab, 2).transpose(2, 0, 1)
        rho, tau = a.T@a.conj(), b.T@b.conj()
        trace += [rho.trace().real, tau.trace().real]
        delta = rho-tau
        d += np.abs(np.linalg.eigvalsh(delta)).sum()/2
        if probe:
            # Occupation readout on non-vacuum outcomes. Y readout on the neutral memory otherwise.
            readout += (sum(abs(delta.diagonal()[4:]))+
                        abs(np.trace(tensor(I, Y)@delta[:4, :4])))/2
    check(dict(normalization=max(abs(trace-1))))
    return dict(D_est=d, records=len(blocks), extra_device_mass_est=extra,
                normalization_error=max(abs(trace-1)), terminal_parity_commutator=noncomm,
                readout_est=readout)


def probe_formula(n, m, t, r, angle):
    x = omega(n)*t
    a, b, c = math.sin(x)**(n-1), math.sin(r*x)**(n-1), math.cos((1-r)*x)**(n-1)
    z = np.exp(1j*angle)
    u = a+b*c*(z-1)
    q = abs(u)**2
    overlap = 1-b*b+b*b*z*z-u*u
    return q, overlap, 1-(1-q)**m+abs((overlap**m).imag)


def check_probe(n, m, t, ratio, drifts, reverse):
    """Fixed archived phase control, now in the unrotated neutral-qubit basis."""
    signs = [-1 if reverse and j == 1 else 1 for j in range(m)]
    lab_n = 2*m+2
    term = sum(s*local(lab_n, {2*j+i: N, lab_n-1: Z})*(-1)**i
               for j, s in enumerate(signs) for i in (0, 1))
    pulse = np.diag(np.exp(1j*math.pi/4*term.diagonal()))
    x = simulate(drifts, inputs(n, m, reverse), m, [ratio], [deterministic(pulse)],
                 initial=np.array([1., 1., 0., 0.])/math.sqrt(2), probe=True)
    q, overlap, d = probe_formula(n, m, t, ratio, math.pi/4)
    err = max(abs(x["D_est"]-d), abs(x["readout_est"]-d))
    check(dict(probe=err))
    return dict(L=n, M=m, t=t, ratio=ratio, orientation="opposite" if reverse else "aligned",
                q_est=q, R_real_est=overlap.real, R_imag_est=overlap.imag,
                formula_est=d, trace_distance_est=x["D_est"], measured_est=x["readout_est"], residual=err)


def path_check(n, m):
    h, v, paths = chains(n, m)
    q, w, _ = chains(n, m, "Q")
    sign = ordering_sign(paths)
    diff = np.linalg.norm(q+w-sign[:, None]*(h+v)*sign)
    check(dict(reordering=diff))
    return dict(L=n, M=m, dimension=len(h), raw_H_difference=np.linalg.norm(h+v-q-w),
                graded_reordering_residual=diff)


def evaluate(data, archived, draws=12):
    """Replay the archived matrices and a separate unrestricted control ensemble."""
    archive = {(int(x['L']), int(x['M']), float(x['t']), x['strategy']): float(x['D_est'])
               for x in archived}
    for n, m in DEVICES:
        data["ordering"].append(path_check(n, m))
        h, v, paths = chains(n, m)
        sign = ordering_sign(paths)
        plans = list(circuits(m, draws))
        rng = np.random.default_rng(24017+100*n+m)
        matched = [(name, [j/(len(slots)+1) for j in range(1, 1+len(slots))], slots)
                   for name, slots in archived_circuits(m, rng, 24)]
        ratios = (.5, 63/64)
        durations = {x for r in ratios for x in (r, 1-r)}
        for _, ts, _ in plans+matched:
            durations.update(b-a for a, b in zip([0]+ts, ts+[1]))
        energy, basis = np.linalg.eigh(h+v)
        cut = Cut(n, 3)
        for t in TIMES:
            ds = {r: (basis*np.exp(-1j*r*t*energy))@basis.T for r in durations}
            dq = {r: sign[:, None]*a*sign for r, a in ds.items()}
            e = cut.energy(int(t*T))[1]
            bound = min(1., 4*m*(e/S)**2)
            rows = []
            for family, seq in (("matched", matched), ("ordinary", plans)):
                for name, ts, slots in seq:
                    s, q = [simulate(d, inputs(n, m), m, ts, slots) for d in (ds, dq)]
                    old = archive[n, m, t, name] if family == "matched" else None
                    if old is not None:
                        check(dict(replay=abs(q["D_est"]-old)))
                    row = dict(L=n, M=m, t=t, family=family, circuit=name, slots=len(ts),
                               fractions=" ".join(map(str, ts)), branches=s["records"],
                               lab_dim=4**(m+1), E_hi_units=e, upper_plot=bound,
                               S_est=s["D_est"], Q_est=q["D_est"], F_archive_est=old,
                               extra_S_est=s["extra_device_mass_est"],
                               terminal_parity_commutator=s["terminal_parity_commutator"],
                               normalization=max(s["normalization_error"], q["normalization_error"]))
                    rows.append(row)
                    if max(s["D_est"], q["D_est"]) > bound+ATOL:
                        data["violations"].append(row)
            data["controls"].extend(rows)
            for ratio in ratios:
                for reverse in ([False, True] if m == 2 else [False]):
                    data["memory"].append(check_probe(n, m, t, ratio, ds, reverse))
            def best(key, family=None):
                return max((x for x in rows if family is None or x["family"] == family),
                           key=lambda x: x[key])
            f = best("F_archive_est", "matched")
            s, a = best("S_est"), best("S_est", "ordinary")
            passive = 1-(1-math.sin(omega(n)*t)**(2*n-2))**m
            check(dict(passive=abs(next(x for x in rows if x["circuit"] == "passive")["S_est"]-passive)))
            data["comparison"].append(dict(L=n, M=m, t=t, passive_est=passive, upper_plot=bound,
                 S_best_est=s["S_est"], S_name=s["circuit"], ordinary_best_est=a["S_est"],
                 ordinary_name=a["circuit"], F_best_est=f["F_archive_est"], F_name=f["circuit"],
                 Q_best_est=best("Q_est")["Q_est"], S_minus_F_est=s["S_est"]-f["F_archive_est"]))
