"""Full occupation-basis checks. Every boundary record is included in the output."""
import math
import numpy as np
from scipy.linalg import expm
from experiments.experiment_024_enclosure import Cut, S, T

SEED = 24017
TOL = 2e-10


def destroy(n, i):
    # Count occupied modes to the left. Mode zero is the most significant bit.
    mask = 1 << (n-1-i)
    out = np.zeros((2**n, 2**n))
    for j in range(2**n):
        if j & mask:
            out[j-mask, j] = (-1)**((j//(2*mask)).bit_count())
    return out


def parity(n):
    return np.array([(-1)**k.bit_count() for k in range(2**n)])


def link(a, b):
    x = a.T @ b
    return x+x.T


def device(length, copies=1):
    n = 2*copies*length
    ops = [destroy(n, i) for i in range(n)]
    omega = 0.5/math.sqrt(length**2//4)
    cut = np.zeros_like(ops[0])
    bridges = []
    for k in range(copies):
        sites = [2*(k*(length-1)+j) for j in range(length-1)] + [n-2*copies+2*k]
        for j, (a, b) in enumerate(zip(sites, sites[1:]), 1):
            v = omega*math.sqrt(j*(length-j))*sum(link(ops[a+r], ops[b+r]) for r in (0, 1))
            if j == length-1:
                bridges.append(v)
            else:
                cut += v
    inputs = [sum(1 << (n-1-2*k*(length-1)-bit) for k in range(copies)) for bit in (0, 1)]
    return ops, cut, sum(bridges), inputs, omega


def random_even(n, rng):
    p = parity(n)
    u = np.zeros((2**n, 2**n), complex)
    for s in (-1, 1):
        ix = np.where(p == s)[0]
        a = rng.normal(size=(len(ix), len(ix), 2))
        q, r = np.linalg.qr(a[:, :, 0]+1j*a[:, :, 1])
        u[np.ix_(ix, ix)] = q*np.sign(r.diagonal().real)
    return u


def check_parity(length, t=1.25):
    ops, cut, bridge, inputs, omega = device(length)
    ident = np.eye(len(cut))
    car = 0.
    for i, a in enumerate(ops):
        for j, b in enumerate(ops):
            car = max(car, abs(a@b+b@a).max(), abs(a@b.T+b.T@a-(i == j)*ident).max())
    p = np.repeat(parity(2), len(cut)//4)
    j = omega*math.sqrt(length-1)
    e = np.array([omega*math.sqrt(i*(length-i)) for i in range(1, length-1)])
    single = expm(-1j*t*(np.diag(e, 1)+np.diag(e, -1)))
    row = single[-1]
    w = np.zeros_like(bridge, dtype=complex)
    ref = np.zeros_like(w)
    # Reconstruct both pieces separately from the CAR rather than by subtraction.
    for k, z in enumerate(row):
        for r in (0, 1):
            c = z*j*ops[-2+r].T@ops[2*k+r]
            if k == 0:
                w += c+c.conj().T
            else:
                ref += c+c.conj().T
    u = expm(-1j*t*cut)
    outside = ref[:len(cut)//4, :len(cut)//4]
    drift = expm(-0.5j*t*(cut+bridge))
    pulse = np.kron(np.eye(len(cut)//4), random_even(2, np.random.default_rng(SEED+length)))
    transformed = u.conj().T@drift@pulse@drift
    # Left multiplication by the reference inverse preserves the zero cross trace.
    cross = 0.
    for k in inputs:
        x = transformed[:, k]
        even = ((1-p)*x/2).reshape(4, -1)
        odd = ((1+p)*x/2).reshape(4, -1)
        cross = max(cross, np.linalg.norm(even.T@odd.conj()))
    op = lambda h: np.max(abs(np.linalg.eigvalsh(h)))
    block = w[:, len(cut)//4:len(cut)//2]
    checks = dict(car=car, source_parity=max(abs(p[inputs]+1)),
                  reference_support=np.linalg.norm(ref-np.kron(np.eye(4), outside)),
                  reference_commutator=np.linalg.norm((p[:, None]-p)*ref),
                  w_anticommutator=np.linalg.norm((p[:, None]+p)*w),
                  decomposition=np.linalg.norm(u.conj().T@bridge@u-ref-w),
                  cut_creator=np.linalg.norm(u@ops[0].T@u.conj().T-
                                             sum(z*ops[2*k].T for k, z in enumerate(single[:, 0]))),
                  bond_norm_error=abs(op(bridge)-2*j), w_norm_error=abs(op(w)-2*j*abs(row[0])),
                  source_column_error=abs(np.linalg.norm(block, 2)-math.sqrt(2)*j*abs(row[0])),
                  cross_partial_trace=cross)
    if max(checks.values()) > TOL:
        raise ArithmeticError(checks)
    return dict(L=length, time=t, dimension=len(cut), omega=omega, J=j, bond_norm=op(bridge),
                W_norm=op(w), **checks)


def strategies(copies, rng, trials):
    # One spare fermion, then one neutral qubit. Tuple positions are record labels.
    n = 2*copies+1
    a, b, *rest = [destroy(n, i) for i in range(n)]
    c = rest[-1]
    z = np.eye(len(a))
    q = np.eye(2)
    n0, n1 = a.T@a, b.T@b
    pair = a.T@b.T
    lift = lambda x: np.kron(x, q)
    flip = expm(-1j*np.pi/2*link(a, b))
    measure = [lift(z-n0), lift(n0)]
    single = {
        "passive": lift(z),
        "shared_phase": expm(1j*np.pi/4*np.kron(
            sum(destroy(n, i).T@destroy(n, i)*(-1)**i for i in range(n-1)),
            np.array([[0, 1], [1, 0]]))),
        "phase": lift(expm(1.2j*n0)),
        "exchange": lift(flip),
        "ancilla_swap": lift(expm(-1j*np.pi/2*link(a, c))),
        "pair_pulse": lift(expm(-1j*1.18*(pair+pair.T))),
        "coherent_record": lift(z-n0)+np.kron(n0, np.array([[0, 1], [1, 0]])),
        "density_phase": lift(expm(2.1j*n0@n1)),
    }
    if copies == 2:
        single["joint_exchange"] = lift(expm(-1.08j*link(a, rest[1])))
        single["joint_density"] = lift(expm(2.5j*n0@rest[0].T@rest[0]))
    for name, u in single.items():
        yield name, [lambda record, u=u: [u]]
    for name, feedback in (("projective", False), ("adaptive", True)):
        def slot(record, feedback=feedback):
            return [(lift(flip)@m if feedback and (sum(record)+k) % 2 else m)
                    for k, m in enumerate(measure)]
        yield name, [slot]*3
    for i in range(trials):
        slots = []
        for _ in range(1 if i < trials//2 else 3):
            u = lift(random_even(n, rng))
            slots.append(lambda record, u=u: [u])
        yield f"even_{i:03d}", slots


def simulate(drift, inputs, copies, slots):
    # Branches are subnormalized. Evolve both hypotheses as parallel columns.
    boundary = 4**copies*4
    env = len(drift)*4//boundary
    x = np.zeros((len(drift), 4, 2), complex)
    x[inputs, 0, [0, 1]] = 1
    blocks = {(): x}
    p = np.repeat(parity(2*copies+1), 2)
    for slot in slots:
        new = {}
        for key, x in blocks.items():
            y = (drift@x.reshape(len(drift), -1)).reshape(env, boundary, 2)
            matrices = slot(key)
            if np.linalg.norm(sum(m.conj().T@m for m in matrices)-np.eye(boundary)) > TOL:
                raise ArithmeticError("Instrument completeness")
            for i, m in enumerate(matrices):
                if np.linalg.norm(m*(p[:, None]-p)) > TOL:
                    raise ArithmeticError("Nonphysical intervention")
                new[key+(i,)] = np.einsum("ij,ejb->eib", m, y)
        blocks = new
    distance = multi = 0.
    prob = np.zeros(2)
    counts = np.array([i.bit_count() for i in range(len(drift)*2)])
    for x in blocks.values():
        y = drift@x.reshape(len(drift), -1)
        multi += (abs(y.reshape(-1, 2, 2)[counts > copies])**2).sum()/2
        a, b = y.reshape(env, boundary, 2).transpose(2, 0, 1)
        r, s = a.T@a.conj(), b.T@b.conj()
        prob += [r.trace().real, s.trace().real]
        distance += abs(np.linalg.eigvalsh(r-s)).sum()/2
    return distance, multi, max(abs(prob-1)), len(blocks)


def attacks(trials=24):
    rows = []
    for length, copies in ((2, 1), (3, 1), (4, 1), (2, 2)):
        rng = np.random.default_rng(SEED+100*length+copies)
        _, cut, v, inputs, omega = device(length, copies)
        plans = list(strategies(copies, rng, trials))
        cert = Cut(length, 6)
        for t in (0.25, 0.5, 1., 1.5, 2., 2.5, 3.):
            drifts = {k: expm(-1j*t/(k+1)*(cut+v)) for k in (1, 3)}
            hi = cert.energy(int(t*T))[1]
            e = hi/S
            passive = 1-(1-math.sin(omega*t)**(2*length-2))**copies
            for name, slots in plans:
                d, multi, err, records = simulate(drifts[len(slots)], inputs, copies, slots)
                cap = min(1., 4*copies*e**2)
                if (err > TOL or d > cap+TOL or
                        (name == "passive" and abs(d-passive) > TOL)):
                    raise ArithmeticError((length, name, err, d, cap))
                rows.append(dict(L=length, M=copies, t=t, strategy=name, slots=len(slots),
                                 records=records, accessible_dim_per_record=4**copies*4,
                                 D_est=d, passive_est=passive, excess_particle_mass_est=multi,
                                 probability_residual=err, E_hi_units=hi, integral_cap_plot=min(1, 2*copies*e),
                                 parity_cap_plot=min(1, 2*copies*math.sinh(2*e)**2),
                                 source_cap_plot=cap))
    return rows
