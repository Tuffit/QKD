"""Independent finite-dimensional tests of the mathematical hypotheses."""
import math
import numpy as np
from scipy.linalg import expm
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from experiments.experiment_024c_bounds import integral
from fractions import Fraction as Q

SEED = 240319
TOL = 3.e-10
LAYOUTS = ((2,), (3,), (4,), (2, 2), (2, 3))


def dagger(x):
    return x.conj().T


def op(x):
    return np.linalg.svd(x, compute_uv=False)[0]


def trace_norm(x):
    return np.linalg.svd(x, compute_uv=False).sum()


def complex_array(rng, n, m):
    return rng.standard_normal((n, m))+1j*rng.standard_normal((n, m))


def isometry(rng, n, m):
    a, r = np.linalg.qr(complex_array(rng, n, m))
    return a*np.sign(np.diag(r).real)


def lemma_samples(count=72):
    rng = np.random.default_rng(SEED)
    for idx in range(count):
        a, b, anc = (2, 3, 4)[idx % 3], 2+(idx//3) % 2, 1+idx % 3
        intervals = 1+idx % 5
        # The source vector is generally not a computational basis state.
        basis = isometry(rng, a, a)
        emb = np.kron(basis[:, :1], np.eye(b))
        proj = emb@dagger(emb)
        r = b*anc
        state = complex_array(rng, r, 1 if idx % 4 == 0 else r)
        rho = state@dagger(state)/np.linalg.norm(state)**2
        u = np.eye(a*b)
        f = center = 0.
        for k in range(intervals):
            g = complex_array(rng, a*b, a*b)
            g = g+dagger(g)
            g -= proj@g@proj
            g /= op(g)
            center = max(center, op(dagger(emb)@g@emb))
            dt = 10**rng.uniform(-2.5, .25)/intervals
            f += dt*op(g@emb)
            u = expm(-1j*dt*g)@u
        col = u@emb
        ret = dagger(emb)@col
        full = np.kron(col, np.eye(anc))
        reduced = np.trace((full@rho@dagger(full)).reshape(a, r, a, r), axis1=0, axis2=2)
        k = np.kron(ret, np.eye(anc))
        back = k@rho@dagger(k)
        leakage = reduced-back
        terms = dict(centering=center, displacement=op(col-emb), compression=op(ret-np.eye(b)),
                     contraction=op(ret), positive_loss=max(0., -np.linalg.eigvalsh(leakage)[0]),
                     trace_error=abs(reduced.trace()-1), return_trace=trace_norm(back-rho),
                     leak_trace=trace_norm(leakage), distance=trace_norm(reduced-rho)/2)
        excess = max(center, terms["displacement"]-f, terms["compression"]-f*f/2,
                     terms["contraction"]-1, terms["positive_loss"], terms["trace_error"],
                     max(terms[z] for z in ("return_trace", "leak_trace", "distance"))-f*f)
        yield dict(case=idx, source=a, exterior=b, spectator=anc, pieces=intervals,
                   rank=state.shape[1], F=f, **terms, max_excess=excess)


def paths(lengths):
    """Bit masks in physical occupation order, all end qubits in the low positions."""
    nr = 2*len(lengths)
    offset = 2*sum(lengths)
    result = []
    for i, n in enumerate(lengths):
        for r in range(2):
            result.append([1 << (offset-1-2*j-r) for j in range(n-1)]+[1 << (nr-1-2*i-r)])
        offset -= 2*(n-1)
    return result


def strengths(n):
    return [math.sqrt(j*(n-j)/(4*(n*n//4))) for j in range(1, n)]


def between(u, v):
    return (max(u, v)-1) ^ (2*min(u, v)-1)


def device(lengths, model, isolated=False):
    """Enumerate allowed occupation transitions. Q signs use crossed occupations."""
    if model not in ("S", "Q"):
        raise ValueError(model)
    size = 4**sum(lengths)
    row, col, val = [], [], []
    for sites in paths(lengths):
        for j, strength in enumerate(strengths(len(sites))):
            if isolated and j+2 == len(sites):
                continue
            u, v = sites[j:j+2]
            mask = between(u, v) if model == "Q" else 0
            for index in range(size):
                if bool(index & u) != bool(index & v):
                    row.append(index ^ u ^ v)
                    col.append(index)
                    val.append((-1)**((index & mask).bit_count())*strength)
    return coo_matrix((val, (row, col)), shape=(size, size)).tocsr()


def lowering(dim, mask, string):
    c = np.zeros((dim, dim))
    for j in range(dim):
        if j & mask:
            c[j ^ mask, j] = (-1)**((j & string).bit_count())
    return c


def operator_checks(n, model, t):
    isolated = device((n,), model, True).toarray()
    h = device((n,), model).toarray()
    bridge = h-isolated
    v = expm(-1j*t*isolated)
    rot = dagger(v)@bridge@v
    dim, r = len(h), len(h)//4
    # Extract the reference by source averaging, not by removing a constructed W.
    sub = rot.reshape(4, r, 4, r)
    ref = np.trace(sub, axis1=0, axis2=2)/4
    w = rot-np.kron(np.eye(4), ref)
    expected = np.zeros_like(w)
    j = strengths(n)[-1]
    support = phase = loc = 0.
    for sites in paths((n,)):
        protected = sites[:-1]
        h1 = isolated[np.ix_(protected, protected)]
        coeff = expm(-1j*t*h1)[-1]
        f = coeff[0]
        odd = []
        for i, bit in enumerate(protected):
            string = sum(protected[i+1:]) if model == "S" else dim-2*bit
            odd.append(lowering(dim, bit, string))
        end = sites[-1]
        b = lowering(dim, end, 0 if model == "S" else dim-2*end)
        phase = max(phase, np.linalg.norm(dagger(v)@odd[-1]@v-sum(x*y for x, y in zip(coeff, odd))))
        for x in odd[1:]:
            pair = b.T@x
            support = max(support, np.linalg.norm(pair-np.kron(np.eye(4), pair[:r, :r])))
        q = j*f*b.T@odd[0]
        expected += q+dagger(q)
        # The physical terminal X need not be even in the ordinary spin game.
        flip = np.eye(dim)[np.arange(dim) ^ end]
        loc = max(loc, np.linalg.norm(v@flip-flip@v))
    diag = col = 0.
    for z in (1, 2):
        a = w[:, z*r:(z+1)*r]
        diag = max(diag, op(a[z*r:(z+1)*r]))
        col = max(col, abs(op(a)-math.sqrt(2)*abs(j*f)))
    checks = dict(bond=abs(op(bridge)-2*j), source_free=support, rotation=phase, locality=loc,
                  reference_residual=op(expected-w), diagonal=diag, column=col,
                  perturbation=abs(op(w)-2*abs(j*f)), hermitian=op(h-h.T))
    return dict(L=n, model=model, t=t, dimension=dim, **checks, max_excess=max(checks.values()))


def record_gate(a, k):
    """Operators on terminal, neutral qubit and charge-change register.

    The register changes at lab interventions only. Drift leaves it alone.
    """
    d = 2**k
    # Weight for moving terminal occupations past later protected rails.
    character = np.ones((2*d, d))
    for i in range(2*d):
        for q in range(d):
            parity = sum((q & ((1 << j)-1)).bit_count() for j in range(k) if (i//2 >> j) & 1)
            character[i, q] = (-1)**parity
    address = np.arange(d)[None, :] ^ (np.arange(2*d)[:, None]//2)
    def change(x):
        return np.take_along_axis(x, address[None, :, :], axis=-1)
    u = change(a)*character
    return lambda g: change(np.einsum("ij,bjq->biq", g, u)*character)


def parity_gate(a):
    """Work in the X eigenbasis of one extra fermion and return a local action."""
    signs = np.repeat([(-1)**j.bit_count() for j in range(a.shape[1]//2)], 2)
    def apply(g):
        odd_sign = g*signs[:, None]*signs[None, :]
        return np.stack((a[:, :, 0]@g.T, a[:, :, 1]@odd_sign.T), axis=-1)
    return apply


def circuit(lengths, src, mode, schedule, instruments):
    m = len(lengths)
    d = 4**m
    env = 4**sum(lengths)//d
    h = device(lengths, mode[-1])
    aux = {"raw": 1, "sign": d, "even": 2}[mode[:-1]]
    v = np.zeros((env, d*2, aux), complex)
    v[src//d, 0, :] = [1]+[0]*(aux-1)
    if aux == 2:
        v[src//d, 0, :] = 1/math.sqrt(2)
    blocks = {(): v}
    for step, dt in enumerate(schedule):
        new = {}
        for key, state in blocks.items():
            if dt:
                state = expm_multiply(-1j*dt*h, state.reshape(env*d, -1)).reshape(v.shape)
            if mode.startswith("sign"):
                apply = record_gate(state, 2*m)
            elif mode.startswith("even"):
                apply = parity_gate(state)
            else:
                apply = lambda g: np.einsum("ij,bjq->biq", g, state)
            for j, g in enumerate(instruments[step, sum(key) % 2]):
                new[key+(j,)] = apply(g)
        blocks = new
    # Last operation includes a random lab rotation, then a neutral output readout.
    lab, neutral = {}, {}
    for key, state in blocks.items():
        flat = state.transpose(0, 2, 1).reshape(-1, 2*d)
        lab[key] = flat.T@flat.conj()
        neutral[key] = np.trace(lab[key].reshape(d, 2, d, 2), axis1=0, axis2=2)
    return lab, neutral


def distance(one, two):
    return sum(trace_norm(v-two[k]) for k, v in one.items())/2


def joint_trial(lengths, sample):
    k = len(lengths)
    rng = np.random.default_rng(SEED+sample+100*sum(lengths)+10*k)
    d = 2*4**k
    t = (.25, .75, 1.25, 1.75)[sample % 4]
    # Include an initial local action, two instruments, and outcome-dependent gates.
    cuts = np.r_[0., np.sort(rng.uniform(.05, .95, 2)), 1.]
    schedule = np.diff(np.r_[0., cuts])*t
    gates = {}
    for step in range(4):
        for branch in range(2):
            n = 2 if step in (1, 2) else 1
            gates[step, branch] = np.split(isometry(rng, n*d, d), n)
    # Some of the joint trials change exactly one of the two preparations.
    flips = 1 if (sample//4) % 2 == 0 else k
    defs = paths(lengths)
    srcs = [sum(defs[2*i+(b if i < flips else 0)][0] for i in range(k)) for b in (0, 1)]
    modes = ("rawS", "rawQ", "signQ", "signS", "evenQ")
    runs = {key: [circuit(lengths, s, key, schedule, gates) for s in srcs] for key in modes}
    def agree(key, other):
        return max(distance(runs[key][b][1], runs[other][b][1]) for b in (0, 1))
    def bias(key):
        return distance(*(out[0] for out in runs[key]))
    error = max(abs(sum(m.trace().real for m in labs.values())-1) for rr in runs.values() for labs, _ in rr)
    e = [Q(t)/2 if n == 2 else 1-math.cos(t/2) if n == 3
         else float(integral(n, Q(t))[1]) for n in lengths[:flips]]
    upper = min(1., 4*sum(float(x)**2 for x in e))
    # Decision tests compare subnormalized neutral states, with every outcome retained.
    errors = dict(S_to_Q=agree("rawS", "signQ"), Q_to_S=agree("rawQ", "signS"),
                  Q_to_F=agree("rawQ", "evenQ"), normalization=error)
    top = max(bias("rawS"), bias("rawQ"))
    return dict(layout="x".join(map(str, lengths)), M=flips, trial=sample, time=t,
                histories=4, lab_dim=d, upper_display=upper, S_est=bias("rawS"), Q_est=bias("rawQ"),
                **errors, max_excess=max(top-upper, *errors.values()))


def negative_controls():
    """Countermodels for changes to the mathematical hypotheses only."""
    x = np.array([[0., 1.], [1., 0.]])
    ident = np.eye(2)
    v = np.array([1., 0., 0., 0.])
    t = 1/16
    def reduced(a):
        z = a.reshape(2, 2)
        return z.T@z.conj()
    def record(name, delta, claim, reason):
        return dict(change=name, observed_est=delta, proposed_display=claim,
                    extension_fails=bool(delta > claim+TOL), missing=reason)
    # Nonzero source diagonal. The derivative of the reduced state need not vanish.
    a = expm(-1j*t*np.kron(ident, x))@v
    yield record("uncentered", trace_norm(reduced(a)-reduced(v))/2, t*t, "zero compression")
    # G=0 after factoring a controlled reference, but its source blocks differ.
    g = np.kron(np.diag([1., 0.]), x)
    b = expm(-1j*t*g)@v
    yield record("controlled_reference", trace_norm(reduced(b)-reduced(v))/2, 0, "common channel")
    # Same exterior marginal for the two global pure states.
    h = np.zeros((4, 4))
    h[1, 2] = h[2, 1] = 1
    u = expm(-1j*t*h)
    pair = [reduced(u@np.array([0, 1, s*1j, 0])/math.sqrt(2)) for s in (-1, 1)]
    yield record("correlated", trace_norm(pair[0]-pair[1])/2, 2*t*t, "product input")
    swapped = np.kron(np.array([[1.], [0.]]), x)
    yield record("arbitrary_isometry", trace_norm(reduced(swapped[:, 0])-reduced(v))/2,
                 0., "fixed source tensor embedding")
    # A non-Hermitian generator, with explicit renormalization outside the theorem.
    g = np.zeros((4, 4))
    g[2, 0], g[1, 2] = 1., 1/t**2
    a = expm(-1j*t*g)@v
    yield record("nonunitary", trace_norm(reduced(a/np.linalg.norm(a))-reduced(v))/2,
                 t*t, "Hermiticity")
    # Different preparations of the remaining register and identical one-site marginals.
    p = np.diag([.5, 0., 0., .5])
    q = np.diag([0., .5, .5, 0.])
    yield record("local_marginals_only", trace_norm(p-q)/2, 0., "joint exterior agreement")
    # A null-coupling comparison for A and a second device B with an output C.
    # With no A--B interaction, C stays in vacuum on both inputs.
    cross = np.zeros((3, 3))
    cross[0, 1] = cross[1, 0] = cross[1, 2] = cross[2, 1] = 1.
    evolved = expm(-1j*t*cross)[:, 0]
    yield record("interior_exchange", float(abs(evolved[2])**2), 0., "isolated interiors")


def pulse_limit():
    """A continuous, noncommuting local drive with a direct exponential benchmark."""
    rng = np.random.default_rng(SEED+91)
    for model in ("Q", "S"):
        h = device((2,), model).toarray()
        x = complex_array(rng, 4, 4)
        c = np.kron(np.eye(4), x+dagger(x))
        c /= op(c)
        # Constant local drift is sufficient to expose first-order splitting error.
        t = .8
        exact = expm(-1j*t*(h+c))
        for count in (2, 8, 32, 128):
            step = expm(-1j*t*c/count)@expm(-1j*t*h/count)
            res = op(np.linalg.matrix_power(step, count)-exact)
            cap = t*t*op(c@h-h@c)/(2*count)
            yield dict(model=model, slots=count, propagator_error=res,
                       commutator_bound_est=cap, max_excess=res-cap)
