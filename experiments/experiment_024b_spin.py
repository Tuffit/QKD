"""Direct Pauli construction and proof checks for 024B. First qubit is the high bit."""
from functools import reduce
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from experiments.experiment_024_enclosure import Cut, S, T

I = np.eye(2)
LOWER = np.array([[0., 1.], [0., 0.]])
X, Z = LOWER + LOWER.T, np.diag([1., -1.])
Y = 1j*(LOWER.T-LOWER)
HAD = (X+Z)/math.sqrt(2)
N = LOWER.T@LOWER
ATOL = 2e-10
ODE_RTOL = 3e-12
ODE_ATOL = 1e-14
SEED = 240218


def tensor(*ops):
    return reduce(np.kron, ops)


def local(n, gates):
    return tensor(*(gates.get(k, I) for k in range(n)))


def norm(a):
    return np.linalg.norm(a, 2)


def check(values, tol=ATOL):
    if any(not np.isfinite(x) or x > tol for x in values.values()):
        raise ArithmeticError(values)


def omega(length):
    return .5/math.sqrt(length**2//4)


def couplings(length):
    return np.array([omega(length)*math.sqrt(j*(length-j)) for j in range(1, length)])


def rail(length, cut=False):
    edge = couplings(length)
    if cut:
        edge = edge[:-1]
    return np.diag(edge, 1)+np.diag(edge, -1)


def hopping(n, i, j, jw=False):
    """Direct spin hopping. Only Q inserts intervening Z operators."""
    gates = {i: LOWER.T, j: LOWER}
    if jw:
        gates.update({k: Z for k in range(i+1, j)})
    a = local(n, gates)
    return a+a.T


def chains(length, copies=1, model="S"):
    if model not in ("S", "Q"):
        raise ValueError("Specify physical spin S or protected-first matrix Q")
    n = 2*copies*length
    cut = np.zeros((2**n, 2**n))
    bridge = np.zeros_like(cut)
    paths = []
    for c in range(copies):
        for r in range(2):
            sites = [2*(c*(length-1)+j)+r for j in range(length-1)]
            sites.append(n-2*copies+2*c+r)
            paths.append(sites)
            for j, strength in enumerate(couplings(length)):
                dest = bridge if j == length-2 else cut
                dest += strength*hopping(n, sites[j], sites[j+1], model == "Q")
    return cut, bridge, paths


def inputs(length, copies=1, reverse_second=False):
    """The two occupation-basis indices at the entrance to the protected region."""
    n = 2*length*copies
    return [sum(1 << (n-1-2*c*(length-1)-(b ^ int(reverse_second and c == 1)))
                for c in range(copies)) for b in (0, 1)]


def ordering_sign(paths):
    """Fermionic reordering from rail order to protected-first cell order."""
    order = sum(paths, [])
    n = len(order)
    flips = [(i, j) for a, i in enumerate(order) for j in order[a+1:] if i > j]
    def sign(x):
        return (-1)**sum(((x >> (n-1-i)) & (x >> (n-1-j)) & 1) for i, j in flips)
    return np.array([sign(x) for x in range(1 << n)])


def normalization(length):
    j = couplings(length)
    h = rail(length)
    mirror = math.pi/(2*omega(length))
    one = hopping(2, 0, 1)
    both = hopping(4, 0, 2)+hopping(4, 1, 3)
    op = 0.
    for a in j:
        op = max(op, np.max(abs(np.linalg.eigvalsh(a*one)-a*np.array([-1, 0, 0, 1]))),
                 abs(max(abs(np.linalg.eigvalsh(a*both)))-2*a))
    errors = []
    for t in np.linspace(0, 2*mirror, 17):
        u = expm(-1j*h*t)
        errors.append(abs(u[-1, 0]-(-1j*np.sin(omega(length)*t))**(length-1)))
    u, v = [expm(-1j*h*t) for t in (mirror, 2*mirror)]
    checks = dict(bond_spectrum=op, endpoint_phase=max(errors),
                  source_at_mirror=abs(u[0, 0])**2, terminal_at_revival=abs(v[-1, 0])**2,
                  mirror_error=abs(abs(u[-1, 0])**2-1), revival_error=abs(abs(v[0, 0])**2-1),
                  peak_error=abs(2*max(j)-1))
    check(checks)
    return dict(L=length, omega=omega(length), g_max=2*max(j), mirror=mirror,
                revival=2*mirror, terminal_at_mirror=abs(u[-1, 0])**2,
                source_at_revival=abs(v[0, 0])**2, **checks)


def reverse_lower(length, j, r):
    """Zero-based site j on protected rail r. Other rails never supply strings."""
    return local(2*length, {2*j+r: LOWER, **{2*k+r: Z for k in range(j+1, length-1)}})


def decomposition(length, t):
    cut, bridge, paths = chains(length)
    v = expm(-1j*t*cut)
    vals = expm(-1j*t*rail(length, True))[-1]
    n = 2*length
    w = np.zeros_like(cut, complex)
    ref = np.zeros_like(w)
    car = ends = support = phase = amplitudes = 0.
    independent = []
    for r, sites in enumerate(paths):
        c = [reverse_lower(length, j, r) for j in range(length-1)]
        independent.append(c)
        for j, a in enumerate(c):
            for k, b in enumerate(c):
                car = max(car, abs(a@b+b@a).max(), abs(a@b.T+b.T@a-(j == k)*np.eye(len(a))).max())
            if j:
                support = max(support, np.linalg.norm(a-np.kron(np.eye(4), a[:len(a)//4, :len(a)//4])))
            z = vals[j]*couplings(length)[-1]*local(n, {sites[-1]: LOWER.T})@a
            if j:
                ref += z+z.conj().T
            else:
                w += z+z.conj().T
        adj = local(n, {sites[-2]: LOWER})
        ends = max(ends, np.linalg.norm(adj-c[-1]))
        phase = max(phase, np.linalg.norm(v.conj().T@adj@v-sum(x*y for x, y in zip(vals, c))))
        indices = [2**(n-1-i) for i in sites]
        amplitudes = max(amplitudes, np.linalg.norm(cut[np.ix_(indices[:-1], indices[:-1])]-rail(length, True)),
                         abs(v[indices[-2], indices[0]]-vals[0]))
    dim = len(w)//4
    lam = abs(couplings(length)[-1]*vals[0])
    a, b = independent[0][0], independent[1][0]
    checks = dict(CAR_same_rail=car, other_rail_commutator=np.linalg.norm(a@b-b@a),
                  bare_endpoint=ends, non_source_support=support, transformed_lower=phase,
                  cut_matrix_and_f=amplitudes, full_decomposition=np.linalg.norm(v.conj().T@bridge@v-ref-w),
                  reference_support=np.linalg.norm(ref-np.kron(np.eye(4), ref[:dim, :dim])),
                  full_W_norm=abs(norm(w)-2*lam))
    check(checks)
    rows = []
    for src in (2, 1):
        col = w[:, src*dim:(src+1)*dim]
        blocks = col.reshape(4, dim, dim)
        removal = np.zeros_like(col)
        removal[:dim] = blocks[0]
        filling = np.zeros_like(col)
        filling[-dim:] = blocks[3]
        err = dict(diagonal=norm(blocks[src]), cross=norm(removal.conj().T@filling),
                   column_error=abs(norm(col)-math.sqrt(2)*lam),
                   other_outputs=np.linalg.norm(col-removal-filling),
                   removal_error=abs(norm(removal)-lam), filling_error=abs(norm(filling)-lam))
        check(err)
        rows.append(dict(L=length, time=t, source=f"{src:02b}", rate=lam, norm_GB=norm(col), **err))
    return dict(L=length, time=t, dimension=len(v), f_real=vals[0].real, f_imag=vals[0].imag,
                **checks), rows


def reference_flow(length, t, drive, pulse, fraction):
    """Integrate the exterior generator independently on cells 2..L and one memory."""
    d = length-1
    vals, vecs = np.linalg.eigh(rail(length, True))
    terms = []
    for k in range(1, d):
        z = 0.
        for r in (0, 1):
            z = z + local(2*d+1, {2*(k-1)+r: LOWER, 2*(d-1)+r: LOWER.T,
                                  **{2*j+r: Z for j in range(k, d-1)}})
        terms.append(couplings(length)[-1]*z)
    size = len(drive)

    def rhs(s, x):
        row = (vecs[-1]*np.exp(-1j*s*vals))@vecs.T
        h = drive.copy()
        for a, v in zip(row[1:], terms):
            h += a*v+a.conjugate()*v.T
        return (-1j*(h@x.reshape(size, size))).ravel()

    v = np.eye(size, dtype=complex)
    for a, b in ((0, fraction*t), (fraction*t, t)):
        if a:
            v = pulse@v
        sol = solve_ivp(rhs, (a, b), v.ravel(), method="DOP853", atol=ODE_ATOL, rtol=ODE_RTOL)
        if not sol.success:
            raise ArithmeticError(sol.message)
        v = sol.y[:, -1].reshape(size, size)
    return v


def compression(length, t):
    """Compare full spin propagation, projected interaction picture and reduced lab."""
    cut, bridge, _ = chains(length)
    dim = len(cut)//2
    env = dim//8
    pulse = tensor(np.eye(env), HAD, I, I)@expm(-.6j*tensor(np.eye(env), I, X, Y))
    control = (.39*tensor(np.eye(env), Y, I, I)+.51*tensor(np.eye(env), X, Z, X)
               -.2*tensor(np.eye(env), I, X, I))
    r = reference_flow(length, t, control, pulse, .375)
    gen = np.kron(cut+bridge, I)+np.kron(np.eye(4), control)
    u = expm(-.625j*t*gen)@np.kron(np.eye(4), pulse)@expm(-.375j*t*gen)
    ui = np.kron(np.eye(4), r.conj().T)@np.kron(expm(1j*t*cut), I)@u
    e = Cut(length, math.ceil(t)).energy(round(t*T))[1]/S
    ide = np.eye(dim)
    # One fixed mixed exterior with device vacuum and a coherent memory component.
    rho = np.zeros((dim, dim), complex)
    rho[:2, :2] = [[.6, .23j], [-.23j, .4]]
    rows = []
    for src in (2, 1):
        sl = slice(src*dim, (src+1)*dim)
        col = ui[:, sl]
        k = col[sl]
        ops = col.reshape(4, dim, dim)
        q = sum(a@rho@a.conj().T for i, a in enumerate(ops) if i != src)
        stay = k@rho@k.conj().T
        total = stay+q
        direct = u[:, sl]@rho@u[:, sl].conj().T
        lab = lambda a: np.trace(a.reshape(-1, 8, len(a)//8, 8), axis1=0, axis2=2)
        restore = np.linalg.norm(lab(r@total@r.conj().T)-lab(direct))
        tn = lambda a: abs(np.linalg.eigvalsh(a)).sum()
        raw = dict(displacement=norm(col-np.eye(4*dim)[:, sl]), return_error=norm(k-ide),
                   return_norm=norm(k), return_trace=tn(stay-rho), Q_trace=tn(q),
                   D_reference=tn(total-rho)/2, D_lab=tn(lab(direct-rho_expanded(r, rho, src)))/2)
        errors = dict(reference_unitarity=norm(r.conj().T@r-ide), restore_lab=restore,
                      positivity=max(0., -np.linalg.eigvalsh(q)[0]),
                      trace_error=abs(total.trace()-1),
                      displacement_excess=raw["displacement"]-math.sqrt(2)*e,
                      K_excess=raw["return_error"]-e**2, contraction_excess=norm(k)-1,
                      reduced_excess=max(raw[z] for z in ("return_trace", "Q_trace", "D_reference", "D_lab"))-2*e**2)
        check(errors)
        rows.append(dict(L=length, time=t, source=f"{src:02b}", E_plot=e, **raw,
                         **{k: max(0., v) for k, v in errors.items()}))
    return rows


def rho_expanded(r, rho, src):
    return np.kron(np.diag(np.eye(4)[src]), r@rho@r.conj().T)
