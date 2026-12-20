"""Circuit-level equivalence checks and integer finite-schedule upper bounds."""
import numpy as np
from scipy.linalg import expm

from experiments.experiment_024_comb import GRID, processes, check_dual, trace_first
from experiments.experiment_024b_controls import haar
from experiments.experiment_024b_spin import SEED, chains, check, inputs, I, X


def grade(x, p, rails):
    """Sign from crossing terminal r with all later protected rails."""
    return (-1)**sum(((x >> j) & 1)*(p % (1 << j)).bit_count() for j in range(rails))


def ledger(v, before):
    # Each wire contributes its bitwise occupation to a coherent parity sum.
    count = v.shape[-1]
    out = np.empty_like(v)
    for x in range(count):
        for q in range(count):
            sign = grade(x, q if before else q ^ x, count.bit_length()-1)
            out[:, x, :, q ^ x] = sign*v[:, x, :, q]
    return out


def parity_lift(g):
    """An even representation with one extra fermionic mode after the private qubit."""
    k = np.repeat([(-1)**j.bit_count() for j in range(len(g)//2)], 2)
    even = g*(k[:, None] == k[None, :])
    return np.kron(even, I)+np.kron(g-even, X)


def equivalence(length, m, times=(.1875, .625, 1.25)):
    """Full output regressions for two models with the matched decision interfaces."""
    count = 4**m
    hs, vs, _ = chains(length, m)
    hq, vq, _ = chains(length, m, "Q")
    d = len(hs)
    rng = np.random.default_rng(SEED+length+500*m)
    gates = [haar(count*2, rng) for _ in range(1+len(times))]
    errors = []
    for src in inputs(length, m):
        # Plain Q, its even lift F, and S with one parity bit per rail.
        plain = np.zeros((d//count, count*2), complex)
        plain[src//count, 0] = 1
        spin = np.zeros((d//count, count, 2, count), complex)
        spin[:, :, :, 0] = plain.reshape(-1, count, 2)
        even = np.zeros((d//count, count*2, 2), complex)
        even[:, :, 0] = plain
        physical = 0.
        for j, gate in enumerate(gates):
            plain = plain@gate.T
            spin = np.einsum("ij,ejk->eik", gate, spin.reshape(-1, count*2, count)).reshape(spin.shape)
            lifted = parity_lift(gate)
            lab_p = np.kron(np.repeat([(-1)**x.bit_count() for x in range(count)], 2), [1, -1])
            physical = max(physical, np.linalg.norm(lifted*(lab_p[:, None]-lab_p)))
            even = (even.reshape(-1, count*4)@lifted.T).reshape(even.shape)
            if j == len(times):
                break
            uq = expm(-1j*times[j]*(hq+vq))
            us = expm(-1j*times[j]*(hs+vs))
            plain = (uq@plain.reshape(d, -1)).reshape(plain.shape)
            even = (uq@even.reshape(d, -1)).reshape(even.shape)
            spin = ledger((us@ledger(spin, True).reshape(d, -1)).reshape(spin.shape), False)
        flat = spin.transpose(0, 3, 1, 2).reshape(-1, count*2)
        # Q and S reproduce the full lab after discarding the ledger.
        # F reproduces every neutral decision, tested here after a final random gate.
        errors.append((np.linalg.norm(flat.T@flat.conj()-plain.T@plain.conj()),
                       abs(np.linalg.norm(even[:, 1::2, :])**2-np.linalg.norm(plain[:, 1::2])**2),
                       physical))
    checks = dict(zip(("S_Q_lab", "Q_F_decision", "lifted_parity"), np.max(errors, axis=0)))
    check(checks)
    return dict(L=length, M=m, drifts=len(times), ledger_dim=count, **checks)


def spin_process(t):
    """Direct S version of the archived integer 16-dimensional drift calculation."""
    if t not in (.5, 1., 2.):
        raise ValueError("Only the archived schedules are supported")
    _, h, _ = chains(2)
    gauge = np.array([1j**((j % 4).bit_count()) for j in range(16)])
    a = -2j*gauge[:, None]*h*gauge.conj()
    g = a.real.astype(int).astype(object)
    if np.any(a != g) or np.any(g.T != -g) or max(abs(g).sum(1)) > 2:
        raise ArithmeticError("Wrong two-cell generator")
    scale = 2**96
    term = np.eye(16, dtype=object)*scale
    drift = term.copy()
    for i in range(1, 33):
        term = (g@term*int(4*t))//(16*i)
        drift += term
    delta = np.zeros((64, 64), dtype=object)
    residual = 0.
    for k, b in enumerate(inputs(2)):
        v = drift[:, b].reshape(4, 4)
        # Columns for each fixed returned wire, stored in Y2, X2, Y1 order.
        cols = np.stack([drift[:, x::4]@v for x in range(4)], axis=1).reshape(4, 64)
        mat = (cols.T@cols*GRID)//scale**4
        delta += (-1)**k*mat
        j = mat.astype(float)/GRID
        rho = (v.T@v).astype(float)/scale**2
        residual = max(residual, abs(j.trace()-4), abs(rho.trace()-1),
                       np.linalg.norm(trace_first(j, 4)-np.kron(np.eye(4), rho)),
                       -np.linalg.eigvalsh(j)[0])
    check(dict(causality=residual))
    return delta, residual


def dual_replay(witness):
    """Test both cones directly. Twirl the archived dual by rail charges and rephase."""
    t, margin = witness["t"], witness["margin"]
    z, y = (np.array(witness[k], dtype=object) for k in ("z", "y"))
    old, _ = processes(t)
    if not check_dual(old, z, y, margin):
        raise ArithmeticError("Archived dual invalid")
    spin, residual = spin_process(t)
    labels = [(o, x, i) for o in range(4) for x in range(4) for i in range(4)]
    sectors = np.array([o ^ x ^ i for o, x, i in labels])
    phase = np.array([grade(i, i, 2)*grade(x, i, 2)*grade(o, o ^ x ^ i, 2)
                      for o, x, i in labels], dtype=object)
    mask = sectors[:, None] == sectors[None, :]
    signs = phase[:, None]*phase
    # Ignoring flooring, Delta_S is the signed Delta_Q in each sector.
    mismatch = int(abs(spin-old*signs).max())
    if mismatch > 2 or np.any(spin[~mask]):
        raise ArithmeticError("Process relation violated")
    spin_z = z*mask*signs
    spin_y = np.diag(np.diag(y))
    if not check_dual(spin, spin_z, spin_y, margin):
        raise ArithmeticError("Spin dual invalid")
    return dict(L=2, M=1, t=t, midpoint=t/2, initial_pulse=False, choi_dim=64,
                spin_causality_residual=residual, process_difference_grid_units=mismatch,
                Q_dual_verified=True, S_dual_verified=True, numerator=spin_y.trace(),
                denominator=GRID, finite_upper=spin_y.trace()/GRID, universal_upper=min(1., t*t))
