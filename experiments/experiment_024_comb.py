"""One-intervention strategy SDP with an independent integer dual check."""
import math

import cvxpy as cp
import numpy as np
from experiments.experiment_024_fock import device

GRID = 2**42
SOLVER_TOL = 2e-8


def trace_first(a, n):
    d = a.shape[0]//n
    return sum(a[i*d:(i+1)*d, i*d:(i+1)*d] for i in range(n))


def real_generator():
    # Two source modes, then two boundary modes. Gauge by i^N_terminal.
    _, _, h, indices, _ = device(2)
    phase = np.array([1j**((i % 4).bit_count()) for i in range(16)])
    twice = -2j*phase[:, None]*h*phase.conj()
    a = twice.real.round().astype(int)
    if np.max(abs(twice-a)) or np.any(a.T != -a) or max(abs(a).sum(1)) > 2:
        raise ArithmeticError("Expected exact half-integer generator")
    return a.astype(object), indices


def processes(t):
    # Both drifts have duration t/2. Round only after forming each Choi matrix.
    if not 0 < t <= 2 or t*4 != int(t*4):
        raise ValueError("Unsupported schedule")
    g, indices = real_generator()
    scale = 2**96
    term = np.eye(16, dtype=object)*scale
    u = term.copy()
    for k in range(1, 33):
        term = (g@term*int(t*4))//(16*k)
        u += term
    mats = []
    residual = 0.
    for i in indices:
        psi = u[:, i].reshape(4, 4)
        # v[e,y2,x2,y1] = sum_k U[e,y2,k,x2] psi[k,y1].
        v = (u.reshape(4, 4, 4, 4).swapaxes(2, 3)@psi).reshape(4, 64)
        mat = (v.T@v*GRID)//scale**4
        mats.append(mat)
        j = mat.astype(float)/GRID
        rho = (psi.T@psi).astype(float)/scale**2
        residual = max(residual, abs(j.trace()-4), abs(rho.trace()-1),
                       np.linalg.norm(trace_first(j, 4)-np.kron(np.eye(4), rho)),
                       -np.linalg.eigvalsh(j)[0])
    return mats[0]-mats[1], residual


def positive(a, margin):
    """Exact Gram lower bound via a candidate factor and diagonal dominance."""
    n = len(a)
    if np.any(a.T != a):
        return False
    try:
        r = np.linalg.cholesky((a.astype(float)-np.eye(n)*margin/2)/GRID)
    except np.linalg.LinAlgError:
        return False
    r = np.rint(r*GRID).astype(np.int64).astype(object)
    error = a*GRID-r@r.T
    return all(2*error[i, i] >= sum(abs(error[i])) for i in range(n))


def check_dual(delta, z, y, margin):
    i = np.eye(64, dtype=object)
    tail = np.kron(np.eye(4, dtype=object), y)-trace_first(z, 4)
    return (positive(z, margin) and positive(z-delta-128*i, margin) and
            positive(tail, margin))


def rounded(a):
    return np.rint((a+a.T)*(GRID/2)).astype(np.int64).astype(object)


def solve(t, attacks):
    delta, causality = processes(t)
    d = delta.astype(float)/GRID
    tester = cp.Variable((64, 64), symmetric=True)
    xi = cp.Variable((16, 16), symmetric=True)
    z = cp.Variable((64, 64), symmetric=True)
    y = cp.Variable((4, 4), symmetric=True)
    eye = np.eye(4)
    primal = cp.Problem(cp.Maximize(cp.trace(d@tester)), [
        tester >> 0, cp.kron(eye, xi)-tester >> 0, xi >> 0, trace_first(xi, 4) == eye])
    dual = cp.Problem(cp.Minimize(cp.trace(y)), [
        z >> 0, z-d >> 0, cp.kron(eye, y)-trace_first(z, 4) >> 0])
    for p in (primal, dual):
        p.solve(solver="SCS", eps=SOLVER_TOL, max_iters=40000, verbose=False)
        if p.status != "optimal":
            raise ArithmeticError(p.status)
    violation = lambda a: max(0., -np.linalg.eigvalsh(a)[0])
    a, b, c, e = tester.value, xi.value, z.value, y.value
    peq = np.linalg.norm(trace_first(b, 4)-eye)
    pres = max(peq, violation(a), violation(b), violation(np.kron(eye, b)-a))
    dres = max(violation(c), violation(c-d), violation(np.kron(eye, e)-trace_first(c, 4)))
    if max(causality, pres, dres, abs(dual.value-primal.value)) > 2e-6:
        raise ArithmeticError("SDP residual")
    for k in range(12, 32):
        margin = 2**k
        zz = rounded(c)+margin*np.eye(64, dtype=object)
        yy = rounded(e)+5*margin*np.eye(4, dtype=object)
        if check_dual(delta, zz, yy, margin):
            break
    else:
        raise ArithmeticError("No feasible rounded dual")
    single = [r for r in attacks if (r['L'], r['M'], r['t'], r['slots']) == (2, 1, t, 1)]
    best = max(single, key=lambda row: row["D_est"])
    if best['D_est'] > yy.trace()/GRID+1e-10:
        raise ArithmeticError("Attack exceeds repaired dual")
    row = dict(L=2, M=1, rounds=2, t=t, intervention_time=t/2, wire_dims="1x4x4x4",
               choi_dimension=64, causality_residual=causality, primal_eq=peq,
               primal_residual=pres, dual_residual=dres, primal_est=primal.value,
               dual_est=dual.value, signed_gap=dual.value-primal.value,
               achieved_strategy=best["strategy"], achieved_D_est=best["D_est"],
               passive_D_est=math.sin(t/2)**2, universal_cap=min(1, t**2),
               repaired_dual_numerator=yy.trace(), denominator=GRID,
               finite_cap_certified=min(1, yy.trace()/GRID))
    return row, dict(t=t, margin=margin, z=zz.tolist(), y=yy.tolist())
