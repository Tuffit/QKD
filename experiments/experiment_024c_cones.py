"""Independent fixed-schedule cone checks. No historical solver or verifier is imported."""
from fractions import Fraction as Q
import math
import numpy as np
import cvxpy as cp

from experiments.experiment_024c_bounds import directed

GRID = 1 << 42
TRIG = 1 << 90
ALLOWANCE = 65
SOLVE_TOL = 1e-10


def rotation(t):
    """Real terminal gauge, a single two-site exchange for half the deadline."""
    x = Q(t)/4
    if not 0 <= x <= Q(1, 2):
        raise ValueError("Unsupported angle")
    def floor_trig(start):
        val = sum((-1)**j*x**(2*j+start)/math.factorial(2*j+start) for j in range(20))
        if x**(40+start)*TRIG >= math.factorial(40+start):
            raise ArithmeticError("Trig tail too large")
        return val*TRIG//1
    c, s = floor_trig(0), floor_trig(1)
    return np.array([[TRIG, 0, 0, 0], [0, c, s, 0],
                     [0, -s, c, 0], [0, 0, 0, TRIG]], dtype=object)


def process(t, model):
    """Form the process Gram matrix directly by contracting single-rail rotations."""
    if model not in ("Q", "S"):
        raise ValueError(model)
    one = rotation(t)
    def matrix_entry(e, o, a, x):
        val = one[2*(e//2)+(o//2), 2*(a//2)+(x//2)]*one[2*(e%2)+(o%2), 2*(a%2)+(x%2)]
        if model == "Q" and ((o//2)*(e%2)+(x//2)*(a%2)) % 2:
            val = -val
        return val
    diff = np.zeros((64, 64), dtype=object)
    err = 0.
    for sign, src in ((1, 2), (-1, 1)):
        state = [[matrix_entry(a, i, src, 0) for i in range(4)] for a in range(4)]
        data = np.array([[sum(matrix_entry(e, o, a, x)*state[a][i] for a in range(4))
                          for o in range(4) for x in range(4) for i in range(4)]
                         for e in range(4)], dtype=object)
        gram = data.T@data
        diff += sign*gram
        # The causal residual is a rational quantity for this truncated column.
        rho = np.array(state, dtype=object)
        target = np.kron(np.eye(4, dtype=object), rho.T@rho)*TRIG**4
        residual = max(abs(ptrace(gram)-target).flat)
        err = max(err, residual/TRIG**8, abs(np.trace(gram)-4*TRIG**8)/TRIG**8)
    return diff*GRID//(TRIG**8), err


def ptrace(a):
    n = len(a)//4
    return np.trace(a.reshape(4, n, 4, n), axis1=0, axis2=2)


def positive(a):
    """Exact Sylvester criterion via fraction-free symmetric elimination.

    Returns false on a zero pivot. Verification uses strictly interior points.
    """
    if not np.array_equal(a, a.T):
        return False
    x = [[int(t) for t in row] for row in a]
    if any(a[i, j] != v for i, row in enumerate(x) for j, v in enumerate(row)):
        return False
    prev = 1
    n = len(x)
    for k in range(n):
        pivot = x[k][k]
        if pivot <= 0:
            return False
        for i in range(k+1, n):
            for j in range(i, n):
                num = pivot*x[i][j]-x[k][i]*x[k][j]
                val, rem = divmod(num, prev)
                if rem:
                    raise ArithmeticError("Nonexact fraction-free division")
                x[i][j] = val
        prev = pivot
    return True


def dual_ok(z, y, delta):
    return (positive(z) and positive(z-delta-ALLOWANCE*np.eye(64, dtype=object))
            and positive(np.kron(np.eye(4, dtype=object), y)-ptrace(z)))


def spin_dual(z, y):
    """Obtain a candidate in the S convention. Its feasibility is checked afresh."""
    out = np.zeros(z.shape, dtype=object)
    tags, phases = [], []
    for i in range(64):
        final, ret, first = i//16, i//4 % 4, i % 4
        parity = first ^ ret ^ final
        tags.append(parity)
        phases.append((-1)**(((first ^ ret)//2)*(first % 2)+(final//2)*(parity % 2)))
    for i in range(64):
        for j in range(64):
            if tags[i] == tags[j]:
                out[i, j] = z[i, j]*phases[i]*phases[j]
    return out, np.diag(np.diag(y))


def feasibility(delta, target):
    """Look for a strictly feasible point near the reported value, without a policy fit."""
    # Four parity blocks. C is a signed binary effect, X the normalization.
    tags = np.array([i % 4 ^ (i//4 % 4) ^ (i//16) for i in range(64)])
    def blocks(size):
        out = []
        for charge in range(4):
            sel = np.eye(size)[:, tags[:size] == charge]
            v = cp.Variable((sel.shape[1], sel.shape[1]), symmetric=True)
            out.append(sel@v@sel.T)
        return sum(out)
    x, c = blocks(16), blocks(64)
    norm = cp.kron(np.eye(4), x)
    margin = cp.Variable()
    constraints = [sum(x[4*k:4*k+4, 4*k:4*k+4] for k in range(4)) == np.eye(4)]
    for charge in range(4):
        sel = np.eye(64)[:, tags == charge]
        for sign in (-1, 1):
            constraints.append(sel.T@(norm+sign*c)@sel >> margin*np.eye(16))
    approx = delta.astype(float)/GRID
    constraints.append(cp.sum(cp.multiply(approx, c))/2 >= float(target))
    problem = cp.Problem(cp.Maximize(margin), constraints)
    problem.solve(solver="CLARABEL", tol_feas=SOLVE_TOL, tol_gap_abs=SOLVE_TOL,
                  tol_gap_rel=SOLVE_TOL, max_iter=300)
    if x.value is None or c.value is None:
        raise ArithmeticError(problem.status)
    def round_matrix(m):
        return np.rint(m*GRID).astype(np.int64).astype(object)
    xx = round_matrix(x.value)
    # Exact affine correction in the first returned basis block.
    xx[:4, :4] += GRID*np.eye(4, dtype=object)-ptrace(xx)
    effect = round_matrix(((np.kron(np.eye(4), x.value)+c.value)/2))
    total = np.kron(np.eye(4, dtype=object), xx)
    eq = np.array_equal(ptrace(xx), GRID*np.eye(4, dtype=object))
    if not (eq and positive(xx) and positive(effect) and positive(total-effect)):
        raise ArithmeticError("Rational feasibility repair failed")
    lower = Q((effect*delta).sum()-ALLOWANCE*effect.trace(), GRID**2)
    return lower, problem.status, margin.value.item()


def audit(duals, scalars):
    result = []
    for record in duals:
        time = Q(str(record["t"]))
        old = next(r for r in scalars if Q(r["t"]) == time)
        z, y = (np.array(record[k], dtype=object) for k in ("z", "y"))
        if int(old["denominator"]) != GRID or y.trace() != int(old["repaired_dual_numerator"]):
            raise ArithmeticError("Dual objective mismatch")
        for model in ("S", "Q"):
            delta, causal = process(time, model)
            zz, yy = spin_dual(z, y) if model == "S" else (z, y)
            if not dual_ok(zz, yy, delta):
                raise ArithmeticError(("Dual cone", time, model))
            upper = Q(yy.trace(), GRID)
            estimate = Q(old["primal_est"])
            requested = estimate-Q(1, 1000000)
            lower, status, margin = feasibility(delta, requested)
            if not 0 <= lower <= upper <= 1 or upper-lower > Q(2, 1000000):
                raise ArithmeticError("Objective check")
            result.append(dict(model=model, t=float(time), midpoint=float(time/2),
                 choi_dim=64, causal_max_entry_est=causal, archived_primal_matrix=False,
                 archived_primal_est=old["primal_est"], archived_signed_gap=old["signed_gap"],
                 feasibility_status=status, solver_margin_est=margin, affine_exact=True,
                 primal_strict=True, dual_strict=True, primal_lower=directed(lower, 14),
                 dual_numerator=yy.trace(), dual_denominator=GRID,
                 dual_upper=directed(upper, 14, True), gap_upper=directed(upper-lower, 14, True)))
    return result
