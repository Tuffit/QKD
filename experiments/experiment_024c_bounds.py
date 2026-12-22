"""One-shot rational enclosure of the cut integral up to the first mirror.

Uses an integer similarity and positivity via a Volterra equation. No stepper,
eigendecomposition, quadrature or historical Python code enters the decisions.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial

DEGREE = 384
CLOCK = 1 << 40


def pi_interval():
    # atan(1/2) + atan(1/3) lies in the first quadrant and has tangent 1.
    def pair(n):
        a = sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(140))
        return a, a+Q(1, 281*n**281)
    a, b = pair(2)
    c, d = pair(3)
    return 4*(a+c), 4*(b+d)


PI_LO, PI_HI = pi_interval()


def directed(value, digits, upper=False):
    scale = 10**digits
    n = int(value*scale//1) if not upper else -int(-value*scale//1)
    return ("-" if n < 0 else "")+f"{abs(n)//scale}.{abs(n)%scale:0{digits}d}"


@lru_cache(None)
def powers(length, degree=DEGREE):
    """Last coordinate of A^k e0, in the binomially rescaled basis."""
    d = length-1
    v = [1]+[0]*(d-1)
    out = []
    for _ in range(degree+1):
        out.append(v[-1])
        x = [0]+v+[0]
        v = [i*x[i]-(d-i)*x[i+2] for i in range(d)]
    return tuple(out)


def integral(length, time, degree=DEGREE):
    if length < 2 or length % 2 or type(time) not in (int, Q):
        raise ValueError("Use an even length and a rational time")
    if time < 0 or time > PI_LO*length/2 or degree < 0:
        raise ValueError("Outside the proved sign range or invalid degree")
    t = Q(time)
    x = t/length
    a, b = x.numerator, x.denominator
    # Evaluate (q+1)! b^(q+1) times the polynomial, in unbounded integers.
    val, weight = 0, 1
    for k in range(degree, -1, -1):
        val = a*(val+powers(length, degree)[k]*weight)
        weight *= b*(k+1)
    center = Q((length-1)*val, weight)
    radius = t**(degree+2)/factorial(degree+2)
    return max(Q(0), center-radius), center+radius


def passive(length, time, m):
    """Independent analytic regression on the monotone first branch."""
    if not (length >= 2 and length % 2 == 0 and m >= 1 and 0 <= time < PI_LO*length/2):
        raise ValueError("Unsupported passive parameters")
    x = Q(time)/length
    # Directed alternating Taylor bounds, followed by an exact Bonferroni sum.
    s = sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(20))
    u = s+x**41/factorial(41)
    base = 10**36
    a = Q((s*base)//1, base)
    b = min(Q(1), Q(-((-u*base)//1), base))
    p = max(Q(0), a)**(2*(length-1))
    q = b**(2*(length-1))
    # Reduce denominators before composing.
    p, q = Q(p*base//1, base), Q(-(-q*base//1), base)

    def bonferroni(z, count):
        term, acc = Q(-1), Q(0)
        for j in range(1, min(m, count)+1):
            term *= -z*(m-j+1)/j
            acc += term
        return acc
    return max(Q(0), bonferroni(p, 12)), min(Q(1), bonferroni(q, 13))


def decision(n, m, mode, tick):
    time = Q(tick, CLOCK)
    if mode == "source":
        a, b = integral(n, time)
        return 4*m*a*a, 4*m*b*b
    if mode == "passive":
        return passive(n, time, m)
    raise ValueError(mode)


def root(n, m, mode, eps=Q(1, 50)):
    """Search without archived root hints. Stop on an unresolved comparison."""
    left, right = 0, int(PI_LO*n*CLOCK/2)-1
    if decision(n, m, mode, left)[1] > eps:
        raise ArithmeticError("Lower endpoint")
    # Bonferroni bounds can be loose near the mirror. Use the one-symbol lower bound.
    if decision(n, 1 if mode == "passive" else m, mode, right)[0] <= eps:
        raise ArithmeticError("Upper endpoint")
    while right-left > 1:
        mid = (left+right)//2
        a, b = decision(n, m, mode, mid)
        if b <= eps:
            left = mid
        elif a > eps or (mode == "passive" and passive(n, Q(mid, CLOCK), 1)[0] > eps):
            right = mid
        else:
            raise ArithmeticError(("Insufficient precision", mid))
    return left, right


def certify(archived):
    rows = []
    for m in (771, 1548):
        for mode in ("source", "passive"):
            n = 64
            lo, hi = root(n, m, mode)
            a, b = Q(lo, CLOCK), Q(hi, CLOCK)
            pass_gap = Q(1, 50)-decision(n, m, mode, lo)[1]
            fail_gap = decision(n, m, mode, hi)[0]-Q(1, 50)
            ref = next(x for x in archived if int(x["M"]) == m and x["method"] == mode)
            if min(pass_gap, fail_gap) <= 0:
                raise ArithmeticError("Unverified tick")
            el, eh = integral(n, a)
            fl, fh = integral(n, b)
            # Directed value comparisons, not comparisons of rounded display columns.
            old_scale = 2**192
            inclusion = (eh*old_scale <= int(ref["E_hi_at_lo_units"]) and
                         fl*old_scale >= int(ref["E_lo_at_hi_units"]))
            rows.append(dict(L=n, M=m, method=mode, target="1/50", lo_tick=lo, hi_tick=hi,
                        time_lo=directed(a, 16), time_hi=directed(b, 16, True),
                        pct_lo=directed(200*a/(n*PI_HI), 14),
                        pct_hi=directed(200*b/(n*PI_LO), 14, True),
                        pass_margin_lower=directed(pass_gap, 28),
                        fail_margin_lower=directed(fail_gap, 28),
                        E_lo_lower=directed(el, 50), E_lo_upper=directed(eh, 50, True),
                        E_hi_lower=directed(fl, 50), E_hi_upper=directed(fh, 50, True),
                        archive_tick_match=(lo, hi) == (int(ref["lo_ticks"]), int(ref["hi_ticks"])),
                        archive_E_directions_hold=inclusion))
    return rows
