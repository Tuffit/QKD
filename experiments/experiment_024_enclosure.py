"""Integer enclosures for Experiment 024. No floating point in certificate decisions."""
from fractions import Fraction
from functools import lru_cache
from math import factorial, isqrt

S = 1 << 192                    # amplitude and integral denominator
T = 1 << 40                     # time denominator
ORDER = 36
METHODS = ("general", "factorial", "integral", "parity", "source", "passive")


def up(x, y):
    return -((-x) // y)


def pi_bounds():
    def atan_inv(n):
        terms = [Fraction((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(51)]
        return sum(terms[:-1]), sum(terms)
    a, b = atan_inv(5)
    c, d = atan_inv(239)
    return 16*a-4*d, 16*b-4*c


PI_LO, PI_HI = pi_bounds()


def coupling(length, j):
    """Exactly saturate g_max=1, including the odd diagnostic length."""
    return isqrt(j*(length-j)*S*S // (4*(length**2//4)))


def polynomial_range(c, a, b):
    """Enclose p([a/T,b/T]) in units 1/S. Arguments are nonnegative."""
    lo = hi = c[-1]
    for v in reversed(c[:-1]):
        lo = v + lo*(a if lo >= 0 else b)//T
        hi = v + up(hi*(b if hi >= 0 else a), T)
    return lo, hi


def primitive(c, x):
    lo = hi = 0
    for k in range(len(c), 0, -1):
        lo = (lo + c[k-1]//k)*x//T
        hi = up((hi + up(c[k-1], k))*x, T)
    return lo, hi


def absolute_integral(c, a, b):
    """Bound the polynomial alone, even at a root. Return split count as well."""
    lo, hi = polynomial_range(c, a, b)
    if lo >= 0 or hi <= 0:
        al, ah = primitive(c, a)
        bl, bh = primitive(c, b)
        l, h = (bl-ah, bh-al) if lo >= 0 else (al-bh, ah-bl)
        return max(0, l), h, 0
    area = up(max(-lo, hi)*(b-a), T)
    if b-a <= 1 or area <= S//10**31:
        return 0, area, 0
    m = (a+b)//2
    l, h, n = absolute_integral(c, a, m)
    u, v, r = absolute_integral(c, m, b)
    return l+u, h+v, n+r+1


class Cut:
    """Real skew generator after removing (-i)^k on protected cell k+1."""
    def __init__(self, length, steps, order=ORDER):
        if length < 2 or order < 1:
            raise ValueError("Invalid chain length or Taylor order")
        self.length = length
        d = length-1
        self.edge = coupling(length, d)
        edges = [0] + [coupling(length, j) for j in range(1, d)] + [0]
        self.local = (4+isqrt(d-1)+1)*order*(order+1)//2 + up(2*S, factorial(order+1))
        self.poly = []
        self.states = [(S*int(d == 1), 0)]
        self.prefix = [(0, 0)]
        self.splits = []
        x = [S] + [0]*(d-1)
        for step in range(steps):
            if sum(v*v for v in x) > 4*S*S:
                raise ArithmeticError("Taylor center norm exceeds two")
            state = x.copy()
            column = [x[-1]]
            for k in range(1, order+1):
                x.append(0)
                x = [(edges[i]*x[i-1]-edges[i+1]*x[i+1])//(k*S) for i in range(d)]
                column.append(x[-1])
                state = [a+b for a, b in zip(state, x)]
            x = state
            self.poly.append(column)
            self.states.append((x[-1], (step+1)*self.local))
            lo, hi, n = self.partial(step, T)
            self.prefix.append((lo, hi))
            self.splits.append(n)

    def partial(self, step, ticks):
        a, b = self.prefix[step]
        if ticks == 0:
            return a, b, 0
        l, h, n = absolute_integral(self.poly[step], 0, ticks)
        r = up((step+1)*self.local*ticks, T)
        return a+max(0, l-r), b+h+r, n

    def energy(self, ticks):
        """E_L enclosure in units 1/S (dimensionless interaction integral)."""
        if not 0 <= ticks <= T*len(self.poly):
            raise ValueError("Outside propagated interval")
        a, b, _ = self.partial(*divmod(ticks, T))
        return a*self.edge//S, up(b*(self.edge+1), S)


def coshm1(z):
    """cosh(z/S)-1, nonnegative argument no larger than one."""
    if not 0 <= z <= S:
        raise ValueError("Outside tail bound")
    low = high = S
    a = b = 0
    for k in range(2, 43, 2):
        denom = S*S*k*(k-1)
        low = low*z*z//denom
        high = up(high*z*z, denom)
        if k == 42:
            return a, b+2*high
        a += low
        b += high


def power(x, n, upper):
    """Directed fixed point power for nonnegative x/S."""
    y = S
    rounding = S-1 if upper else 0
    while n:
        if n & 1:
            y = (y*x+rounding)//S
        x = (x*x+rounding)//S
        n //= 2
    return y


def sine(x):
    """Enclose sin(x/S) on [0,2] by alternating partial sums."""
    if not 0 <= x <= 2*S:
        raise ValueError("Outside sine expansion")
    a = b = lo = hi = x
    for k in range(3, 56, 2):
        den = S*S*(k-1)*k
        lo, hi = lo*x*x//den, up(hi*x*x, den)
        if k == 55:  # negative term, previous sum was upper
            return max(0, a-hi), min(S, b)
        if k % 4 == 3:
            a -= hi
            b -= lo
        else:
            a += lo
            b += hi


@lru_cache(maxsize=32768)
def transfer(length, ticks):
    if length % 2 or 2*ticks >= PI_LO*length*T:
        raise ValueError("Requires even L before mirror")
    q, r = divmod(ticks*S, T*length)
    return (power(sine(q)[0], 2*(length-1), False),
            power(sine(q+bool(r))[1], 2*(length-1), True))


def compare(method, cut, m, eps, ticks):
    """Return -1 for certified <= target, +1 for certified >, zero if unresolved."""
    length = cut.length
    if method in ("general", "factorial"):
        c, f = (1, 4) if method == "general" else (2, 1)
        p = c*m*(ticks*f)**(length-1)*eps.denominator
        q = (length*T)**(length-1)*eps.numerator
        return -1 if p <= q else 1
    if method == "passive":
        a, b = transfer(length, ticks)
        lo, hi = S-power(S-a, m, True), S-power(S-b, m, False)
    else:
        a, b = cut.energy(ticks)
        if method == "integral":
            lo, hi = 2*m*a, 2*m*b
        elif method == "source":
            lo, hi = 4*m*a*a//S, up(4*m*b*b, S)
        elif method == "parity":
            if 4*b > S:
                if 8*m*a*a*eps.denominator > eps.numerator*S*S:
                    return 1
                raise ArithmeticError("Need a larger cosh interval")
            lo, hi = m*coshm1(4*a)[0], m*coshm1(4*b)[1]
        else:
            raise ValueError(method)
    target = S*eps.numerator
    return -1 if hi*eps.denominator <= target else int(lo*eps.denominator > target)


def bracket(method, cut, m, eps):
    """Isolate the first crossing on a dyadic grid, with certified endpoint tests."""
    if cut.length % 2 or not 0 < eps < 1 or m < 1:
        raise ValueError("Sweep uses even lengths and positive parameters")
    lo, hi = 0, int(PI_LO*cut.length*T/2)-1
    check = lambda n: compare(method, cut, m, eps, n)
    if check(lo) != -1 or check(hi) != 1:
        raise ArithmeticError("Threshold outside search interval")
    while hi-lo > 1:
        mid = (lo+hi)//2
        decision = check(mid)
        if decision < 0:
            lo = mid
        elif decision > 0:
            hi = mid
        else:
            if check(mid-1) != -1 or check(mid+1) != 1:
                raise ArithmeticError("Increase enclosure precision")
            return mid-1, mid+1
    return lo, hi


def coverage(length, lo, hi):
    """Outward percentage endpoints serialized as exact decimals."""
    scale = 10**14
    def fmt(n):
        return f"{n//scale}.{n%scale:014d}"
    a = Fraction(200*lo*scale, T*length)/PI_HI
    b = Fraction(200*hi*scale, T*length)/PI_LO
    return fmt(int(a)), fmt(-(-b.numerator//b.denominator))
