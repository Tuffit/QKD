"""Exact interval replay of one allowed receiver strategy at a fixed deadline."""
from fractions import Fraction
from math import ceil
from experiments.experiment_024_enclosure import PI_LO, PI_HI, S, T, sine, up


class Box:
    def __init__(self, a, b):
        self.a, self.b = a, b

    def __add__(self, other):
        return Box(self.a+other.a, self.b+other.b)

    def __sub__(self, other):
        return Box(self.a-other.b, self.b-other.a)

    def __mul__(self, other):
        p = [x*y for x in (self.a, self.b) for y in (other.a, other.b)]
        return Box(min(p)//S, up(max(p), S))

    def __pow__(self, k):
        z, base = ONE, self
        while k:
            if k & 1:
                z = z*base
            base = base*base
            k //= 2
        return z


ONE = Box(S, S)
ZERO = Box(0, 0)


def sinbox(a, b):
    if not 0 <= a <= b or ceil(S*b)*2 >= PI_LO*S:
        raise ValueError("Need monotone sine interval")
    return Box(sine(int(S*a))[0], sine(ceil(S*b))[1])


def phase_witness(length, m, ticks, ratio, index):
    """ratio is a Fraction, phase is index*pi/16. Return D endpoints in 1/S."""
    if index not in range(1, 9) or not 0 < ratio < 1:
        raise ValueError("Invalid pulse")
    t = Fraction(ticks, length*T)
    a = sinbox(t, t)**(length-1)
    b = sinbox(ratio*t, ratio*t)**(length-1)
    h = t*(1-ratio)
    c = sinbox(PI_LO/2-h, PI_HI/2-h)**(length-1)
    def angle(k):
        return ONE if k == 8 else sinbox(PI_LO*k/16, PI_HI*k/16)
    x, y = angle(8-index), angle(index)
    re, im = a+b*c*(x-ONE), b*c*y
    q = re*re+im*im
    real = ONE-b*b+b*b*(x*x-y*y)-(re*re-im*im)
    imag = b*b*(x*y+x*y)-(re*im+re*im)
    u, v = ONE, ZERO
    n = m
    while n:
        if n & 1:
            u, v = u*real-v*imag, u*imag+v*real
        real, imag = real*real-imag*imag, real*imag+imag*real
        n //= 2
    click = ONE-(ONE-q)**m
    return click.a+max(0, v.a, -v.b), click.b+max(-v.a, v.b)
