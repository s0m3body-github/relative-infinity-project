"""An independent rational proof of the two derivative signs, Python 3.10+."""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial


@dataclass(frozen=True)
class Box:
    lo: Q
    hi: Q = None

    def __post_init__(self):
        if self.hi is None:
            object.__setattr__(self, "hi", self.lo)
        if self.lo > self.hi:
            raise ValueError("empty interval")

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        y = other if isinstance(other, Box) else Box(other)
        return Box(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        y = other if isinstance(other, Box) else Box(other)
        products = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return Box(min(products), max(products))

    __rmul__ = __mul__


def enclose(x, scale=10**14):
    """Bound denominator growth by rounding outwards at selected steps."""
    return Box(Q(x*scale//1, scale), Q(-((-x)*scale//1), scale))


def atan_inverse(q):
    # Alternating lower and upper sums.
    v = sum(Q((-1)**n, (2*n+1)*q**(2*n+1)) for n in range(12))
    return Box(v, v+Q(1, 25*q**25))


def rounded(x):
    return Box(enclose(x.lo).lo, enclose(x.hi).hi)


PI = rounded(16*atan_inverse(5)-4*atan_inverse(239))


def trig(x, shift):
    # sin and cos on [0,pi/2]. The series tail alternates after eleven terms.
    v = sum((-1)**n*x**(2*n+shift)/factorial(2*n+shift) for n in range(11))
    return rounded(Box(v-x**(22+shift)/factorial(22+shift), v))


def angle(i, j, count):
    if not 0 <= i <= j <= count or not count:
        raise ValueError("outside the positive-frequency branch")
    a = PI*Box(Q(i, 2*count), Q(j, 2*count))
    # Take the hull of the endpoint series, including uncertainty in pi.
    def endpoint(k, shift):
        x = PI*Q(k, 2*count)
        return trig(x.lo, shift)+Box(x.lo-x.hi, x.hi-x.lo)
    s = Box(max(0, endpoint(i, 1).lo), min(1, endpoint(j, 1).hi))
    w = Box(max(0, endpoint(j, 0).lo), min(1, endpoint(i, 0).hi))
    return a, s, w


@lru_cache(None)
def polynomial(h, j, order):
    """Integrate the polynomial for R in the proof, exactly in y, leaving w."""
    def weight(n):
        return Q(factorial(j), (n+h)**(j+1))

    p = [weight(1)]+[Q(0)]*(order+1)
    for i in range(order):
        # Integrate the geometric sum for 1/(1+x) twice from zero.
        m = i+2
        c = sum(Q(2*(-2)**i*comb(n, i)*3**(n-i), 5**(n+1)) for n in range(i, order))
        c /= m*(m-1)
        for k in range(m+1):
            p[k] += c*comb(m, k)*2**k*weight(2*m-k-1)
    return p


def moments(h, j, w, order):
    # R and its w derivative are increasing on [0,1], so evaluate at the ends.
    def at(x):
        y = dy = Q(0)
        for c in reversed(polynomial(h, j, order)):
            y, dy = y*x+c, dy*x+y
        return y, dy

    left, right = at(w.lo), at(w.hi)
    unit = Q(3, 5)**order * Q(factorial(j), (h+1)**(j+1))
    return [rounded(Box(l-c*unit, r+c*unit))
            for l, r, c in zip(left, right, (Q(9, 2), 6))]


def margins(i, j, count, order):
    a, s, w = angle(i, j, count)
    a2, pi2 = a*a, PI*PI
    P = pi2*Q(1, 3)-a2
    N = w*P+2*a*s
    dN = s*(2-P)
    p = (15*a2*a2-30*pi2*a2+7*pi2*pi2)*Q(1, 360)
    dp = a*(a2-pi2)*Q(1, 6)
    H = 3*w*p-s*dp
    dH = 2*w*dp-s*(3*p+a2*Q(1, 2)-pi2*Q(1, 6))
    F = 12+52*w*w+3*w+2*w*N
    dF = -(104*w+3)*s+2*(w*dN-s*N)
    for h, row in enumerate((((2*s*s, 4*s*w), (2, 0), (w*w, -2*s*w)),
                             ((2*w, -2*s), (4*w, -4*s)))):
        for power, (v, dv) in enumerate(row):
            integral, dw = moments(h, power, w, order)
            F += v*integral
            dF += dv*integral-v*s*dw
    G = F-4*s*s*H
    dG = dF-8*s*w*H-4*s*s*dH
    return (H*(2*w*N+s*dN)-s*N*dH, G*(4*w*N+s*dN)-s*N*dG)


def prove(start, stop, count=64, order=24):
    """Report a lower bound rounded down to 1/1000 for every closed cell."""
    if not 0 <= start < stop <= count or order < 1:
        raise ValueError("invalid cover")
    cells = {}
    flags = []
    for i in range(start, stop):
        row = [int(x.lo*1000//1) for x in margins(i, i+1, count, order)]
        cells[str(i)] = row
        if min(row) <= 0:
            flags.append(i)
    return dict(order=order, count=count, thousandths=cells, flags=flags)


if __name__ == "__main__":
    report = prove(0, 64)
    print(report)
    if report["flags"]:
        raise SystemExit("sign undecided")
