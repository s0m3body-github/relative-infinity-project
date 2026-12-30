"""Partial calibration and a certificate that allows adaptive writers."""
from fractions import Fraction as F
from math import comb

from ..finite.blind import base, observed, minimum, TARGET

E = F(1, 100)
M = 25
RATES = dict(eighth=F(1, 8), fifth=F(1, 5), quarter=F(1, 4), third=F(1, 3), half=F(1, 2))
LENGTHS = (16, 24, 28, 32, 36, 40, 48)
TOLS = (F(0), F(1, 100), F(1, 10), F(1, 5), F(1, 4))
REGIMES = ("four", "three_plus", "histogram", "conditional")
PARTS = [f"{rate}-{n}" for n in LENGTHS for rate in RATES]


def previous_floor():
    return minimum(E, 32, TARGET)


def counter(n):
    # Three inclusions come only from the all-fault atom.
    full = E**3
    pair = comb(n, 2)*(E**2-full)
    one = n*(E-full)-2*pair
    law = {n: full, 2: pair, 1: one, 0: 1-one-pair-full}
    if min(law.values()) < 0:
        raise ArithmeticError("outside range")
    return law


def commanded(n, r):
    # Trigger on three through n-1 actual discrepancies.
    prob = F(0)
    for k, w in counter(n).items():
        prob += w*sum(comb(n-k, j-k)*r**(j-k)*(1-r)**(n-j) for j in range(max(k, 3), n))
    return observed(prob, M)


def envelope(n, r, j):
    return sum(comb(n-j, i-j)*r**i*(1-r)**(n-i) for i in range(j, 4))


def direct(n, r, j):
    return sum(r**i*(1-r)**(n-i) for x in range(1 << n)
               if (i := x.bit_count()) <= 3 and x & ((1 << j)-1) == (1 << j)-1)


def bound(regime, n, r, tol, target=TARGET):
    # Tolerance covers nonempty inclusion events, and the indicated count cells.
    # Conditional mode uses a tolerance on each joint word with <=3 faults.
    low = [E**j*((1-tol if j else 1)-(n-j)*E*(1+tol)) for j in range(4)]
    deficit = F(0)
    if regime in ("three_plus", "histogram"):
        # Use the nominal triple weight for the slope. Only the missing-mass
        # allowance uses the tolerance-inflated ceiling. Both relax monotonically.
        low[3] = E**3
        deficit = comb(n, 3)*(E**3*(1+tol)-E**3*(1-E)**(n-3)*(1-tol))
        if regime == "histogram":
            low[0] = (1-E)**n*(1-tol)
    elif regime == "conditional":
        low = [E**j*(1-E)**(n-j)*(1-tol) for j in range(4)]
    elif regime != "four":
        raise ValueError(regime)
    if min(low) <= 0:
        return F(0)
    need = envelope(n, r, 0)-(1-target)/low[0]
    if need <= 0:
        return F(0)
    ratio = max(envelope(n, r, j)/low[j] for j in range(4))
    return max(F(0), need/ratio-deficit)


def adaptive(r):
    # On a fault-free path, a fixed writer and device seed induce a binary
    # attempt tree indexed by all preceding discrepancies. Try all depth-four trees.
    a, b = r.numerator, r.denominator
    weights = [(a**w.bit_count())*((b-a)**(4-w.bit_count())) for w in range(15)]
    upper = [int(envelope(4, r, i.bit_count())*b**4) for i in range(15)]
    for tree in range(1 << 15):
        totals = [0]*15
        for gates, mass in enumerate(weights):
            state = 0
            for i in range(4):
                if (gates >> i) & (tree >> ((1 << i)-1+state)) & 1:
                    state |= 1 << i
            totals[state] += mass
        if any(x > y for x, y in zip(totals, upper)):
            raise ArithmeticError("opportunity envelope")
    return True


def trial(part):
    rate, length = part.split("-")
    n, r = int(length), RATES[rate]
    q = commanded(n, r)
    table = {}
    for regime in REGIMES:
        curve = [bound(regime, n, r, t) for t in TOLS]
        if curve != sorted(curve, reverse=True):
            raise ArithmeticError("tolerance order")
        table[regime] = [float(p) for p in curve]
    return dict(triple_active=float(q), triple_target=q >= TARGET, lower=table)


def review(rows):
    key = "quarter-32"
    central = rows[key]
    if not central["triple_target"] or min(v[0] for v in central["lower"].values()) <= base(M):
        raise ArithmeticError("forecast")
    exact = {name: str(bound(name, 32, RATES["quarter"], F(0))) for name in REGIMES}
    return dict(fixed=float(base(M)), previous=float(previous_floor()), tolerance=list(map(str, TOLS)),
                exact=exact, triple_count={str(k): str(v) for k, v in counter(32).items()})
