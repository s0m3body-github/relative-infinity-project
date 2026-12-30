"""A device-independent bound within one specified return-channel model."""
from fractions import Fraction as F
from itertools import product
from math import comb

from .cut import B, THREE, error

RATE = F(1, 4)
NOISE = dict(clean=F(0), ppm=F(1, 10**6), milli=F(1, 1000), cent=F(1, 100),
             five=F(1, 20), half=F(1, 2))
BLOCKS = (9, 25, 51, 101, 201)
LENGTHS = (8, 32, 128)
PARTS = [f"{key}-{n}" for n in LENGTHS for key in NOISE]


def masses(e, length):
    high = e+RATE*(1-e)
    for k in range(length, -1, -1):
        yield tuple(comb(length, k)*p**k*(1-p)**(length-k) for p in (e, high))


def maximum(e, length, passive):
    value = F(0)
    for p, q in masses(e, length):
        if p > passive:
            return value+q*passive/p
        value += q
        passive -= p
    return value


def minimum(e, length, target):
    cost = F(0)
    for p, q in masses(e, length):
        if q >= target:
            return cost+p*target/q
        cost += p
        target -= q
    return cost


def reversal(e, length, n, r, early=False):
    # Positive means opposite to the latch. Only reliable emissions adopt the input.
    miss = error(n)
    gain = B*((1-r)*e+r*(1-e if early else 1))
    loss = B*((1-r)*e+r*(e if early else 0))
    p = miss
    for _ in range(length):
        p = (1-p)*gain+p*(1-loss)
    return miss+(1-2*miss)*p


def paths(e, length, r, early):
    """Sum actual delivered signs, their noise, the read block and initial type."""
    enc, dec = THREE

    def visit(t, remaining):
        if not remaining:
            return sum(F(7**word.count(t), 8**3)
                       for word in product((0, 1), repeat=3) if sum(word) >= 2)
        out = F(0)
        for y, hit, fault in product((0, 1), repeat=3):
            p = (B if y == t else 1-B)*(r if hit else 1-r)*(e if fault else 1-e)
            if p:
                w = ((1 if hit else y)^fault) if early else (1 if hit else y^fault)
                out += p*visit(dec[2*enc[2*t+y]+w], remaining-1)
        return out

    return sum(F(7**prefix.count(t), 8**3)*visit(t, length) for t in (0, 1)
               for prefix in product((0, 1), repeat=3) if sum(prefix) <= 1)


def policies(e):
    # Two returns. Strategies may request a matching/opposite sign or abstain.
    checked = 0
    for choices in product((e*(1-RATE), e, e+(1-e)*RATE), repeat=3):
        laws = []
        for u, v, w in ((e, e, e), choices):
            laws.append(((1-u)*(1-v), (1-u)*v, u*(1-w), u*w))
        for mask in product((0, 1), repeat=4):
            p, q = (sum(x*b for x, b in zip(row, mask)) for row in laws)
            if q > maximum(e, 2, p):
                raise ArithmeticError("adaptive violation")
            checked += 1
    return checked


def trial(part):
    key, n = part.split("-")
    e, length = NOISE[key], int(n)
    target = F(99, 100)
    floor = minimum(e, length, target)
    if maximum(e, length, floor) < target:
        raise ArithmeticError("inverse")
    out = {}
    for block in BLOCKS:
        x = error(block)
        fixed = 2*x*(1-x)
        upper = maximum(e, length, fixed)
        passive = reversal(e, length, block, F(0))
        active = reversal(e, length, block, RATE)
        early = reversal(e, length, block, RATE, True)
        if not early <= active <= maximum(e, length, passive) or (upper >= target) != (fixed >= floor):
            raise ArithmeticError("control")
        out[str(block)] = dict(fixed=float(fixed), upper=float(upper), ordinary=float(passive),
                               active=float(active), before=float(early))
    return dict(minimum=float(floor), blocks=out)


def review(rows):
    for length in LENGTHS:
        floors = [rows[f"{key}-{length}"]["minimum"] for key in NOISE]
        if floors != sorted(floors):
            raise ArithmeticError("noise floor order")
        for key in NOISE:
            values = [rows[f"{key}-{length}"]["blocks"][str(n)]["upper"] for n in BLOCKS]
            if values != sorted(values, reverse=True):
                raise ArithmeticError("majority length order")
    return dict(blocks=list(BLOCKS), delivery=str(RATE), noise={k: str(e) for k, e in NOISE.items()})
