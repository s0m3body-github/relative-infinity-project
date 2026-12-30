"""Controlled changes in a calibration, one latch and a separated pair of wires."""
from collections import Counter
from itertools import product
from math import sqrt

BITS = (0, 1)
MODES = ("ideal", "partial", "partial_ns", "local", "erase", "unmarked", "one_leak", "shadow",
         "side_copy", "source_leak", "ordered", "shared_flip")
PARTS = [str(i) for i in range(32)]


def slope(table):
    # Four times the coefficient of three-input parity.
    return 4 - (table ^ 150).bit_count()


def direct(table, a):
    signed = 0
    for p, c, j in product(BITS, repeat=3):
        value = (table >> (4*p + 2*c + (a ^ j))) & 1
        signed += (-1)**(p ^ c ^ j ^ value)
    return signed // 2


def caps(u, v, right):
    """Integer units (4 Q)^2, 4 NS, 4 local. Right counts responsive settings."""
    if right == 2:
        return 4*(u*u+v*v), 2*(abs(u)+abs(v)), 2*max(abs(u), abs(v))
    s = (abs(u)+abs(v))*right
    return s*s, s, s


def survey(part):
    histogram = Counter()
    best = [0, 0, 0]
    complete = 0
    for a0 in range(int(part)*8, int(part)*8+8):
        for a1 in range(256):
            u, v = slope(a0), slope(a1)
            for b0, b1 in product(range(4), repeat=2):
                count = int(b0 in (1, 2))+int(b1 in (1, 2))
                values = caps(u, v, count)
                histogram[str(values[0])] += 1
                if count == 2 and abs(u*v) == 16:
                    complete += 1
                else:
                    best = list(map(max, best, values))
                if values[2] > 8:
                    raise ArithmeticError("local edge")
    return dict(incomplete=best, full=complete, squares=dict(histogram))


def floor(score, leak=0., ns=False):
    """Lower bound on full-table conditional variance, in units of a fair bit's variance."""
    if not 0 <= leak <= 1:
        raise ValueError(leak)
    edge, top = (3.5, 4) if ns else (2.5, sqrt(8))
    return max(0., (score-4*leak-(1-leak)*edge)/(top-edge))


def pair(mode, x, y):
    if mode == "partial_ns":
        for a in BITS:
            yield a, a ^ (x & y), .5
    elif mode == "local":
        yield 0, 0, 1.
    elif mode == "ordered":
        # Explicit extra channel. B reads X, both use prewritten fair sign and error.
        for seed, error in product(BITS, repeat=2):
            yield seed, seed ^ (x & y) ^ error, (1+(-1)**error/sqrt(2))/4
    else:
        corr = ((.8, .6)[x] if mode == "partial" else 1/sqrt(2)) * (-1)**(x*y)
        for a, b in product(BITS, repeat=2):
            yield a, b, (1+(-1)**(a ^ b)*corr)/4


def exchange(mode):
    """Direct sum, including the observed tags and the physical sign at each reader."""
    if mode not in MODES:
        raise ValueError(mode)
    total = mass = 0.
    for x, y, p, c, j, k in product(BITS, repeat=6):
        for a, b, weight in pair(mode, x, y):
            memory = p ^ c
            wire = a ^ j
            left, right = memory ^ wire, b ^ k
            if mode in ("partial", "partial_ns") and x and (p, c, wire) == (0, 0, 0):
                left ^= 1
            if mode == "erase":
                left = wire
            if mode == "unmarked":
                left = memory ^ a
            if mode in ("shadow", "one_leak", "source_leak"):
                # The replacement uses the matched pair, independent of the intended source.
                left = a ^ (j if mode != "shadow" else 0)
                if mode == "source_leak":
                    left ^= p ^ c
            if mode == "side_copy":
                backup = memory
                memory = 0
                left = backup ^ wire
            if mode == "shared_flip":
                # Both orientations give the same product. Compare the reversed component.
                left ^= 1
                right ^= 1
            total += weight*(-1)**(left ^ right ^ p ^ c ^ j ^ k ^ (x & y))/16
            mass += weight/64
    if abs(mass-1) > 1e-12:
        raise ArithmeticError("pair")
    return total


def review(rows):
    hist = Counter()
    for r in rows.values():
        hist.update(r["squares"])
    full = sum(r["full"] for r in rows.values())
    top = list(map(max, zip(*(r["incomplete"] for r in rows.values()))))
    if full != 16 or sum(hist.values()) != 2**20 or top != [100, 14, 8]:
        raise ArithmeticError((full, top))
    return dict(programs=sum(hist.values()), full=full, incomplete=top, squares=dict(hist),
                scores={s: exchange(s) for s in MODES})
