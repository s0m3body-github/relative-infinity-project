"""Exact controls for messages that preserve the entire ordinary law."""
from fractions import Fraction as F
from itertools import product
from math import comb

B = F(7, 8)
HALF = F(1, 2)
RATES = dict(zero=F(0), eighth=F(1, 8), quarter=F(1, 4), edge=F(3, 7), half=HALF, perfect=F(1))
GROUPS = ("two", "three", "four0", "four1", "four2", "four3", "physical")
PARTS = [group+"-"+rate for rate in RATES for group in GROUPS]
# Encode by (type, emission), decode by (symbol, incoming sign). Signs are bits.
STRAIGHT = (0, 0, 1, 1), (0, 0, 1, 1)
CROSSED = (0, 1, 1, 0), (0, 1, 1, 0)
THREE = (0, 1, 2, 0), (0, 1, 0, 0, 1, 1)
READ = 9


def tables(size):
    for enc in product(range(size), repeat=4):
        if enc[0] == enc[2] or enc[1] == enc[3]:
            continue
        fixed = {2*u+i%2: i//2 for i, u in enumerate(enc)}
        for free in product((0, 1), repeat=2*size-len(fixed)):
            values = iter(free)
            yield enc, tuple(fixed[i] if i in fixed else next(values) for i in range(2*size))


def kernel(machine, r):
    enc, dec = machine
    scale = 8*r.denominator
    bypass = scale-8*r.numerator
    rows = {0: (0, scale)}
    for intent, w in ((-1, 0), (1, 1)):
        rows[intent] = tuple(bypass*t+r.numerator*sum(
            (7 if y == t else 1)*dec[2*enc[2*t+y]+w] for y in (0, 1)) for t in (0, 1))
    return rows, scale


def propagate(machine, r, signs):
    rows, scale = kernel(machine, r)
    x, total = 1, 2
    for cmd in signs:
        u, v = rows[cmd]
        x = (total-x)*u+x*v
        total *= scale
    return F(x, total)


def ceiling(r, n, size):
    if size < 2:
        raise ValueError("the passive law needs at least two symbols")
    if size == 2:
        return HALF+(B-HALF)*(1-(1-r)**n)
    return 1-HALF*(1-B*r)**n


def extremes(machine, r, n):
    # Every word through six, then just the extrema of each affine image.
    rows, scale = kernel(machine, r)
    low = high = 1
    total, paths = 2, [1]
    result = {}
    for j in range(1, n+1):
        outcomes = [(total-x)*u+x*v for u, v in rows.values() for x in (low, high)]
        low, high = min(outcomes), max(outcomes)
        if j <= 6:
            paths = [(total-x)*u+x*v for x in paths for u, v in rows.values()]
            if min(paths) != low or max(paths) != high:
                raise ArithmeticError("affine hull")
        total *= scale
        if j <= 6 or j == n:
            result[j] = HALF+F(high-low, 2*total)
    return result


def error(m):
    if m < 1 or m % 2 == 0:
        raise ValueError("odd block")
    return sum(F(comb(m, i)*7**i, 8**m) for i in range(m//2+1))


def observed(value, m):
    e = error(m)
    return (1-e)*value+e*(1-value)


def audit(machine, r, length, m):
    # Average over both fair commands. Count real sign conflicts and type flips.
    rows, denominator = kernel(machine, r)
    flips = changes = score = F(0)
    for cmd in (-1, 1):
        u, v = (F(y, denominator) for y in rows[cmd])
        p = HALF
        for _ in range(length):
            match = p if cmd == 1 else 1-p
            changes += r*((1-match)*B+match*(1-B))/2
            flips += ((1-p)*u+p*(1-v))/2
            p = (1-p)*u+p*v
        score += (p if cmd == 1 else 1-p)/2
    return dict(type=score, read=observed(score, m), changes=changes, flips=flips)


def paths(machine, r, length, m):
    """Independent enumeration including actual bypasses, hits and all readouts."""
    enc, dec = machine
    score = read = changes = flips = F(0)
    for t0, c in product((0, 1), repeat=2):
        for events in product((0, 1), repeat=2*length):
            t, p = t0, F(1, 4)
            count = moved = 0
            for y, hit in zip(events[::2], events[1::2]):
                p *= (r if hit else 1-r)*(B if y == t else 1-B)
                w = c if hit else y
                j = dec[2*enc[2*t+y]+w]
                count += w != y
                moved += j != t
                t = j
            score += p*(t == c)
            changes += p*count
            flips += p*moved
            for word in product((0, 1), repeat=m):
                if word.count(c) > m//2:
                    read += p*F(7**word.count(t), 8**m)
    return dict(type=score, read=read, changes=changes, flips=flips)


def monitor(r, m, blocks, wrong=False):
    # Crossed encoding. m ordinary pilot reports then one opportunity or bypass.
    e = error(m)
    if wrong:
        e = 1-e
    gain, loss = (1-e)*r*B, e*r*(1-B)
    p = HALF
    for _ in range(blocks):
        p = p*(1-loss)+(1-p)*gain
    return p


def trial(part):
    group, key = part.split("-")
    r = RATES[key]
    if group == "physical":
        out = {}
        for label, machine in (("straight", STRAIGHT), ("crossed", CROSSED), ("three", THREE)):
            for length in (1, 6, 32):
                data = audit(machine, r, length, READ)
                if length == 1 and audit(machine, r, 3, 3) != paths(machine, r, 3, 3):
                    raise ArithmeticError("path discrepancy")
                out[f"{label}-{length}"] = {k: str(v) for k, v in data.items()}
        for wrong in (False, True):
            value = monitor(r, READ, 32, wrong)
            out["wrong" if wrong else "monitored"] = dict(type=float(value), read=float(observed(value, READ)))
        return out
    size = 2 if group == "two" else 3 if group == "three" else 4
    top = {}
    count = 0
    for i, machine in enumerate(tables(size)):
        if size == 4 and i % 4 != int(group[-1]):
            continue
        count += 1
        for n, value in extremes(machine, r, 32).items():
            if value > ceiling(r, n, size):
                raise ArithmeticError((machine, r, n, value))
            top[n] = max(top.get(n, HALF), value)
    return dict(tables=count, best={str(n): str(v) for n, v in top.items()})


def review(rows):
    results = {}
    for key, r in RATES.items():
        stats = rows["physical-"+key]
        for size, name in ((2, "two"), (3, "three"), (4, "four")):
            group = [rows[p] for p in PARTS if p.startswith(name) and p.endswith("-"+key)]
            if sum(row["tables"] for row in group) != (size*(size-1))**2*2**(2*size-4):
                raise ArithmeticError("incomplete search")
            for n in (1, 2, 3, 4, 5, 6, 32):
                if max(F(row["best"][str(n)]) for row in group) != ceiling(r, n, size):
                    raise ArithmeticError("bound not attained")
        for size, label in ((2, "crossed"), (3, "three")):
            for n in (1, 6, 32):
                if F(stats[f"{label}-{n}"]["type"]) != ceiling(r, n, size):
                    raise ArithmeticError("physical reader")
        results[key] = {case: {k: float(F(value)) for k, value in row.items()} for case, row in stats.items()}
    return results
