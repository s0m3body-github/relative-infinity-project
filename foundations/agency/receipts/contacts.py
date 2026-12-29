"""Project the two physical visits before scoring either candidate history."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product

H = F(1, 2)
SIGNS = (-1, 1)
RATES = tuple(F(i, 4) for i in range(5))
GRID = {str(i)+str(j)+str(k): (F(i, 8), RATES[j], RATES[k])
        for i in (1, 4, 7) for j, k in combinations(range(5), 2)}


def correlation(p, retain):
    return p*p+p*(1-p)*retain


@lru_cache(None)
def law(p, retain, preset=False):
    """Reliable contact or replacement. The tape version programs both signs in advance."""
    if preset:
        return {(x, y): (1+(x+y)*p+x*y*correlation(p, retain))/4
                for x, y in product(SIGNS, repeat=2)}
    out = defaultdict(F)
    for old, same, draw, coin0, coin1 in product((0, 1), repeat=5):
        new = old if same else draw
        mass = (p if old else 1-p)*(retain if same else 1-retain)*(p if draw else 1-p)/4
        out[1 if old else 2*coin0-1, 1 if new else 2*coin1-1] += mass
    return dict(out)


def score(a, b):
    if sum(a.values()) != 1 or sum(b.values()) != 1:
        raise ArithmeticError("lost population")
    return sum(max(a.get(k, 0), b.get(k, 0)) for k in a.keys() | b.keys())*H


def project(row, fn):
    out = defaultdict(F)
    for word, mass in row.items():
        out[fn(word)] += mass
    return dict(out)


def series(first, second):
    out = defaultdict(F)
    for (x, y), mass in first.items():
        for (u, v), weight in second.items():
            out[x*u, y*v] += mass*weight
    return dict(out)


def fork(first, reply1, reply2):
    out = defaultdict(F)
    for (x, y), mass in first.items():
        for (u, v), w in reply1.items():
            for (s, t), z in reply2.items():
                out[x*u, y*v, x*s, y*t] += mass*w*z
    return dict(out)


def echo(p, f, replies, mode, preset=False):
    forward = law(p, f, preset)
    r, s = (law(p, v, preset) for v in replies)
    if mode == "direct":
        return forward
    if mode in ("single", "duplicate"):
        one = series(forward, r)
        return one if mode == "single" else project(one, lambda t: t+t)
    raw = fork(forward, r, s)
    fn = {"parities": lambda t: (t[0]*t[1], t[2]*t[3]),
          "cross": lambda t: (t[0], t[3]), "fork": lambda t: t}
    return project(raw, fn[mode])


def remote(p, f, reply, preset=False):
    out = defaultdict(F)
    for (x, y), mass in law(p, f, preset).items():
        for (_, z), w in law(p, reply, preset).items():
            out[x*y*z] += mass*w
    return dict(out)


def recover(row):
    x = sum(a*v for (a, b), v in row.items())
    y = sum(b*v for (a, b), v in row.items())
    z = sum(a*b*v for (a, b), v in row.items())
    return x*y/z if z else None


def swap(p, lo, hi, preset=False):
    def records(f, r):
        value = {m: echo(p, f, (r, r), m, preset)
                 for m in ("direct", "single", "duplicate", "fork", "parities", "cross")}
        return dict(value, remote=remote(p, f, r, preset))
    a, b = records(lo, hi), records(hi, lo)
    return {k: score(a[k], b[k]) for k in a}


def audit(p, lo, hi):
    flags = []
    a, b = correlation(p, lo), correlation(p, hi)
    result = swap(p, lo, hi)
    expected = dict(single=H, duplicate=H, direct=H+(b-a)/4, parities=H+(b*b-a*a)/4,
                    cross=H+p*p*(b-a)/4, remote=H+p*(b-a)/4)
    if any(result[k] != target for k, target in expected.items()):
        flags.append("law")
    if result != swap(p, lo, hi, True) or result["fork"] < result["parities"]:
        flags.append("preset")
    # A common return fault can be moved through the fork to the forward path.
    for u, v in product(RATES, repeat=2):
        paths = law(p, u), law(p, v)
        if fork(series(law(p, lo), law(p, hi)), *paths) != fork(
                series(law(p, hi), law(p, lo)), *paths):
            flags.append("common")
        for f in (lo, hi):
            data = echo(p, f, (u, v), "parities")
            if recover(data) != correlation(p, f)**2:
                flags.append("two witnesses")
    return dict(flags=flags, scores=result, correlations=[a, b],
                records=[echo(p, f, (r, r), "fork") for f, r in ((lo, hi), (hi, lo))])
