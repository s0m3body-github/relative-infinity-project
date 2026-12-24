"""Cross the Heidelberg and Darmstadt lithium resonances with one update cadence."""
from itertools import product
import math
import sys
import unittest

from scipy.optimize import brentq
from rip_queue.science import evidence, verdict
from . import boost

# Reinhardt et al., Nature Physics 3, 864 (2007), doi:10.1038/nphys778.
# Final corrected geometric frequency means, in kHz, one quoted error.
TSR = ((.030, 546466918577, 108), (.064, 546466918493, 98))
CHOICES = (-1, 0, 1)
CAP = .1


def instruments(slow, fast, low, high):
    (v1, a, da), (v2, b, db) = TSR
    q = boost.clocks.lithium("proper", fast*.5)
    sd = math.sqrt((da/a)**2 + (db/b)**2 - slow*(da/a)*(db/b))
    return (dict(y0=math.atanh(v1+.0005*low), y1=math.atanh(v2+.0005*high),
                 observed=1.e9*(b-a)/a, sigma=1.e9*(b/a)*sd),
            dict(y0=0., y1=math.atanh(q["beta"]), observed=q["observed"], sigma=q["sigma"]))


def seconds(x):
    return x*boost.T_UNIT/boost.LI


def zero(q):
    return -(q["y0"]+q["y1"])/2


def factors(q, y):
    return math.sinh(y+q["y0"])**2, math.sinh(y+q["y1"])**2


def shift(q, x, y):
    a, b = factors(q, y)
    delta = x*x*(a-b)/(1-x*x*a)
    return 1.e9*delta/(math.sqrt(1+delta)+1)


def score(q, x, y):
    return boost.measured(q["observed"], shift(q, x, y), q["sigma"])


def edge(q, y):
    a, b = factors(q, y)
    if a == b:
        return CAP
    error = (q["observed"]+math.copysign(2*q["sigma"], a-b))*1.e-9
    step = error*(2+error)
    # Within the phase branch the ratio is monotone in x for fixed y.
    return min(CAP, math.sqrt(step/(a-b+step*a)))


def bound(s, f, sign, radius):
    lo, hi = sorted((zero(s), sign*zero(f)))
    def diff(y):
        return edge(s, y)-edge(f, sign*y)
    crossing = brentq(diff, lo, hi, xtol=2.e-15)
    y = min(radius, max(-radius, crossing))
    x = min(edge(s, y), edge(f, sign*y))
    return dict(y=y, x=x, seconds=seconds(x), slow=score(s, x, y),
                fast=score(f, x, sign*y))


def pair(s, f):
    xs, xf = edge(s, 0.), edge(f, 0.)
    return dict(slow=s, fast=f, stationary_slow_s=seconds(xs), stationary_fast_s=seconds(xf),
                stationary_slow_at_fast=score(s, xf, 0.),
                stationary_fast_at_slow=score(f, xs, 0.),
                cancellations=[zero(s), zero(f)],
                standard=[score(q, 0., 0.) for q in (s, f)],
                matched=bound(s, f, 1, .25), reversed=bound(s, f, -1, .25),
                narrow=bound(s, f, 1, .0015), narrow_reversed=bound(s, f, -1, .0015),
                independent=[score(q, CAP, zero(q)) for q in (s, f)])


def trial(slow, fast):
    return dict(key=[slow, fast], records={f"{lo}/{hi}":pair(*instruments(slow, fast, lo, hi))
                for lo, hi in product(CHOICES, repeat=2)})


def reduce(packets):
    todo = set(product(CHOICES, repeat=2))
    rows = {}
    for p, files in packets:
        a = files["drift.json"]
        key = p["slow"], p["fast"]
        if key not in todo or key != tuple(a["key"]) or len(a["records"]) != 9:
            raise ValueError("unexpected calibration")
        todo.remove(key)
        for tag, record in a["records"].items():
            rows[f"{key[0]}/{key[1]}/{tag}"] = record
    if todo:
        raise ValueError("incomplete")
    ranges = {}
    for k in ("matched", "reversed", "narrow", "narrow_reversed"):
        times = [r[k]["seconds"] for r in rows.values()]
        ranges[k] = [min(times), max(times)]
    return dict(tsr=TSR, limit=CAP, nominal=rows["0/0/0/0"], sensitivity=ranges, records=rows)


if __name__ == "__main__":
    if sys.argv[1] == "reduce":
        from rip_queue.parallel_reductions import parents
        packets, hashes = parents("capacity-drift")
        evidence("readings", dict(reduce(packets), inputs=hashes))
    else:
        from . import test_drift
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_drift)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("active boost")
        evidence("drift", trial(*map(int, sys.argv[1:])))
    verdict("diagnostic")
