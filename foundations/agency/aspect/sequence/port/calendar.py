"""Same number of deliveries and same per-slot marginal, different timing."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import json
from math import factorial

from . import wire as w

A = F(1, 8)
SMALL = ((2, 1), (2, 4), (2, 8), (3, 3), (3, 4), (4, 2), (4, 3))
SIZES = {3: (1, 3, 5, 9, 15), 4: (1, 3, 5, 9, 15), 5: (1, 3, 5, 9)}
PARTS = [f"all-{l}-{k}" for l, k in SMALL]+[f"run-{l}-{n}" for l in SIZES for n in SIZES[l]]


def bursts(size, d):
    count = d << (size-1)
    first, fill = [], []
    for j in range(size):
        first.extend([j]*(d << j))
        fill.extend([j]*(count-(d << j)))
    return tuple(first+fill)


def excursions(seq, size):
    out, counts = [0]*size, [0]*size
    for t, label in enumerate(seq, 1):
        counts[label] += 1
        out[label] = max(out[label], 2*counts[label]-t)
    return out


def search(size, per_label):
    """Enumerate all labelled balanced schedules, including relabellings."""
    counts = [per_label]*size
    seq = []
    hist = Counter()

    def extend():
        if len(seq) == size*per_label:
            hist[min(excursions(seq, size))] += 1
            return
        for j in range(size):
            if counts[j]:
                counts[j] -= 1
                seq.append(j)
                extend()
                seq.pop()
                counts[j] += 1

    extend()
    if sum(hist.values()) != factorial(size*per_label)//factorial(per_label)**size:
        raise ArithmeticError("missing labelled schedules")
    return dict(calendars=sum(hist.values()), margin=max(hist), histogram={str(k): v for k, v in hist.items()})


def exact(n, schedule):
    law = w.start(A, n)
    for r in schedule:
        law = w.move(law, A, r, -1)
    return w.score(A, n, n, w.mean(law, A))


def guarantee(n):
    return w.score(A, n, n, 2*w.z(A, -n)-1)


@lru_cache(None)
def kernel(s, rate):
    p = (1-rate)*w.prob(A, s)
    return p.numerator, p.denominator


def bound(n, schedule, bits):
    # Integer masses on a 2^-bits grid. Charge one unit for each rounded branch.
    scale = 1 << bits
    law = {i: int(scale*v) for i, v in w.start(A, n).items()}
    error = scale-sum(law.values())
    for rate in schedule:
        if rate == 1:
            law = {s-1: v for s, v in law.items()}
            continue
        nxt = Counter()
        for s, mass in law.items():
            top, bottom = kernel(s, rate)
            high, rem = divmod(mass*top, bottom)
            error += bool(rem)
            if high:
                nxt[s+1] += high
            if mass != high:
                nxt[s-1] += mass-high
        law = nxt
    expected = 0
    for s, mass in law.items():
        z = w.z(A, s)
        val, rem = divmod(mass*z.numerator, z.denominator)
        expected += val
        error += bool(rem)
    acc = w.score(A, n, n, F(2*expected, scale)-1)
    return acc, F(error, scale)


def read(n, schedule):
    estimate, error = bound(n, schedule, 144)
    small, eps = bound(n, schedule, 80)
    if abs(estimate-small) > error+eps or eps >= F(1, 10**14):
        raise ArithmeticError("resolution failure")
    if len(schedule) <= 24 and abs(estimate-exact(n, schedule)) > error:
        raise ArithmeticError("exact check")
    return estimate, error


def record(x, error):
    scale = 10**15
    return dict(accuracy=float(x), lower=((x-error)*scale)//1, upper=-((error-x)*scale//1))


def evaluate(size, n):
    packed = bursts(size, 2*n)
    k = len(packed)
    slots = k//size
    out = {}
    for mode, seq in (("regular", tuple(range(size))*slots),
                      ("equal", tuple(i for i in range(size) for _ in range(slots))),
                      ("packed", packed)):
        values, errors = [], []
        for j in range(size):
            received = tuple(int(i == j) for i in seq)
            if sum(received) != slots:
                raise ArithmeticError("wrong delivery budget")
            x, e = read(n, received)
            if mode == "packed" and x+e < guarantee(n):
                raise ArithmeticError("failed phase")
            values.append(x)
            errors.append(e)
        out[mode] = dict(**record(sum(values)/size, sum(errors)/size),
                         by_phase=list(map(float, values)), margins=excursions(seq, size))
    out["independent"] = record(*read(n, (F(1, size),)*k))
    full = w.score(A, n, n, sum(p*(2*w.z(A, s-k)-1) for s, p in w.start(A, n).items()))
    out["latched"] = record(w.HALF+(full-w.HALF)/size, F(0))
    return dict(n=n, slots=k, accepted=slots, probes=k+2*n, display_only=str(w.HALF),
                floor=str(guarantee(n)), floor_value=float(guarantee(n)), **out)


def trial(part):
    mode, size, n = part.split("-")
    if mode == "all":
        return search(int(size), int(n))
    return evaluate(int(size), int(n))


if __name__ == "__main__":
    print(json.dumps({k: trial(k) for k in PARTS}, indent=2))
