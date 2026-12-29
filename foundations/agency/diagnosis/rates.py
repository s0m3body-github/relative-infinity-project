"""Unknown rates. Propagate a local parity cell and, separately, enumerate the raw words."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations

from ..calibration.reset import B as LIVE, HALF, readings
from ..reliance.channel import EVENT
from .copy import channels, sensor

# Time of each write. Equal times are independent writes of one raw contact.
FOUR = (0, 1, 2, 3)
ARMS = ((0, 0), (0, 1), (0, 2), FOUR)
LETTERS = "CMJD"
HALVES = ["".join(w) for n in (1, 2) for w in combinations(LETTERS, n)]


@lru_cache(None)
def emission(sign, r, u, copies, preset=False, common=F(1)):
    """Marginalize the temporary sign reset, raw outcome and optional upstream refresh."""
    raw = sensor("full", 0, preset)
    if "".join(x for x, _ in readings("full", 0, preset)) != LETTERS:
        raise ArithmeticError("alphabet")
    fixed, fair = raw[sign], raw[2]
    interim = tuple(r*x+(1-r)*y for x, y in zip(fixed, fair))
    at_fork = tuple(common*x+(1-common)*y for x, y in zip(interim, fair))
    return channels(at_fork, fair, u, copies, F(0))[0]


def bit_change(word, bit):
    return sum(LETTERS[k] in bit for k in word) % 2


def observation(world, times, bit, error=F(0), preset=False):
    """Output mass per birth, live final cell zero and one. Idle and test risks both count."""
    a, d, r, u = world
    state = {(retention, sign, 0): EVENT*weight/2
             for retention, weight in ((d, a), (None, 1-a)) for sign in (0, 1)}
    for t in range(4):
        count = times.count(t)
        out = defaultdict(F)
        for (rate, sign, cell), mass in state.items():
            same = (1+(rate or 0))*HALF
            # A duplicate is read in the same slot. A write to the parity cell follows each copy.
            odds = (1-(1-2*error)**count)/2
            results = emission(sign, r, u, count, preset) if count else {(): F(1)}
            for record, weight in results.items():
                target = cell ^ bit_change(record, bit)
                for drift, q in enumerate((same, 1-same)):
                    for flip, w in enumerate((1-odds, odds)):
                        out[rate, sign ^ drift, target ^ flip] += mass*LIVE*weight*q*w
        state = out
    masses = tuple(sum(v for (_, _, k), v in state.items() if k == i) for i in (0, 1))
    if sum(masses) != EVENT*LIVE**4:
        raise ArithmeticError("survival")
    return masses


def reports(world, bit, preset=False):
    def mean(t):
        pos, neg = observation(world, t, bit, preset=preset)
        return (pos-neg)/(pos+neg)
    return tuple(map(mean, ARMS))


def calibration(bit):
    plus, minus = [sum(v*(1-2*(l in bit)) for l, v in zip(LETTERS, row))
                   for row in sensor("full", 0)[:2]]
    return (plus+minus)/2, (plus-minus)/2


def infer(bit, means):
    """Input is four binary report means and the public ideal contrast table only."""
    a, b = calibration(bit)
    same, near, far, four = means
    store = (same-a*a)/(1-a*a)
    result = dict(store=store, values=None, valid=False)
    if not b or not store:
        return result
    c = (near-a*a)/(b*b)
    f = (far-a*a)/(b*b)
    if c == 0 or f == 0:
        return result
    lag = f*f/c
    w = (four-a**4-a*a*b*b*(3*c+2*f+lag))/b**4
    if w == 0:
        return result
    params = c*c/w, f/c, w/(f*store), store
    return dict(values=params, valid=all(0 < x <= 1 for x in params), store=store,
                third=a*a+b*b*lag, moment=w)


def mixture(world, bit):
    """Check a reserved lag against a mixture of two distinct persistent retentions."""
    a, d, r, u = world
    slow = a, d/2, r, u
    prediction = infer(bit, [(x+y)/2 for x, y in zip(reports(world, bit), reports(slow, bit))])
    if not prediction["values"]:
        raise ArithmeticError("singular challenge")
    def check(w):
        p, q = observation(w, (0, 3), bit)
        return (p-q)/(p+q)
    prediction["residual"] = (check(world)+check(slow))/2-prediction["third"]
    return prediction


def words(world, times, common=F(1)):
    """Enumerate the complete surviving transcripts with a hidden two-sign filter."""
    a, d, r, u = world
    result = defaultdict(F)
    for weight, persistence in ((a, d), (1-a, 0)):
        rows = {(): (weight/2, weight/2)}
        last = 0
        for time in sorted(set(times)):
            same = (1+persistence**(time-last))*HALF
            x, y = [emission(s, r, u, times.count(time), True, common) for s in (0, 1)]
            new = {}
            for key, (plus, minus) in rows.items():
                lo = same*plus+(1-same)*minus
                hi = same*minus+(1-same)*plus
                for tails in x:
                    new[key+tails] = (lo*x[tails], hi*y[tails])
            rows, last = new, time
        for key, (positive, negative) in rows.items():
            result[key] += positive+negative
    if sum(result.values()) != 1:
        raise ArithmeticError("transcripts")
    return result


def alias(world):
    a, d, r, u = world
    first = a, d, r/2, u
    second = a/4, d, r, u
    if words(first, (0, 0, 1, 2)) != words(second, (0, 0, 1, 2)):
        raise ArithmeticError("three distinct contacts")
    x, y = words(first, FOUR), words(second, FOUR)
    if x != words((a, d, r, u/2), FOUR):
        raise ArithmeticError("single writes")
    if words(first, (0, 0, 1, 2)) != words(world, (0, 0, 1, 2), HALF):
        raise ArithmeticError("upstream")
    distance = sum(abs(y[k]-v) for k, v in x.items())/2
    parity = {}
    for bit in HALVES:
        parity[bit] = sum(y[k]-x[k] for k in x if not bit_change(k, bit))
        reported = observation(second, FOUR, bit)[0]-observation(first, FOUR, bit)[0]
        if reported != EVENT*LIVE**4*parity[bit]:
            raise ArithmeticError("cell")
    noisy = {}
    for e in (F(0), F(1, 100), F(1, 4), HALF):
        gain = observation(second, FOUR, "D", e)[0]-observation(first, FOUR, "D", e)[0]
        noisy[str(e)] = gain/(EVENT*LIVE**4)
        if noisy[str(e)] != distance*(1-2*e)**4:
            raise ArithmeticError("report error")
    return dict(distance=distance, parity=parity, noisy=noisy,
                accuracy=(1+distance)/2, extra_per_birth=EVENT*LIVE**4*distance/2)
