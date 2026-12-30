"""An out-of-command test and a wire that matches all pairwise error laws."""
from collections import Counter
from fractions import Fraction as F
from math import comb

from .cut import error
from .noise import RATE, minimum, masses

LENGTHS = (8, 16, 24, 32, 48, 64, 80, 96)
NOISE = dict(milli=F(1, 1000), halfcent=F(1, 200), cent=F(1, 100))
TARGET = F(99, 100)
PARTS = ["threshold"]+[f"{key}-{n}" for n in LENGTHS for key in NOISE]


def base(m):
    miss = error(m)
    return 2*miss*(1-miss)


def design():
    p = minimum(F(1, 100), 32, TARGET)
    lo, hi = 0, 1
    while (1-p)**hi > F(1, 20):
        lo, hi = hi, hi*2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if (1-p)**mid > F(1, 20):
            lo = mid
        else:
            hi = mid
    m = 1
    while (1-base(m))**hi < F(99, 100):
        m += 2
    return hi, m, 1-(1-base(m))**hi, 1-(1-p)**hi


def observed(prob, m):
    d = base(m)
    return d+(1-2*d)*prob


def trigger(e, length, m):
    # Reverse type if count exceeds k, randomize at exactly k.
    target = (TARGET-base(m))/(1-2*base(m))
    if target > 1:
        raise ValueError("readout too poor")
    passive, active = F(0), F(0)
    for k, (p, q) in zip(range(length, -1, -1), masses(e, length)):
        if active+q >= target:
            w = (target-active)/q
            return k, w, observed(passive+w*p, m), observed(active+w*q, m)
        passive += p
        active += q
    raise ArithmeticError("missing threshold")


def sparse(n, e):
    pair = comb(n, 2)*e**2
    one = n*e-2*pair
    law = (1-pair-one, one, pair)
    if min(law) < 0:
        raise ValueError("infeasible sparse law")
    return law


def counts(n, law, r):
    # Requested sign is the opposite of the actual emission.
    return [sum(weight*comb(n-i, j-i)*r**(j-i)*(1-r)**(n-j)
                for i, weight in enumerate(law) if i <= j) for j in range(n+1)]


def deal(n, law, r):
    # Independently draw from the remaining population at every slot.
    states = {(j, 0): p for j, p in enumerate(law)}
    for left in range(n, 0, -1):
        nxt = Counter()
        for (remaining, count), mass in states.items():
            bad = F(remaining, left)
            if bad:
                nxt[remaining-1, count+1] += mass*bad
            if bad < 1:
                nxt[remaining, count+1] += mass*(1-bad)*r
                nxt[remaining, count] += mass*(1-bad)*(1-r)
        states = nxt
    return [states[0, j] for j in range(n+1)]


def trial(part):
    if part == "threshold":
        runs, m, size, power = design()
        e = F(1, 100)
        floor = minimum(e, 32, TARGET)
        k, w, p, a = trigger(e, 32, m)
        return dict(runs=runs, block=m, slots=runs*(2*m+32), size=float(size), power=float(power),
                    fewer_power=float(1-(1-floor)**(runs-1)), shorter_size=float(1-(1-base(m-2))**runs),
                    minimum=float(floor), cutoff=k, fraction=float(w), passive=float(p), active=float(a))
    key, length = part.split("-")
    n, e = int(length), NOISE[key]
    law = sparse(n, e)
    if sum(law) != 1 or (law[1]+2*law[2])/n != e or law[2]/comb(n, 2) != e**2:
        raise ArithmeticError("pair mismatch")
    new = counts(n, law, RATE)
    if sum(new) != 1 or new != deal(n, law, RATE):
        raise ArithmeticError("sequential check")
    iid = list(masses(e, n))[:-3]
    active = observed(sum(new[3:]), 25)
    return dict(subset=[str(x) for x in law], passive=float(base(25)), active=float(active),
                reaches=active >= TARGET, independent_passive=float(observed(sum(p for p, q in iid), 25)),
                independent_active=float(observed(sum(q for p, q in iid), 25)))


def review(rows):
    x = rows["threshold"]
    main = rows["cent-32"]
    if x["block"] != 25 or not main["reaches"] or main["passive"] >= x["minimum"]:
        raise ArithmeticError("anticipated counterexample failed")
    return dict(checked=len(rows)-1, main="cent-32")
