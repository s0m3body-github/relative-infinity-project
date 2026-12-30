"""One receiver, unknown sign reversals, a limited number of new measurements."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, sqrt

from .witness import floor

K = (0, 1, 2, 4, 8, 16, 32)
PARTS = [f"{k}-{i}" for k in K for i in range(11)]
E = F(1, 8)
MODES = ("active", "borrow", "oracle", "keep", "expire")


def choose(old, pilot, budget, priority):
    """priority is an independent permutation of the local contacts."""
    order = sorted(priority, key=lambda i: pilot[i] == old[i])
    return frozenset(order[:budget])


def store(old, pilot, burst, selected, mode):
    if mode == "keep":
        return old
    if mode == "expire":
        return pilot
    return tuple(int(2*sum(burst[i]) > len(burst[i])) if i in selected else old[i]
                 for i in range(len(old)))


def respond(memory, lane, complement, delivered):
    # The readout from a toggled cell is latched. Clear the first selector.
    first = memory[lane] ^ complement ^ delivered
    cells = [0, 0]
    cells[first] = 1
    retained = cells[1]
    cells[first ^ 1] = 1
    first = None
    return retained, cells[0] & cells[1]


def micro(mode, challenge):
    """Direct controller and action paths for all two-lane read records (one new read)."""
    checked = 0
    for o, s, t in product(product(range(2), repeat=2), repeat=3):
        for lane, pick in product(range(2), repeat=2):
            outcomes = []
            for p, c, wire in product(range(2), repeat=3):
                tag = p if challenge == "all" else 0
                old = tuple(x ^ tag for x in o)
                screen = tuple(x ^ tag for x in s)
                burst = tuple((x ^ p,) for x in t)
                selected = (choose(old, screen, 1, [0, 1]) if mode == "active"
                            else frozenset([pick]))
                memory = store(old, screen, burst, selected, mode)
                action, done = respond(memory, lane, c, wire)
                if done != 1:
                    raise ArithmeticError("task changed")
                outcomes.append(action ^ p ^ c ^ wire)
            sensitive = (challenge == "all" or
                         (mode in ("active", "borrow", "oracle") and lane in selected))
            if (len(set(outcomes)) == 1) != sensitive:
                raise ArithmeticError("response")
            checked += len(outcomes)
    return checked


def binomial(n, p):
    return [comb(n, i)*p**i*(1-p)**(n-i) for i in range(n+1)]


def error(n, p):
    return sum(binomial(n, p)[n//2+1:])


def enumerate_small(n, k, b):
    """Full old mistakes and screen errors. Uniform ties by averaging subsets."""
    from itertools import combinations
    e = error(9, E)
    total = F(0)
    for old in product(range(2), repeat=n):
        wrong = tuple(v ^ (i < k) for i, v in enumerate(old))
        for pilot in product(range(2), repeat=n):
            d = [i for i in range(n) if wrong[i] != pilot[i]]
            a = [i for i in range(n) if wrong[i] == pilot[i]]
            possible = [u+v for u in combinations(d, min(b, len(d)))
                        for v in combinations(a, max(0, b-len(d)))]
            missed = sum(sum(w for i, w in enumerate(wrong) if i not in ids)
                         for ids in possible)
            total += (F(missed, len(possible)) + b*error(5, E))*(
                e**sum(old)*(1-e)**(n-sum(old))*E**sum(pilot)*(1-E)**(n-sum(pilot)))
    return total/n


@lru_cache(maxsize=32)
def counts(n, k, noise):
    """Condition separately on disagreement counts at switched and quiet lanes."""
    rows = []
    for size, w in ((k, 1-error(9, noise)), (n-k, error(9, noise))):
        q = w*(1-noise)+(1-w)*noise
        group = []
        for d, p in enumerate(binomial(size, q)):
            if p:
                bad_d = d*w*(1-noise)/q if d else 0
                bad_a = (size-d)*w*noise/(1-q) if size > d else 0
                group.append((d, p, bad_d, bad_a))
        rows.append(group)
    return [(u+v, p*q, f+g, h+i, u) for (u,p,f,h), (v,q,g,i) in product(*rows)]


def predict(n, k, b, noise=E, length=5):
    e, t = error(9, noise), error(length, noise)
    left = switched = F(0)
    for d, mass, bad_d, bad_a, changed_d in counts(n, k, noise):
        fd = F(min(b, d), d) if d else 0
        fa = F(max(0, b-d), n-d) if n > d else 0
        left += mass*(bad_d*(1-fd)+bad_a*(1-fa))
        switched += mass*(changed_d*fd+(k-changed_d)*fa)
    keep = (k*(1-e)+(n-k)*e)/n
    return dict(active=(left+b*t)/n, borrow=((n-b)*keep+b*t)/n, keep=keep,
                oracle=(max(k-b, 0)*(1-e)+(n-max(k,b))*e+b*t)/n,
                expire=noise, rechecked=switched)


def run_case(k, b, noise=E, length=5):
    r = predict(32, k, b, noise, length)
    scores = {m: sqrt(8)*float(1-2*r[m]) for m in MODES}
    late = sqrt(8)*float(F(b, 32)*(1-2*error(length, noise)))
    return dict(k=k, budget=b, probes=320+b*length, corrected=float(1-r["active"]),
                revisited=float(r["rechecked"]), all=scores, burst=late, renewed=0.,
                variance=floor(scores["active"]), signed_margin=scores["active"]-2.5)


def trial(part):
    k, i = map(int, part.split("-"))
    return [dict(primary=run_case(k, b), clean=run_case(k, b, F(0)),
                 noisy=run_case(k, b, F(1, 4)), single=run_case(k, b, length=1),
                 long=run_case(k, b, length=9)) for b in range(3*i, 3*i+3)]


def review(rows):
    full = [v for part in PARTS for v in rows[part]]
    if [(v["primary"]["k"], v["primary"]["budget"]) for v in full] != list(product(K, range(33))):
        raise ArithmeticError("coverage")
    grids = {}
    for key in full[0]:
        grids[key] = {}
        for k in K:
            group = [v[key] for v in full if v[key]["k"] == k]
            clear = [v["budget"] for v in group if v["signed_margin"] > 0]
            grids[key][str(k)] = dict(first=min(clear, default=None), last=max(clear, default=None),
                                      hits=len(clear), peak=max(group, key=lambda v: v["corrected"])["budget"])
    checks = sum(micro(m, c) for m in MODES for c in ("all", "burst"))
    return dict(key=run_case(4, 8), designs=len(full)*len(grids), grids=grids,
                micro=checks, smallest_margin=min(abs(v[key]["signed_margin"])
                                                for v in full for key in v))
