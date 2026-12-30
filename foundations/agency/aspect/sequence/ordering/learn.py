"""Self-calibration over consecutive epochs, without observing the true wiring."""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations, product

from .window import M, N, RATE, base, observed, weights

K = 17
DAYS = (1, 2, 4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 48, 64, 96, 128, 256, 512, 1024, 2048, 4096)
PARTS = [f"{h}-{d}" for d in DAYS for h in (1, 2)]
SCALE = 2**144


def tail(d, h, p):
    if h not in (1, 2):
        raise ValueError(h)
    return 1-(1-p)**d-(d*p*(1-p)**(d-1) if h == 2 else 0)


def mark(d, h, ok):
    return tail(d, h, observed(RATE*ok, M))


def recursion(d, h, ok):
    # State includes the true type. The controller gets only the reversal flag.
    law = {(0, 0): F(1)}
    e = base(M)
    for _ in range(d):
        nxt = Counter()
        for (t, count), mass in law.items():
            for hit, w in ((0, 1-RATE), (1, RATE)):
                change = hit*ok
                for flip, v in ((0, 1-e), (1, e)):
                    nxt[t^change, min(h, count+(change^flip))] += mass*w*v
        law = nxt
    return sum(value for (_, count), value in law.items() if count == h)


def projected(d, h, p):
    # Absorbing mark state. Floor each transported mass, retaining the rest.
    x = [SCALE]+[0]*h
    for _ in range(d):
        for j in range(h-1, -1, -1):
            sent = (x[j]*p.numerator)//p.denominator
            x[j] -= sent
            x[j+1] += sent
    with localcontext() as ctx:
        ctx.prec = 70
        y = tail(d, h, Decimal(p.numerator)/Decimal(p.denominator))
        if abs(F(y)-F(x[h], SCALE)) > F(h*d+1, SCALE):
            raise ArithmeticError("independent mark calculation")
    return F(x[h], SCALE)


def effect(n, k, p, q, replace):
    # No changes in the forbidden positions, minus no changes anywhere.
    a, b = 1-RATE*p, 1-RATE*q
    if replace:
        quiet = sum(w*a**(k-j)*b**(n-2*k+j) for j, w in weights(k, k, n).items())
    else:
        quiet = b**(n-k)
    return quiet-a**k*b**(n-k)


def enumerate_final(n, k, p, q, replace):
    targets = list(combinations(range(n), k)) if replace else [tuple(range(k))]
    total = F(0)
    for marks in product((0, 1), repeat=n):
        mass = F(1)
        for i, flag in enumerate(marks):
            prob = p if i < k else q
            mass *= prob if flag else 1-prob
        for target in targets:
            eligible = sum(marks[i] for i in target)
            total += mass*(1-RATE)**(sum(marks)-eligible)*(1-(1-RATE)**eligible)
    return total/len(targets)


def trial(part):
    h, d = map(int, part.split("-"))
    p, q, u = (projected(d, h, observed(RATE*v, M)) for v in (1, 0, F(K, N)))
    conditions = {"stable": (p, q, False), "replaced": (p, q, True),
                  "renewed": (u, u, False), "disconnected": (q, q, False)}
    out = {}
    for key, args in conditions.items():
        prob = effect(N, K, *args)
        if not 0 <= prob <= 1:
            raise ArithmeticError("probability")
        out[key] = float(observed(prob, M))
    return dict(out, erased=float(base(M)), mark=float(p), false_mark=float(q),
                requests=float(K*p+(N-K)*q), training_changes=float(K*d*RATE),
                training_requests=d*N, slots=(d*N+1)*(2*M+N))


def review(rows):
    results = {}
    for h in (1, 2):
        group = [rows[f"{h}-{d}"] for d in DAYS]
        if max(x["replaced"] for x in group) > 0.30 or max(x["renewed"] for x in group) > 0.30:
            raise ArithmeticError("hidden window ceiling")
        best = max(DAYS, key=lambda d: rows[f"{h}-{d}"]["stable"])
        good = [d for d in DAYS if rows[f"{h}-{d}"]["stable"] >= .99]
        results[str(h)] = dict(best=best, reaches=good)
    return dict(grid=results)
