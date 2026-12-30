"""Exact finite game for a uniform choice of positions at each attempt count."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, lcm

from ..finite.blind import base, TARGET
from .probe import budget

PARTS = [f"{kind}-{n}" for n in range(8, 33, 4) for kind in ("any", "quiet")]
P0 = base(25)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True) if x and y)


@lru_cache(None)
def columns(n):
    # Chance of one particular change word of weight k given j blind requests.
    return [[F(comb(j, k)*7**(j-k), comb(n, k)*8**j) if k <= j else F(0)
             for k in range(n+1)] for j in range(n+1)]


def coin(n, invite):
    return [comb(n, j)*invite**j*(1-invite)**(n-j) for j in range(n+1)]


def law(n, weights):
    return [dot(weights, col) for col in zip(*columns(n))]


def oracle(n, weights, slope, penalty):
    # Choose the tree and event maximizing slope*A - B - penalty*I(empty event accepted).
    costs = law(n, weights)
    costs[0] += penalty
    scale = lcm(*(F(c).denominator for c in costs), F(slope).denominator*4**n)
    price = [int(c*scale) for c in costs]
    earn = int(F(slope)*scale/4**n)
    levels = [{} for _ in range(n+1)]
    for k in range(n+1):
        for j in range(n+1-k):
            active = 3**j*4**(n-k-j)
            score = earn*active-price[k]
            levels[n][k, j] = (score, active, 1) if score >= 0 else (0, 0, 0)
    for t in range(n-1, -1, -1):
        nxt = levels[t+1]
        for k in range(t+1):
            for j in range(t+1-k):
                x, y = nxt[k+1, j], nxt[k, j+1]
                levels[t][k, j] = max((x[0]+y[0], x[1]+y[1], 1), (*nxt[k, j][:2], 0))
    # Count accepted words by weight without expanding the tree.
    reach = {(0, 0): 1}
    for t in range(n):
        later = {}
        for (k, j), count in reach.items():
            write = levels[t][k, j][2]
            later[k, j+write] = later.get((k, j+write), 0)+count
            if write:
                later[k+1, j] = later.get((k+1, j), 0)+count
        reach = later
    leaf = [0]*(n+1)
    for (k, j), count in reach.items():
        leaf[k] += count*levels[n][k, j][2]
    score, active, _ = levels[0][0, 0]
    if earn*active-dot(leaf, price) != score:
        raise ArithmeticError("tree accounting")
    return F(active, 4**n), tuple(leaf)


def simplex(rows):
    # Maximize the last variable. All variables nonnegative, unit budget
    # in the first inequality and zero right-hand sides thereafter.
    m, d = len(rows), len(rows[0])
    table = [list(map(F, row))+[F(i == j) for j in range(m)]+[F(i == 0)]
             for i, row in enumerate(rows)]
    basis = list(range(d, d+m))
    reduced = [F(0)]*(d+m+1)
    reduced[d-1] = F(-1)
    for _ in range(1500):
        variable = next((j for j, cost in enumerate(reduced[:-1]) if cost < 0), None)
        if variable is None:
            primal = [F(0)]*(d+m)
            for i, j in enumerate(basis):
                primal[j] = table[i][-1]
            return primal[:d], reduced[d:-1]
        _, _, i = min((row[-1]/row[variable], basis[h], h) for h, row in enumerate(table) if row[variable] > 0)
        basis[i] = variable
        pivot = table[i][variable]
        table[i] = [v/pivot for v in table[i]]
        nonzero = [(j, x) for j, x in enumerate(table[i]) if x]
        for h, row in enumerate(table+[reduced]):
            if h != i and row[variable]:
                scale = row[variable]
                for j, x in nonzero:
                    row[j] -= scale*x
    raise ArithmeticError("pivot limit")


def solve(n, known):
    ceiling = 1-(1-P0)*F(3, 4)**n
    if known and ceiling < TARGET:
        return dict(ceiling=ceiling)
    rows = [[1]*(n+1)+[0, 0, 0]]
    trees = []
    first = tuple(comb(n, k) for k in range(n+1))

    def insert(active, leaf):
        costs = [dot(leaf, col) for col in columns(n)]
        rows.append([-c for c in costs]+[active-TARGET, P0-leaf[0] if known else 0, 1])
        trees.append((active, leaf))

    insert(F(1), first)
    insert(1-F(3, 4)**n, (0, *first[1:]))
    for _ in range(200):
        primal, dual = simplex(rows)
        weights, slope, penalty, value = primal[:-3], *primal[-3:]
        active, leaf = oracle(n, weights, slope, penalty)
        bound = dot(leaf, law(n, weights))+slope*(TARGET-active)+penalty*(leaf[0]-P0)
        if bound == value:
            witness = [(p, *tree) for p, tree in zip(dual[1:], trees, strict=True) if p]
            return dict(weights=weights, slope=slope, penalty=penalty, value=value,
                        cuts=len(trees), witness=witness)
        if bound > value or (active, leaf) in trees:
            raise ArithmeticError("separation")
        insert(active, leaf)
    raise ArithmeticError("constraint limit")


def certify(n, known, result):
    w, s, h, v = (result[k] for k in ("weights", "slope", "penalty", "value"))
    if sum(w) != 1 or min(*w, s, h) < 0 or (not known and h):
        raise ArithmeticError("primal")
    a, d = oracle(n, w, s, h)
    if dot(d, law(n, w))+s*(TARGET-a)+h*(d[0]-P0) != v:
        raise ArithmeticError("lower")
    mix = result["witness"]
    if sum(p for p, _, _ in mix) != 1 or min(p for p, _, _ in mix) < 0:
        raise ArithmeticError("dual")
    if sum(p*active for p, active, _ in mix) < TARGET:
        raise ArithmeticError("command")
    if known and sum(p*leaf[0] for p, _, leaf in mix) > P0:
        raise ArithmeticError("passive")
    if max(sum(p*dot(leaf, col) for p, _, leaf in mix) for col in columns(n)) != v:
        raise ArithmeticError("upper")


def trial(part):
    kind, length = part.split("-")
    n, known = int(length), kind == "quiet"
    result = solve(n, known)
    if "ceiling" in result:
        return dict(ceiling=str(result["ceiling"]))
    certify(n, known, result)
    v = result["value"]
    count = budget(v)
    return dict(bound=float(v), exact=str(v), slope=str(result["slope"]), penalty=str(result["penalty"]),
                weights={str(i): str(p) for i, p in enumerate(result["weights"]) if p},
                witness=[[str(p), str(a), list(d)] for p, a, d in result["witness"]],
                cuts=result["cuts"], runs=count, power=float(1-(1-v)**count),
                false_alarm=float(1-(1-P0)**count))


def review(rows):
    for n in range(8, 33, 4):
        x, y = (rows[f"{kind}-{n}"] for kind in ("any", "quiet"))
        if "ceiling" not in y and F(x["exact"]) > F(y["exact"]):
            raise ArithmeticError("stronger adversary improved guarantee")
    return dict(primary={kind: rows[kind+"-32"]["runs"] for kind in ("any", "quiet")})
