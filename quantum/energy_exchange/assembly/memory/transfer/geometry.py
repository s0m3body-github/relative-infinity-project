"""Exact measure of all ballistic encounter orders for five free trajectories."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import gcd, prod
from . import passage as p

PAIRS = tuple(combinations(range(5), 2))
SPEEDS = tuple(permutations(range(5)))
UNIT = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))


def minor(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))


def normal(a, b, c):
    return tuple((-1)**i*minor(*(x[:i]+x[i+1:] for x in (a, b, c))) for i in range(4))


def dot(a, b):
    return sum(i*j for i, j in zip(a, b))


def hull(face):
    """Project a polygon onto any two independent simplex coordinates."""
    for i, j in combinations(range(4), 2):
        pts = sorted((F(x[i], sum(x)), F(x[j], sum(x)), x) for x in face)
        def half(data):
            chain = []
            for point in data:
                a, b = point[:2]
                while len(chain) > 1:
                    (x, y, _), (u, v, _) = chain[-2:]
                    if (u-x)*(b-y) > (v-y)*(a-x):
                        break
                    chain.pop()
                chain.append(point)
            return [z[2] for z in chain[:-1]]
        cycle = half(pts)+half(reversed(pts))
        if len(cycle) >= 3:
            return cycle
    return []


def cone(conditions):
    """Nonnegative rays with each given linear form positive, sum normalized to 1."""
    if any(max(c) <= 0 for c in conditions):
        return F(0), ()
    planes = list(dict.fromkeys([*UNIT, *(c for c in conditions if min(c) < 0)]))
    vertices = set()
    for rows in combinations(planes, 3):
        v = normal(*rows)
        k = gcd(*v)
        if not k or min(v) < 0 < max(v):
            continue
        v = tuple(abs(x)//k for x in v)
        if all(dot(c, v) >= 0 for c in planes):
            vertices.add(v)
    center = tuple(map(sum, zip(*vertices)))
    if len(vertices) < 4 or any(dot(c, center) <= 0 for c in planes):
        return F(0), ()
    total = F(0)
    faces = {frozenset(v for v in vertices if not dot(c, v)) for c in planes}
    for face in faces:
        if len(face) < 3:
            continue
        cycle = hull(face)
        for j in range(2, len(cycle)):
            triangle = cycle[0], cycle[j-1], cycle[j]
            total += F(abs(dot(center, normal(*triangle))), sum(center)*prod(map(sum, triangle)))
    return total, center


def orders(v, sequence=tuple(range(5)), hits=()):
    """Every inversion must pass through an adjacent transposition."""
    done = True
    for k in range(4):
        i, j = sequence[k:k+2]
        if v[i] > v[j]:
            done = False
            new = sequence[:k]+(j, i)+sequence[k+2:]
            yield from orders(v, new, hits+((i, j),))
    if done:
        yield hits


def regions(v):
    for edges in orders(v):
        times = [(tuple(int(i <= k < j) for k in range(4)), v[i]-v[j]) for i, j in edges]
        conditions = [tuple(q*x-r*y for x, y in zip(later, earlier))
                      for (earlier, q), (later, r) in zip(times, times[1:])]
        weight, gaps = cone(conditions)
        if weight:
            x = tuple(sum(gaps[:k]) for k in range(5))
            assert p.events(x, v) == edges
            yield edges, weight, x


def rename(edges, receivers):
    names = [i for i in range(5) if i not in receivers]+list(receivers)
    return tuple(tuple(sorted((names.index(i), names.index(j)))) for i, j in edges)


def reverse(x):
    return x >> 2 | (x & 3) << 2


def table(a, b):
    sub = (0, a, b, a ^ b)
    return tuple(tuple(((k ^ reverse(l)) & 3, (k ^ reverse(l)) >> 2)
                       for l in sub) for k in sub)


# XI -> -XY and ZI -> -YI. Signs are scored separately for this gate.
OWN = table(1+4*3, 3)


def move(chars, edges, gate):
    out = list(chars)
    for i, j in edges:
        out[i], out[j] = gate[out[i]][out[j]]
    return tuple(out)


def actions():
    def anti(x, y):
        return sum((x >> i & 1)*(y >> (i ^ 1) & 1) for i in range(4)) % 2
    gates = {}
    for a, b in product(range(1, 16), repeat=2):
        if anti(a, b) and not anti(a, reverse(b)):
            g = table(a, b)
            if move((1, 1, 1), p.TRI, g) == (0, 0, 1):
                gates[f"{a}.{b}"] = g
    assert OWN in gates.values()
    return gates


def outcomes(edges, gate):
    single = move((1, 1, 1, 0, 0), edges, gate)
    double = move((1,)*5, edges, gate)
    cut = next((k for k, (i, j) in enumerate(edges) if i < 3 <= j), len(edges))
    prior = move((1, 1, 1, 0, 0), edges[:cut], gate)
    a, b = (0, 0, 0, 1, 0), (0, 0, 0, 0, 1)
    here = a in (single, double) or b in (single, double)
    stored = sum(prior) == 1
    lost = any(not any(t[3:]) for t in (single, double))
    return dict(fresh=here, donor=stored, staged=here and stored,
                complete=here and stored and not lost, unrelated=single in (a, b))


def trial(v):
    summary = defaultdict(F)
    staged, independent = [], []
    cells = 0
    mass = F(0)
    variants = actions()
    for edges, weight, x in regions(v):
        mass += weight
        cells += 1
        for places in PAIRS:
            path = rename(edges, places)
            pos = "".join(map(str, places))
            z = p.inspect(path)
            signals = dict(fresh=bool(z["fresh"]), donor=bool(z["donor"]),
                           staged=bool(z["fresh"] and z["donor"]),
                           complete=bool(z["donor"] and z["fresh"] and not z["old_joint"]),
                           unrelated=bool(z["unrelated"]))
            for case, val in {**signals, "left": z["raw_d"], "right": z["raw_e"],
                              "both": int(len(z["fresh"]) == 2)}.items():
                if val:
                    summary["positions/"+pos+"/"+case] += val*weight
            for key, gate in variants.items():
                values = outcomes(path, gate)
                if gate == OWN:
                    assert values == signals
                for name, val in values.items():
                    if val:
                        summary["gates/"+key+"/"+name] += weight/10
            if signals["staged"]:
                staged.append(dict(places=places, x=x, v=v, edges=path, weight=str(weight),
                                   fresh=z["fresh"], donor=z["donor"], old_joint=z["old_joint"]))
            if signals["unrelated"]:
                trace = ["".join(p.push("XXXII", path[:j])[1]) for j in range(len(path)+1)]
                independent.append(dict(places=places, x=x, v=v, edges=path, weight=str(weight),
                                        fresh=z["unrelated"], trace=trace, sign=z["products"][0][0]))
    assert mass == 1
    return dict(speeds=v, regions=cells, volume=str(mass),
                scores={k: str(v) for k, v in sorted(summary.items())}, staged=staged,
                independent=independent)
