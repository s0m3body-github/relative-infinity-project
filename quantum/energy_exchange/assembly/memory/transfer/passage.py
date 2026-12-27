"""Equal local gates on straight tracks. Labels below are coordinates for the audit."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product

NAMES = "ABCDE"
TRI = ((0, 1), (0, 2), (1, 2))
PATH = TRI+((2, 4), (2, 3), (3, 4))
X0 = (-8, -7, 0, -36, -12)
V0 = (4, 3, 0, 2, 1)


def events(x, v):
    """Crossings in free flight. Simultaneous disjoint gates commute."""
    hits = []
    for i, j in combinations(range(len(x)), 2):
        if (x[j]-x[i])*(v[i]-v[j]) > 0:
            hits.append((Fraction(x[j]-x[i], v[i]-v[j]), i, j))
    last = {}
    out = []
    for t, i, j in sorted(hits):
        if t in (last.get(i), last.get(j)):
            return None
        last[i] = last[j] = t
        out.append((i, j))
    return tuple(out)


def cross(a, b):
    x, z = a
    y, w = b
    u, v = x ^ w, y ^ z
    return (u, u ^ z), (v, v ^ w)


def backwards(a, b):
    u, r = a
    v, s = b
    z, w = u ^ r, v ^ s
    return (u ^ w, z), (v ^ z, w)


def verify(edges):
    """Classical enumeration for one triangle including all hidden degrees."""
    results = [Counter() for _ in range(3)]
    for init in product(range(4), repeat=3):
        data = [(x//2, x % 2) for x in init]
        target = data[0][0] ^ data[1][0] ^ data[2][0]
        for i, j in edges:
            data[i], data[j] = cross(data[i], data[j])
        for k, (x, z) in enumerate(data):
            results[k][x == target] += 1
        for i, j in reversed(edges):
            data[i], data[j] = backwards(data[i], data[j])
        assert tuple(2*x+z for x, z in data) == init
    scores = [c[True]/64 for c in results]
    return dict(order=edges, accuracy=scores, read=scores.index(1.))


def stream(mode):
    """A detector toggles only on occupancy of one site at its prepared read tick."""
    v = [u+1 for u in V0]
    edges = events(X0, v)
    words = [dict() for _ in range(2)]
    good = n = 0
    before, after = [Counter(), Counter()], [Counter(), Counter()]
    for a, b, c, e, f, *z in product((0, 1), repeat=10):
        target = a ^ b ^ c
        u = [a, b, c, e, f if mode == "unrelated" else e]
        if mode == "split":
            u[2] = f
        data = list(zip(u, z))
        start = data.copy()
        for subset in combinations(range(3), 2):
            words[target].setdefault(subset, Counter()).update([tuple(data[i] for i in subset)])
        spare = (0, 0)

        def disturb():
            nonlocal spare
            if mode == "flip":
                data[2] = (1-data[2][0], data[2][1])
            if mode == "blank":
                data[2], spare = spare, data[2]

        for s, (i, j) in enumerate(edges):
            data[i], data[j] = cross(data[i], data[j])
            if s == 2:
                before[target].update([data[2]])
                disturb()
        after[target].update([tuple(data[:3])])
        detector = 0
        for i, pos in enumerate(X0):
            if pos+25*v[i] == 39 and mode != "silent":
                detector ^= data[i][0]
        good += detector == target
        n += 1
        for i, pos in enumerate(X0):
            if pos+25*v[i] == 39 and mode != "silent":
                detector ^= data[i][0]
        for s in reversed(range(len(edges))):
            i, j = edges[s]
            data[i], data[j] = backwards(data[i], data[j])
            if s == 3:
                disturb()
        assert start == data and spare == (0, 0) and detector == 0
    assert words[0] == words[1]
    return dict(rate=good/n, count=n, donor_private=before[0] == before[1],
                old_private=after[0] == after[1])


# Encode the bare Pauli matrix as X^x Z^z times i^phase.
XZ = {"I": (0, 0), "X": (1, 0), "Y": (1, 1), "Z": (0, 1)}
AXIS = {v: k for k, v in XZ.items()}


@lru_cache(None)
def pair(a, b):
    x, z = XZ[a]
    y, w = XZ[b]
    # CZ contributes a phase (-1)^(xy) and exchanges X support into the other Z.
    r, s = z ^ y, w ^ x
    phase = (x*z+y*w+2*x*y-x*r-y*s) % 4
    assert phase in (0, 2)
    # Under the quarter turn X stays, Z becomes -Y, Y becomes Z.
    sign = (-1)**(phase//2+(1-x)*r+(1-y)*s)
    return sign, AXIS[x ^ r, r], AXIS[y ^ s, s]


def push(word, edges):
    sign, body = 1, list(word)
    for i, j in edges:
        phase, body[i], body[j] = pair(body[i], body[j])
        sign *= phase
    return sign, "".join(body)


def local(signals, indices):
    return "".join(NAMES[i] for i in indices if any(
        p[i] == "X" and p.count("I") == len(p)-1 for _, p in signals))


@lru_cache(None)
def inspect(edges):
    # The two signed products containing H are the complete dependence on H.
    single = push("XXXII", edges)
    both = push("XXXXX", edges)
    cut = next((k for k, (i, j) in enumerate(edges) if i < 3 <= j), len(edges))
    first = push("XXXII", edges[:cut])
    signals = single, both
    return dict(donor=local([first], range(3)), fresh=local(signals, (3, 4)),
                old_joint=any(p[3:] == "II" for _, p in signals),
                unrelated=local([single], (3, 4)), raw_d=next(
                    (s for s, p in signals if p == "IIIXI"), 0),
                raw_e=next((s for s, p in signals if p == "IIIIX"), 0),
                products=signals)


def sky(part, limit=7):
    """D,E,A,B,C from left to right. Three speed assignments per job."""
    counts = Counter(valid=0, triples=0)
    witnesses = {}
    for v in list(permutations(range(5)))[3*part:3*part+3]:
        for first, second, third, fourth in product(range(1, limit+1), repeat=4):
            b = -fourth
            a = b-third
            e = a-second
            x = a, b, 0, e-first, e
            hits = events(x, v)
            counts["attempts"] += 1
            if hits is None:
                counts["triples"] += 1
                continue
            r = inspect(hits)
            fresh = r["fresh"]
            staged = bool(r["donor"] and fresh)
            counts["valid"] += 1
            for key, yes in (("localized_first", r["donor"]), ("fresh", fresh),
                             ("staged", staged), ("all_old_silent", staged and not r["old_joint"]),
                             ("independent", r["unrelated"]), ("two_copies", len(fresh) == 2)):
                counts[key] += int(bool(yes))
                if yes and key not in witnesses:
                    witnesses[key] = dict(x=x, v=v, edges=hits, **r)
            counts["d_bias"] += r["raw_d"]
            counts["e_bias"] += r["raw_e"]
            counts["d_classic"] += abs(r["raw_d"])
            counts["e_classic"] += abs(r["raw_e"])
            counts["inverted"] += int(-1 in (r["raw_d"], r["raw_e"]))
    return dict(**counts, witnesses=witnesses, flags=[])


def laws(n):
    """Every pair permutation respecting interchange, including spare symbols."""
    off = list(combinations(range(n), 2))
    for diag in permutations(range(n)):
        for targets in permutations(off):
            for orient in product((0, 1), repeat=len(off)):
                g = {(i, i): (y, y) for i, y in enumerate(diag)}
                for (i, j), (a, b), reverse in zip(off, targets, orient):
                    if reverse:
                        a, b = b, a
                    g[i, j], g[j, i] = (a, b), (b, a)
                yield g


def small(n):
    summary = {}
    for title, symbols in (("spare", (0, 1)), ("full", (0, 0, 1, 2) if n == 3 else (0, 1))):
        best = hits = 0
        hist = Counter()
        for count, g in enumerate(laws(n), 1):
            table = [Counter() for _ in range(n)]
            for a, b, c in product(symbols, repeat=3):
                x = int(a != 0) ^ int(b != 0) ^ int(c != 0)
                i, j = g[a, b]
                _, k = g[i, c]
                _, z = g[j, k]
                table[z][x] += 1
            score = sum(max(row.values(), default=0) for row in table)/len(symbols)**3
            if score > best:
                best = score
                witness = [g[i, j] for i, j in product(range(n), repeat=2)]
                read = [int(row[1] > row[0]) for row in table]
            hits += score == 1
            hist[str(score)] += 1
        summary[title] = dict(best=best, hits=hits, hist=dict(hist), witness=witness, read=read)
    return dict(laws=count, **summary)


def symplectic():
    # Unsigned two-spin Pauli actions. Values 1,2 denote X,Z, and 3 denotes Y.
    def image(a, b, i):
        return (a if i & 1 else 0) ^ (b if i & 2 else 0)
    def swap(x):
        return (x >> 2) ^ ((x & 3) << 2)
    def commute(x, y):
        return ((x & (y << 1) & 10).bit_count() + ((x << 1) & y & 10).bit_count()) % 2 == 0
    count, hit, xyz = 0, 0, Counter()
    for a, b in product(range(1, 16), repeat=2):
        if commute(a, b) or not all(commute(i, swap(j)) for i, j in product((a, b), repeat=2)):
            continue
        count += 1
        def step(i, j):
            z = image(a, b, i) ^ swap(image(a, b, j))
            return z & 3, z >> 2
        i, j = step(1, 1)
        l, k = step(i, 1)
        r, s = step(j, k)
        xyz[f"{l}{r}{s}"] += 1
        hit += l == r == 0 and s == 1
    return dict(actions=count, success=hit, outputs=dict(xyz))
