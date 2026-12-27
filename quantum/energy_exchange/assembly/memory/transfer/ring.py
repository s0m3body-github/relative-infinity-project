"""An untouched fourth spin, repeated encounters, and one fixed detector at the origin."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, lcm

import numpy as np
from . import geometry, channel as q, passage as p


def walls(v):
    # A change in the order at a shared spin requires three paths at one point.
    planes = set()
    for i, j, k in combinations(range(4), 3):
        a, b = v[i]-v[j], v[j]-v[k]
        factor = gcd(a, b)
        coeff = tuple((b*int(i <= r < j)-a*int(j <= r < k))//factor for r in range(4))
        for m in range(min(coeff)+1, max(coeff)):
            row = tuple(x-m for x in coeff)
            planes.add(max(row, tuple(-x for x in row)))
    return sorted(planes)


def chambers(v):
    cells = [([], F(1), (1, 1, 1, 1))]
    for wall in walls(v):
        divided = []
        for prev, total, _ in cells:
            pieces = []
            for side in (wall, tuple(-x for x in wall)):
                volume, witness = geometry.cone(prev+[side])
                if volume:
                    pieces.append((prev+[side], volume, witness))
            assert sum(z[1] for z in pieces) == total
            if len(pieces) == 1:
                divided.append((prev, total, pieces[0][2]))
            else:
                divided.extend(pieces)
        cells = divided
    for _, volume, point in cells:
        yield volume, point


def route(v, g):
    events = []
    circumference = sum(g)
    for i, j in combinations(range(4), 2):
        speed = v[i]-v[j]
        dx = sum(g[i:j])
        start = dx if speed > 0 else circumference-dx
        for n in range(abs(speed)):
            events.append((F(start+n*circumference, abs(speed)*circumference), i, j))
    last, order = {}, []
    for t, i, j in sorted(events):
        assert t not in (last.get(i), last.get(j))
        last[i] = last[j] = t
        order.append((i, j))
    return tuple(order)


def step(v, g):
    # Second implementation by uniform translation on the scaled physical grid.
    unit = lcm(*(abs(x-y) for x, y in combinations(v, 2)))
    n = sum(g)*unit
    init = [sum(g[:i])*unit for i in range(4)]
    x = init.copy()
    order = []
    for _ in range(n):
        x = [(z+speed) % n for z, speed in zip(x, v)]
        order.extend((i, j) for i, j in combinations(range(4), 2) if x[i] == x[j])
    assert init == x
    return tuple(order)


def advance(state, edges):
    s, w = state
    f, move = p.push(w, edges)
    return s*f, move


def all_directions(edges):
    # Test every possible starting spin apart from the receiver. Ignore Pauli signs
    # only in deciding whether a fixed one-spin rotation could restore the input.
    for source in (1, 2, 3):
        x, z = [(1, "I"*source+a+"I"*(3-source)) for a in "XZ"]
        start = x, z
        step_number = 0
        while True:
            x, z = advance(x, edges), advance(z, edges)
            step_number += 1
            if x[1][1:] == z[1][1:] == "III":
                return dict(origin=source, lap=step_number, x=x, z=z)
            if (x, z) == start:
                break
    return None


def analyse(edges):
    initial = (1, "IXXX")
    a = initial
    laps, pre, transient, staged = [], None, None, None
    donor, seen, first = None, False, None
    while True:
        for i, edge in enumerate(edges):
            if 0 in edge:
                if not seen and a[1].count("I") == 3 and "X" in a[1][1:]:
                    pre = dict(index=i, word=a)
                seen = True
            a = advance(a, (edge,))
            if a[1] == "XIII" and transient is None:
                transient = [len(laps)+1, i+1, a[0]]
        laps.append(a)
        if a[1] == "XIII":
            if first is None:
                first = [len(laps), a[0]]
            if donor and staged is None:
                staged = [*donor, len(laps), a[0]]
        if donor is None and a[1].count("I") == 3 and "X" in a[1][1:]:
            donor = len(laps), a[1].index("X"), a[0]
        if a == initial:
            break
        assert len(laps) < 510
    if donor and first and staged is None:
        staged = [*donor, len(laps)+first[0], first[1]]
    return dict(sequence=laps, period=len(laps), ever=first, transient=transient, donor=donor,
                staged=staged, early=pre if first else None, quantum=all_directions(edges))


def dense(edges):
    u = np.eye(16, dtype=complex)
    for edge in edges:
        u = q.place(q.gate(), edge, 4) @ u
    return u


def challenge(edges, info):
    if not info["staged"]:
        return None
    source, spin, original, read, sign = info["staged"]
    u = dense(edges)
    past, future = np.linalg.matrix_power(u, source), np.linalg.matrix_power(u, read-source)
    rates = {}
    error = 0.
    for op in ("none", "copy", "flip", "blank"):
        rate = 0.
        for h in (0, 1):
            init = q.tensor(q.I/2, q.packet(h))
            a = q.act(init, past)
            b = (np.eye(16)+(-1)**h*original*q.place(q.X, [spin], 4))/16
            error = max(error, np.linalg.norm(a-b))
            result = q.act(q.intervene(a, spin, op), future)
            detector = q.detector(q.reduced(result, [0]))
            rate += detector[h ^ (sign < 0)]/2
        rates[op] = rate
        error = max(error, abs(rate-{"none": 1., "copy": 1., "flip": 0., "blank": .5}[op]))
    return dict(when=info["staged"], calibrated=rates, error=error)


def audit(edges, info):
    u = dense(edges)
    error = 0.
    data = q.word("IXXX")
    for s, w in info["sequence"]:
        data = q.act(data, u)
        error = max(error, np.linalg.norm(data-s*q.word(w)))
    # X dephasing after each pair interaction annihilates the only target term
    # at the first contact. The laws agree only on an undephased X record.
    first = q.place(q.gate(), edges[0], 4)
    a = q.act(q.word("IXXX"), first)
    for spin in edges[0]:
        a = (a+q.act(a, q.place(q.X, [spin], 4)))/2
    error = max(error, np.linalg.norm(a))
    answer = info["quantum"]
    if answer:
        z = np.linalg.matrix_power(u, answer["lap"])
        for axis in "XZ":
            s, w = answer[axis.lower()]
            start = q.place(q.P[axis], [answer["origin"]], 4)
            error = max(error, np.linalg.norm(q.act(start, z)-s*q.word(w)))
    bad = 0
    for seed in product(range(4), repeat=4):
        spins = [(x//2, x % 2) for x in seed]
        target = spins[1][0] ^ spins[2][0] ^ spins[3][0]
        for _, name in info["sequence"]:
            for i, j in edges:
                spins[i], spins[j] = p.cross(spins[i], spins[j])
            value = 0
            for (x, z), letter in zip(spins, name):
                value ^= x*int(letter in "XY") ^ z*int(letter in "YZ")
            bad += int(value != target)
    return dict(error=float(error), classical_errors=bad, intervention=challenge(edges, info))


def run_speeds(v):
    flags, witness = [], {}
    totals, periods = defaultdict(F), defaultdict(F)
    expected, classical = [F(0)]*64, [F(0)]*64
    mass, longest, error, cells = F(0), 0, 0., 0
    for share, g in chambers(v):
        mass += share
        cells += 1
        path = route(v, g)
        assert path == step(v, g)
        z = analyse(path)
        periods[z["period"]] += share
        longest = max(z["period"], longest)
        for k in ("ever", "donor", "staged", "early", "transient", "quantum"):
            if z[k]:
                totals[k] += share
        for i in range(64):
            s, name = z["sequence"][i % z["period"]]
            if name == "XIII":
                expected[i] += s*share
                classical[i] += share
        for k in ("staged", "early", "ever", "quantum", "baseline"):
            if k in witness or (k != "baseline" and not z[k]):
                continue
            check = audit(path, z)
            error = max(error, check["error"], (check["intervention"] or {}).get("error", 0.))
            if check["classical_errors"]:
                flags.append(k)
            witness[k] = dict(gaps=g, v=v, edges=path, orbit=z, check=check)
            break
    if mass != 1 or error > 1e-10:
        flags.append("verification")
    return dict(v=v, cells=cells, volume=str(mass), longest=longest,
                scores={k: str(x) for k, x in totals.items()},
                periods={k: str(x) for k, x in periods.items()},
                signed=list(map(str, expected)), unsigned=list(map(str, classical)),
                examples=witness, flags=flags, error=error)
