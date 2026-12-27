"""An independently specified trajectory, a physical receiver, and an isolated reference."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd

import numpy as np
from . import channel as q

POSITIONS = tuple(F(x, 28) for x in (0, 5, 22, 25))
SPEEDS = (1, 2, 3, 5)


def route(x=POSITIONS, v=SPEEDS, laps=1):
    """Solve for equality of winding coordinates with rational times."""
    hits = []
    for i, j in combinations(range(4), 2):
        speed = v[j]-v[i]
        start = x[j]-x[i]
        end = start+laps*speed
        assert speed > 0
        for n in range(start//1+1, end//1+1):
            t = (n-start)/speed
            hits.append((t, i, j))
    last, order, times = {}, [], []
    for t, i, j in sorted(hits):
        if t in (last.get(i), last.get(j)) or t.denominator == 1:
            return None, None
        last[i] = last[j] = t
        order.append((i, j))
        times.append(t)
    return tuple(order), times


def margin():
    planes = []
    for i, j in combinations(range(4), 2):
        planes.append(tuple(int(j == h)-int(i == h) for h in range(4)))
    for i, j, k in combinations(range(4), 3):
        a, b = SPEEDS[j]-SPEEDS[i], SPEEDS[k]-SPEEDS[j]
        planes.append(tuple((b*int(i == h)+a*int(k == h)-(a+b)*int(j == h))//gcd(a, b)
                            for h in range(4)))
    rows = []
    for p in planes:
        value = sum(a*x for a, x in zip(p, POSITIONS))
        radius = abs(value-round(value))/sum(map(abs, p[1:]))
        rows.append((radius, p))
    return min(rows)


def motion(edges, error=0., phase=0.):
    u = np.eye(16, dtype=complex)
    for edge in edges:
        u = q.place(q.gate(error, phase), edge, 4) @ u
    return u


def local_order(edges, times):
    return tuple(tuple((t//1, edge) for edge, t in zip(edges, times) if i in edge) for i in range(4))


def cube(mode, ratio):
    # All corners in the perturbed coordinates. Read after lap 11, check through lap 12.
    reference = local_order(*route(laps=12))
    r, _ = margin()
    scale = r*ratio
    total = ties = same = matches = 0
    low, high, error = 1., 0., 0.
    corner = None
    for signs in product((-1, 1), repeat=6 if mode == "both" else 3):
        total += 1
        dr = scale/(2 if mode == "both" else 1)
        x, v = list(POSITIONS), list(SPEEDS)
        for i in range(1, 4):
            if mode != "velocity":
                x[i] += signs[i-1]*dr
            if mode != "positions":
                v[i] += signs[-i]*dr/12
        if len(set(y % 1 for y in x)) != 4:
            ties += 1
            continue
        path, times = route(x, v, 12)
        if path is None:
            ties += 1
            continue
        equal = local_order(path, times) == reference
        same += equal
        u = motion([e for e, t in zip(path, times) if t < 11])
        p = q.act(q.word("IXXX"), u)
        score = float(.5+np.trace(q.word("XIII")@p).real/32)
        matches += score > 1-1e-10
        if score < low:
            low, corner = score, signs
        high = max(high, score)
        if equal:
            error = max(error, abs(score-1))
    flags = ["margin"] if ratio < 1 and same < total else []
    return dict(total=total, simultaneous=ties, same=same, correct=matches, error=error,
                minimum=low if total > ties else None, maximum=high if total > ties else None,
                corner=corner, radius=str(scale), flags=flags)


def reference(u, kind, op="none"):
    # Order R,0,1,2,3. Prepare the R,1 pair independently of the remaining three spins.
    fresh = np.eye(8)/8 if kind == "mixed" else q.packet(0)
    init = q.tensor(q.BELL, fresh).reshape((2,)*10)
    init = init.swapaxes(1, 2).swapaxes(6, 7).reshape(32, 32)
    full = q.tensor(q.I, u)
    out = q.intervene(q.act(init, full), 1, op)
    pair = q.reduced(out, [0, 1])
    other = q.reduced(out, [2, 3, 4])
    back = q.act(out, full.conj().T)
    return dict(score=np.trace(pair@q.BELL).real,
                uncorrelated=np.linalg.norm(out-q.tensor(pair, other)),
                reverse=np.trace(q.reduced(back, [0, 2])@q.BELL).real,
                drift=abs(1-np.trace(out)))


def pulse(error=0., phase=0., noise=0., one=-1):
    edges = route()[0]
    normal = [q.place(q.gate(), edge, 4) for edge in edges]
    changed = [q.place(q.gate(error, phase), edge, 4) for edge in edges]
    f = q.word("IXXX")
    start = f.copy()
    for lap in range(12):
        for j, edge in enumerate(edges):
            gate = changed[j] if one in (-1, lap*len(edges)+j) else normal[j]
            f = q.act(f, gate)
            if noise:
                for spin in edge:
                    f = (1-noise)*f+noise*q.act(f, q.place(q.Z, [spin], 4))
        if lap == 9:
            location = float(.5+np.trace(f@q.word("IXII")).real/32)
        elif lap == 10:
            read = q.detector(q.reduced((np.eye(16)+f)/16, [0]))[0]
    return dict(location=location, read=read, back=float(.5+np.trace(f@start).real/32),
                drift=max(abs(np.trace(f)), np.linalg.norm(f-f.conj().T)))


def axes():
    u = motion(route()[0])
    table, error = {}, 0.
    for a in "XYZ":
        z = q.place(q.P[a], [0], 4)
        outputs = []
        for _ in range(12):
            z = q.act(z, u)
            found = []
            for key in product("IXYZ", repeat=4):
                name = "".join(key)
                b = q.word(name)
                overlap = np.vdot(b, z).real/16
                if abs(overlap) > 1e-8:
                    found.append(("+" if overlap > 0 else "-")+name)
                    error = max(error, np.linalg.norm(z-np.sign(overlap)*b))
            assert len(found) == 1
            outputs.append(found[0])
        table[a] = outputs
    return dict(axes=table, error=error)
