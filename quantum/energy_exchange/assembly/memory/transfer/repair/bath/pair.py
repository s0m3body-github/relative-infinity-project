"""Two independently launched carriers. Count the joint phase without measuring either."""
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
import numpy as np
from ... import channel as q, passage as p
from . import motion as m


@lru_cache(None)
def next_local(step, i):
    # A Z contact commutes through all ordinary gates disjoint from body i.
    # Give it the unique slot before the next gate on that same body.
    edges = m.EDGES*12
    return next((j for j in range(step, len(edges)) if i in edges[j]), len(edges))


def state(a, b, joint):
    amp = np.array([1., 1j**b, 1j**a, (-1)**joint*1j**(a+b)])/2
    return np.outer(amp, amp.conj())


def negativity(rho):
    pt = rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    return float(-np.minimum(0., np.linalg.eigvalsh(pt)).sum())


def track(v, x):
    # The occupied branch of the carrier puts a Z on every body it meets.
    # Record phase in powers of i and support just before each ordinary gate.
    events = response = step = phase = 0
    word = "IIII"
    for _, i, j in m.encounters(v, x):
        if j == 4:
            events ^= 1 << (4*next_local(step, i)+i)
            phase += {"I": 0, "X": 1, "Y": -1, "Z": 0}[word[i]]
            word = word[:i]+dict(I="Z", X="Y", Y="X", Z="I")[word[i]]+word[i+1:]
        else:
            response |= sum((a in "XY") << (4*step+k) for k, a in enumerate(word))
            sign, word = p.push(word, [(i, j)])
            phase += int(sign == -1)*2
            step += 1
    response |= sum((a in "XY") << (4*step+k) for k, a in enumerate(word))
    assert word == "IIII" and step == 156
    return events, response, phase % 4


@lru_cache(None)
def windows(v):
    n = m.T*v.denominator
    return [(F(a+b, 2*n), F(b-a, n), *track(v, F(a+b, 2*n)))
            for a, b, *_ in m.cells(v)]


@lru_cache(None)
def gates():
    return [q.place(q.gate(), e, 4) for e in m.EDGES*12]


def dense(v, x, w, y, expected):
    # Independent four-branch unitary with a common, completely mixed mediator.
    times = list(m.encounters(v, x))
    times.extend((t, i, 5) for t, i, j in m.encounters(w, y) if j == 4)
    mats = np.stack([np.eye(16, dtype=complex)]*4)
    step = 0
    for _, i, j in sorted(times):
        if j < 4:
            mats = gates()[step] @ mats
            step += 1
        else:
            idx = [2, 3] if j == 4 else [1, 3]
            mats[idx] *= (1-2*((np.arange(16) >> (3-i)) & 1))[None, :, None]
    rho = np.einsum("aij,bij->ab", mats, mats.conj())/64
    return max(np.linalg.norm(rho-expected),
               max(np.linalg.norm(u-np.eye(16)*np.trace(u)/16) for u in mats))


def integrate(v, w):
    hist, witnesses = Counter(), {}
    error = 0.
    for x, dx, a, ax, r in windows(v):
        for y, dy, b, bx, s in windows(w):
            z = (ax & b).bit_count() % 2
            assert z == (bx & a).bit_count() % 2
            hist[r, s, z] += dx*dy
            if z not in witnesses:
                # Avoid simultaneous contacts on one body even for equal velocities.
                first = {t for t, _, j in m.encounters(v, x) if j == 4}
                while any(t in first for t, _, j in m.encounters(w, y) if j == 4):
                    dy /= 2
                    y += dy/2
                assert track(w, y) == (b, bx, s)
                err = dense(v, x, w, y, state(r, s, z))
                error = max(error, err)
                witnesses[z] = dict(x=str(x), y=str(y), phases=[r, s], error=err)
    assert sum(hist.values()) == 1
    mass = sum(weight for (_, _, z), weight in hist.items() if z)
    average = sum(float(weight)*state(*key) for key, weight in hist.items())
    return dict(v=str(v), w=str(w), entangled=str(mass), forgotten=negativity(average),
                hist={"".join(map(str, key)): str(t) for key, t in sorted(hist.items())},
                examples=witnesses, cells=len(windows(v))*len(windows(w)),
                error=error, flags=["pair"] if error > 1e-10 else [])
