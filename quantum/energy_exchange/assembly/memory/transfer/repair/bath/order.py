"""What can survive a repeated Pauli pattern at a common return?"""
from itertools import product
from math import lcm
from functools import lru_cache
import numpy as np
from ... import passage as p, channel as q, handoff as h
from . import cycle as c

WORDS = tuple(map("".join, product("IXYZ", repeat=4)))


def combine(a, b):
    return "".join(p.AXIS[x ^ y, z ^ t] for (x, z), (y, t) in
                   zip(map(p.XZ.get, a), map(p.XZ.get, b)))


@lru_cache(None)
def one():
    return {w: p.push(w, c.EDGES)[1] for w in WORDS}


def image(d, factor=1):
    # Iterate the one-lap binary map, with one arbitrary error at each block end.
    m = {w: w for w in WORDS}
    for _ in range(d):
        m = {w: one()[v] for w, v in m.items()}
    y = ["IIII"]*len(WORDS)
    for _ in range(factor*lcm(d, 12)//d):
        y = [combine(m[v], w) for w, v in zip(WORDS, y)]
    return y


def verify(d):
    u = np.linalg.matrix_power(h.motion(c.EDGES), d)
    span = lcm(d, 12)//d
    data = image(d)
    err = 0.
    for w, predicted in zip(WORDS, data):
        block = q.word(w) @ u
        out = np.linalg.matrix_power(block, span)
        E = q.word(predicted)
        err = max(err, np.linalg.norm(out-E*np.vdot(E, out)/16),
                  np.linalg.norm(out@out-np.eye(16)*np.trace(out@out)/16))
    wrong = [w for w, v in zip(WORDS, data) if v[0] != "I"]
    return dict(period=d, laps=span*d, image=len(set(data)), wrong=len(wrong),
                example=wrong[:1], local=sorted(set(v[0] for v in data)), error=err)


def first_attempt(slot):
    # Match the earlier wrong expectation to its actual binary Pauli. A single
    # anticommuting component changes the diagnostic norm from 0 to 8.
    whole, changed, err = 0, 0, 0.
    for k in range(6):
        index = 26*k+slot
        measured, norm = c.paired(index)
        j, i = c.SLOTS[slot]
        changed_here = False
        for a in "XYZ":
            v = p.push("I"*i+a+"I"*(3-i), (c.EDGES*6)[13*k+j+1:])[1]
            end = combine(v, p.push(v, c.EDGES*6)[1])
            err = max(err, abs(measured[a]-int(end == "IIII")))
            whole += int(end != "IIII")
            changed += int(end[0] != "I")
            changed_here |= end[0] != "I"
        err = max(err, abs(norm-8*int(changed_here)))
    return dict(whole_changed=whole, input_changed=changed, error=err)
