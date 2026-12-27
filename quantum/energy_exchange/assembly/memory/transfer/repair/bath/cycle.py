"""Previous orbit, varying only the physical return of sources of phase noise."""
from functools import lru_cache
from math import prod
import numpy as np
from ... import passage as p, channel as q, handoff as h

EDGES, TIMES = h.route()
SLOTS = [(j, i) for j, e in enumerate(EDGES) for i in e]


def path(i, letter):
    initial = "I"*i+letter+"I"*(3-i)
    ideal = h.motion(EDGES)
    op = q.word(initial)
    err = 0.
    words = []
    for n in range(1, 13):
        op = q.act(op, ideal)
        sign, w = p.push(initial, EDGES*n)
        err = max(err, np.linalg.norm(op-sign*q.word(w)))
        words.append(("+" if sign == 1 else "-")+w)
    return dict(six=words[5], twelve=words[11], history=words, error=err)


@lru_cache(None)
def sensitivity(a, fault="Z"):
    word, count = ("IXXX", 11) if a == "P" else (a+"III", 12)
    out = []
    for _ in range(count):
        row = []
        for e in EDGES:
            _, word = p.push(word, (e,))
            row.extend(int(word[i] not in ("I", fault)) for i in e)
        out.append(tuple(row))
    return tuple(out)


@lru_cache(None)
def streams(a, d):
    visits = sensitivity(a)
    return [col for j in range(min(d, len(visits))) for col in zip(*visits[j::d])]


def counts(d):
    return [sum(sum(col) % 2 for col in streams(a, d)) for a in "XYZP"]


def read(x, y, z, parity):
    return [(1+x+y+z)/4, (1+parity)/2]


def locked(r, d):
    return read(*((1-2*r)**n for n in counts(d)))


def scores(r, d, renew):
    # Each cyclic cell undergoes identity or a SWAP with a new independent
    # cell between uses. Only diagonal occupation probabilities enter.
    def character(column):
        u, v = 1-r, r
        for bit in column:
            if bit:
                v = -v
            total = u+v
            u, v = ((1-renew)*u+renew*(1-r)*total, (1-renew)*v+renew*r*total)
        return u+v
    return read(*(prod(map(character, streams(a, d))) for a in "XYZP"))


def amplitudes(slot, angle, axis):
    # Errors at one repeated location. Never replace a coherent rotation
    # by its single-use Pauli probability.
    j, i = SLOTS[slot]
    rotation = np.cos(angle/2)*q.I-1j*np.sin(angle/2)*q.P[axis]
    lap = h.motion(EDGES[j+1:]) @ q.place(rotation, (i,), 4) @ h.motion(EDGES[:j+1])
    transfer = np.linalg.matrix_power(lap, 12)
    parity = np.linalg.matrix_power(lap, 11)
    def term(u, start, end):
        return float(np.vdot(q.word(end), q.act(q.word(start), u)).real/16)
    return read(*(term(transfer, a+"III", a+"III") for a in "XYZ"),
                term(parity, "IXXX", "XIII"))


def paired(location):
    # Insert exactly one Pauli in the first half and one six periods later.
    # Check all X,Y,Z by explicit amplitudes under the original crossings.
    j, i = SLOTS[location % 26]
    t = 13*(location//26)+j+1
    u, v = h.motion((EDGES*6)[:t]), h.motion((EDGES*6)[t:])
    data, err = {}, 0.
    for a in "XYZ":
        half = v @ q.place(q.P[a], (i,), 4) @ u
        whole = half @ half
        data[a] = float(abs(np.trace(whole)/16)**2)
        for k in "XYZ":
            op = q.word(k+"III")
            err = max(err, np.linalg.norm(q.act(op, whole)-op))
    return data, err
