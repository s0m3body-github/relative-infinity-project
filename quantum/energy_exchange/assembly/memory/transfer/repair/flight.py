"""On the measured orbit of the model, errors enter only after a physical encounter."""
from collections import Counter
from functools import lru_cache
import numpy as np
from .. import channel as q, handoff as h, passage as p
from . import block as b

EDGES = h.route()[0]
WEIGHT = np.array([i.bit_count() for i in range(128)])


@lru_cache(None)
def faults(laps, axis):
    # Propagate each possible fault forward from its actual location.
    edges = EDGES*laps
    end = Counter()
    failures = 0
    for j, edge in enumerate(edges):
        for i in edge:
            fault = "I"*i+axis+"I"*(3-i)
            a = p.push(fault, edges[j+1:])[1][0]
            end[a] += 1
            for rail in range(7):
                for present in p.XZ[a]:
                    m = present << rail
                    failures += int((m ^ b.FIX[b.SYN[m]]) != 0)
    hits = [sum(n for a, n in end.items() if a not in ("I", k)) for k in "XYZ"]
    return dict(end=dict(end), hits=hits, failures=failures, locations=7*sum(end.values()))


def scores(r):
    t = 1-2*r
    return ((1+t**160+2*t**80)/4, (1+t**142)/2)


def logical(r):
    probs = r**WEIGHT*(1-r)**(7-WEIGHT)
    return float(probs @ b.ODD[b.IND ^ b.FIX[b.SYN]])


def terminal(r, laps, offset=0):
    # Fourier inversion on the four Pauli outcomes of ONE physical output.
    tx, ty, tz = ((1-2*r)**j for j in faults(laps, "Z")["hits"])
    pi, px, py, pz = ((1+tx+ty+tz)/4, (1+tx-ty-tz)/4,
                      (1-tx+ty-tz)/4, (1-tx-ty+tz)/4)
    x, z = np.repeat(b.IND, 128), np.tile(b.IND, 128)
    prob = (pi**(7-WEIGHT[x | z])*px**WEIGHT[x & ~z]
            * py**WEIGHT[x & z]*pz**WEIGHT[z & ~x])
    a, c = x ^ b.FIX[b.SYN[x]], z ^ b.FIX[b.SYN[z] ^ offset]
    def mass(test):
        return float(prob[test].sum())
    # Phase checks alone leave an uncorrected bit syndrome. Define readout
    # on every syndrome sector via the same two logical Pauli observables.
    return dict(bell=mass((b.ODD[a] | b.ODD[c]) == 0),
                phase=mass((b.ODD[x] | b.ODD[c]) == 0),
                parity=mass(b.ODD[c] == 0), kept=mass((b.SYN[x] | b.SYN[c]) == 0),
                norm=abs(float(prob.sum())-1))


def dense(ell):
    # Coherence factor on |0><1| for the exact reduced channel of ONE block.
    cuts = []
    for i in range(4):
        bit = np.arange(16) >> (3-i) & 1
        diff = bit[None, :]-bit[:, None]
        cuts.append(np.where(diff > 0, ell, np.where(diff < 0, np.conj(ell), 1.)))
    gates = [(q.place(q.gate(), e, 4), cuts[e[0]]*cuts[e[1]]) for e in EDGES]
    def propagate(a):
        for u, factors in gates:
            a = q.act(a, u)*factors
        return a
    terms = [q.word(k+"III") for k in "XYZ"]
    data = np.stack(terms)
    # The independent parity preparation has only eleven laps to travel.
    data = np.concatenate((propagate(data), q.word("IXXX")[None]))
    for _ in range(11):
        data = propagate(data)
    diagonal = [float(np.vdot(a, t).real/16) for a, t in zip(data, terms+[terms[0]])]
    return (1+sum(diagonal[:3]))/4, (1+diagonal[3])/2
