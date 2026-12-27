"""Direct five-spin experiment in a computational basis with path zero at the low bit."""
from functools import lru_cache
import json
from pathlib import Path
import numpy as np
from . import passage as p, ring

D = Path(__file__).parent
GAPS, SPEEDS = (5, 17, 3, 3), (1, 2, 3, 5)
EDGES = ring.step(SPEEDS, GAPS)
INDEX = np.arange(32)


@lru_cache(None)
def lap():
    # Build the propagator by acting on the rows for each occupied basis bit.
    u = np.eye(32, dtype=complex)
    for i, j in EDGES:
        a, b = 1 << i, 1 << j
        u[((INDEX & a) != 0) & ((INDEX & b) != 0)] *= -1
        # Both quarter turns together. No Pauli lookup table.
        u = (u-1j*(u[INDEX ^ a]+u[INDEX ^ b])-u[INDEX ^ a ^ b])/2
    return u


def propagate(u, a):
    return u @ a @ u.conj().T


def prepare():
    a = np.zeros((32, 32), complex)
    for base in range(0, 16, 2):
        a[np.ix_([base, base+17], [base, base+17])] = 1/16
    return a


def subset(a, mask):
    # Reference always retained. Every discarded system index must match in bra and ket.
    kept = INDEX[(INDEX & (15 ^ mask)) == 0]
    gone = INDEX[(INDEX & (16 | mask)) == 0]
    return sum(a[np.ix_(kept+z, kept+z)] for z in gone)


def expose(a, i, mode):
    x = INDEX ^ (1 << i)
    z = 1-2*((INDEX >> i) & 1)
    flip = a[np.ix_(x, x)]
    phase = np.outer(z, z)
    if mode == "blank":
        return (a+flip)*(1+phase)/4
    other = {"X": flip, "Y": flip*phase, "Z": a*phase}
    return (a+other[mode])/2


def record(a):
    w = subset(a, 1)
    return dict(overlap=float(w[np.ix_([0, 3], [0, 3])].sum().real/2),
                read=float((1+np.trace(w[:, ::-1]).real)/2))


def locate(n):
    v = np.linalg.matrix_power(lap(), n)
    w = np.linalg.matrix_power(lap(), 12-n)
    a = propagate(v, prepare())
    err = np.linalg.norm(propagate(w, a)-prepare())
    table, changes = {}, []
    visible, sensitive = "", ""
    full = []
    for mask in range(16):
        k = "".join(str(i) for i in range(4) if (mask >> i) & 1)
        z = subset(a, mask)
        m = len(z)//2
        cross = z[:m, m:]
        components = [cross+cross.conj().T, cross-cross.conj().T, z[:m, :m]-z[m:, m:]]
        axes = "".join(letter for letter, diff in zip("XYZ", components)
                       if np.linalg.norm(diff) > 1e-10)
        if len(axes) == 3:
            full.append(k)
        if len(k) == 1 and axes:
            visible += k
        distance = abs(np.linalg.eigvalsh(z-np.eye(2*m)/(2*m))).sum()/2
        err = max(err, abs(distance-{0: 0., 1: .5, 3: .75}[len(axes)]))
        table[k or "empty"] = dict(axes=axes, trace=distance)
    smallest = min(full, key=len)
    assert all(set(smallest) <= set(k) for k in full)
    for i in range(4):
        data = {op: record(propagate(w, expose(a, i, op))) for op in ("blank", "X", "Y", "Z")}
        if data["blank"]["overlap"] < .99:
            sensitive += str(i)
        changes.append(data)
        # Discarding i leaves exactly the components recovered after replacement.
        others = "".join(str(j) for j in range(4) if j != i)
        remaining = table[others]["axes"]
        err = max(err, abs(data["blank"]["overlap"]-(1+len(remaining))/4),
                  abs(data["blank"]["read"]-(1+int("X" in remaining))/2))
    return dict(subsets=table, full=smallest, visible=visible, sensitive=sensitive,
                changes=changes, error=err, flags=["record"] if err > 1e-10 or sensitive != smallest else [])


def loss(r):
    # Retain exact counts of anticommuting opportunities.
    def count(word, n):
        hits = 0
        for edge in EDGES*n:
            _, word = p.push(word, (edge,))
            hits += sum(word[i] in "XY" for i in edge)
        return hits
    parity = count("IXXX", 11)
    counts = [count(letter+"III", 12) for letter in "XYZ"]
    expected = (1+sum((1-2*r)**j for j in counts))/4
    accuracy = (1+(1-2*r)**parity)/2
    a = prepare()
    for i, j in EDGES*12:
        for index in (i, j):
            sign = 1-2*((INDEX >> index) & 1)
            if index == i:
                # The controlled phase is diagonal. Rotate each participant before
                # its own noise, which commutes with the other participant's rotation.
                phi = 1-2*(((INDEX >> i) & 1)*((INDEX >> j) & 1))
                a = a*np.outer(phi, phi)
            other = INDEX ^ (1 << index)
            a = (a-1j*a[other]+1j*a[:, other]+a[np.ix_(other, other)])/2
            a = (1-r)*a+r*a*np.outer(sign, sign)
    old = json.loads((D/"handoff.json").read_text())["audit"]["effects"][str(r)][3]
    score = record(a)
    err = max(abs(score["overlap"]-expected), abs(accuracy-old))
    return dict(r=r, counts=counts, parity=parity, overlap=expected, reading=accuracy,
                error=err, flags=["loss"] if err > 1e-10 else [])
