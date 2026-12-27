"""Direct amplitudes, local detectors, distant reference and parked fields."""
from functools import reduce
from itertools import combinations
from math import cos, sin, pi
import numpy as np
from . import passage as p

I = np.eye(2, dtype=complex)
X = I[::-1]
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1., -1.])
P = dict(I=I, X=X, Y=Y, Z=Z)
BELL = (np.eye(4)+np.kron(X, X)-np.kron(Y, Y)+np.kron(Z, Z))/4


def tensor(*args):
    return reduce(np.kron, args)


def word(s):
    return tensor(*(P[k] for k in s))


def gate(error=0., phase=0.):
    theta = pi/4+error/2
    r = cos(theta)*I-1j*sin(theta)*X
    return tensor(r, r) @ np.diag([1., 1., 1., -np.exp(1j*phase)])


def place(u, paths, n):
    """Lift in the specified order. All other coordinates are spectators."""
    order = [*paths, *(i for i in range(n) if i not in paths)]
    v = tensor(u, np.eye(2**(n-len(paths))))
    axes = [order.index(i) for i in range(n)]
    return v.reshape((2,)*(2*n)).transpose(axes+[i+n for i in axes]).reshape(v.shape)


def reduced(rho, keep):
    n = len(rho).bit_length()-1
    order = [*keep, *(i for i in range(n) if i not in keep)]
    b = rho.reshape((2,)*(2*n)).transpose(order+[i+n for i in order])
    k = 2**len(keep)
    return b.reshape(k, -1, k, len(rho)//k).trace(axis1=1, axis2=3)


def act(rho, u):
    return u @ rho @ u.conj().T


def packet(h):
    return (np.eye(8)+(-1)**h*word("XXX"))/8


def receiver(kind, weight=1.):
    if kind == "plus":
        return tensor(I+X, I+X)/4
    if kind == "empty":
        return np.eye(4)/4
    if kind in ("equal", "opposite"):
        return (np.eye(4)+(1 if kind == "equal" else -1)*word("XX"))/4
    if kind == "ready":
        return (np.eye(4)+word("XX")-weight*(word("YZ")+word("ZY")))/4
    raise ValueError(kind)


def detector(spin, angle=0.):
    # A two-state detector starts blank, and toggles on the negative eigenvalue.
    x = cos(angle)*X+sin(angle)*Z
    measure = (tensor(I+x, I)+tensor(I-x, X))/2
    joint = act(tensor(spin, (I+Z)/2), measure)
    return reduced(joint, [1]).diagonal().real.tolist()


def source(edges):
    score, rest, error = np.zeros(3), 0., 0.
    k = 3-sum(edges[0])
    others = [i for i in range(3) if i != k]
    for h in (0, 1):
        a = packet(h)
        for sub in combinations(range(3), 2):
            error = max(error, np.linalg.norm(reduced(a, sub)-np.eye(4)/4))
        for i, j in edges:
            a = act(a, place(gate(), (i, j), 3))
        for i in range(3):
            score[i] += detector(reduced(a, [i]))[h]/2
        rest = max(rest, np.linalg.norm(reduced(a, others)-np.eye(4)/4))
        error = max(error, np.linalg.norm(a-(np.eye(8)+(-1)**h*place(X, [k], 3))/8))
    return dict(order=edges, read=score.tolist(), rest=rest, error=error)


def intervene(a, path, op):
    n = len(a).bit_length()-1
    def transform(v):
        return act(a, place(v, [path], n))
    if op == "flip":
        return transform(Z)
    if op == "copy":
        # X record leaves on an isolated qubit. Trace its unread alternatives.
        return (a+transform(X))/2
    if op == "blank":
        # SWAP with a fresh maximally mixed spin, keeping old spin out of reach.
        return (a+transform(X)+transform(Y)+transform(Z))/4
    if op != "none":
        raise ValueError(op)
    return a


def channel(kind, edges=p.TRI, intervention="none", weight=1., error=0., phase=0., noise=0.):
    """An isolated reference and three particles. Incoming unknown spin is path 0."""
    fresh = receiver(kind, weight)
    a = tensor(BELL, fresh)
    ops = []
    for edge in edges:
        pair = [k+1 for k in edge]
        u = place(gate(error, phase), pair, 4)
        ops.append(u)
        a = act(a, u)
        if noise:
            for i in pair:
                a = (1-noise)*a+noise*act(a, place(Z, [i], 4))
    a = intervene(a, 3, intervention)
    pair = reduced(a, [0, 3])
    overlap = np.trace(pair@BELL).real
    matrix = [[float(np.trace(pair@tensor(l.T, r)).real) for l in (I, X, Y, Z)]
              for r in (I, X, Y, Z)]
    for u in reversed(ops):
        a = act(a, u.conj().T)
    back = np.trace(reduced(a, [0, 1])@BELL).real
    return dict(overlap=overlap, read_x=.5*(1+matrix[1][1]), matrix=matrix,
                purity=float(np.trace(pair@pair).real), **{"return": back},
                drift=abs(np.trace(pair)-1), negative=max(0., -np.linalg.eigvalsh(pair)[0]))


def flight():
    # Physical time grid for the nominal integral velocities. All denominators
    # of non-coincident crossings divide twelve. No gate reads an event list.
    x, v = [12*r for r in p.X0], [1+s for s in p.V0]
    for t in range(1, 25*12+1):
        x = [r+s for r, s in zip(x, v)]
        sites = {}
        for i, cell in enumerate(x):
            sites.setdefault(cell, []).append(i)
        for cell, occupants in sites.items():
            assert len(occupants) <= 2
            if len(occupants) == 2:
                yield t, tuple(occupants)
            if t == 25*12 and cell == 39*12:
                yield t, tuple(occupants)


def whole(kind, op="none", error=0., phase=0., noise=0., angle=0.):
    """Project the detector after an uninterrupted flight. H is used only in scoring."""
    states = [tensor(packet(h), receiver(kind)) for h in (0, 1)]
    checks, record, rate, count = 0., [], 0., 0
    for t, paths in flight():
        if len(paths) == 1:
            for h, a in enumerate(states):
                record.append(detector(reduced(a, paths), angle))
                rate += record[-1][h]/2
            continue
        count += 1
        u = place(gate(error, phase), paths, 5)
        for h, a in enumerate(states):
            a = act(a, u)
            if noise:
                for i in paths:
                    a = (1-noise)*a+noise*act(a, place(Z, [i], 5))
            if count == 3 and op != "none":
                a = intervene(a, 2, op)
            checks = max(checks, abs(np.trace(a)-1), np.linalg.norm(a-a.conj().T),
                         -np.linalg.eigvalsh(a)[0])
            states[h] = a
    assert count == 6 and len(record) == 2
    diff = reduced(states[0]-states[1], (0, 1, 2))
    return dict(rate=rate, records=record, rest=np.linalg.norm(diff), error=checks)


def edge_check(edges):
    """Compare the dense five-spin product to signed propagation on all target terms."""
    u = np.eye(32, dtype=complex)
    for edge in edges:
        u = place(gate(), edge, 5) @ u
    discrepancy = 0.
    for initial in ("XXXII", "XXXXX", "IIIXX"):
        sign, name = p.push(initial, edges)
        discrepancy = max(discrepancy, np.linalg.norm(act(word(initial), u)-sign*word(name)))
    return discrepancy
