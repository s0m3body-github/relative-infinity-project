"""A uniform signalling ceiling from a proportional correction to CHSH."""

import json
import numpy as np
from . import bancal, attainment, scope


CAP = (np.sqrt(2) - 1) / (2 + np.sqrt(2))
CLUSTER = (np.sqrt(2) - 1) / 4
PARITY = np.array([[1, -1], [-1, 1]])
SIGNS = np.array([s for s in bancal.bits(4) if sum(s) % 2]).reshape(-1, 2, 2)
SIGNS = 1 - 2 * SIGNS


def vertices():
    """The 16 local and eight PR vertices for two binary settings on both sides."""
    for u, v, r, s in bancal.bits(4):
        q = np.zeros((2,) * 4)
        for y, z in bancal.bits(2):
            q[y, z, (u, v)[y], (r, s)[z]] = 1
        yield q
    for s in SIGNS:
        yield (1 + s[:, :, None, None] * PARITY) / 4


def correlation(q):
    return (q * PARITY).sum(axis=(-1, -2))


def maximum(e):
    return (SIGNS * e).sum(axis=(1, 2)).max()


def localize(q):
    """Preserve both one-site marginals of a normalized no-signalling BC table."""
    e = correlation(q)
    scores = (SIGNS * e).sum(axis=(1, 2))
    i = int(scores.argmax())
    if scores[i] <= 2:
        return q.copy()
    fraction = (scores[i] - 2) / (4 + scores[i])
    shift = -fraction * (SIGNS[i] + e)
    return q + shift[:, :, None, None] * PARITY / 4


def error(q, p):
    return abs(correlation(p) - (1 - CAP) * correlation(q)).max()


def complete(q):
    """Apply the upper witness to the four-station axes xyzwabcd."""
    if (
        q.shape != (2,) * 8
        or not np.isfinite(q).all()
        or q.min() < -1e-12
        or abs(q.sum(axis=(4, 5, 6, 7)) - 1).max() > 1e-12
        or bancal.signal(q)["maximum"] > 1e-12
    ):
        raise ValueError("expected a full no-signalling table")
    p = np.zeros_like(q, dtype=float)
    for x, w, a, d in bancal.bits(4):
        t = q[x, :, :, w, a, :, :, d]
        mass = t[0, 0].sum()
        if mass <= 0:
            continue
        conditional = t / mass
        out = localize(conditional)
        if mass * (maximum(correlation(conditional)) - 2 * np.sqrt(2)) > 1e-12:
            raise ValueError("conditional CHSH exceeds the quantum bound")
        p[x, :, :, w, a, :, :, d] = mass * out
    return p


def steering_control():
    """Two decompositions of the same state on span{Phi+,Psi-}. D always outputs 0."""
    q = np.zeros((2,) * 8)
    p = 2 - np.sqrt(2)
    for x, w, a in bancal.bits(3):
        sign = (-1) ** x
        if a == 0:
            mass, u, v = p, sign / np.sqrt(2), 1 / np.sqrt(2)
        else:
            mass, u, v = 1 - p, -sign, 0.0
        e = np.array([[u, v], [-v, u]])
        q[x, :, :, w, a, :, :, 0] = mass * (1 + e[:, :, None, None] * PARITY) / 4
    return q


def examples():
    tables = {
        "printed": bancal.born(),
        "high": attainment.quantum(attainment.HIGH).astype(float),
        "zx": attainment.quantum(attainment.COUNTER).astype(float),
        "cluster": scope.cluster(),
    }
    tables["zx_95"] = 0.95 * tables["zx"] + 0.05 / 16
    tables["steering_control"] = steering_control()
    result = {}
    for name, q in tables.items():
        out = complete(q)
        result[name] = dict(
            minimum=scope.solve(q)[0],
            constructed=bancal.signal(out)["maximum"],
            maximum_bancal=scope.scores(q).max(),
        )
    return result


if __name__ == "__main__":
    print(json.dumps(examples(), indent=2))
