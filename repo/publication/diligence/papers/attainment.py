"""Exact quantum inputs and witnesses for the four-station comparison."""

import json
from pathlib import Path
from functools import reduce
from math import prod
from flint import fmpq
import numpy as np

from . import bancal as b, scope as s, exact

HIGH = dict(
    psi=[
        -16278348,
        -21957039,
        33620440,
        18822630,
        40125354,
        -8907703,
        13639386,
        -46396883,
        -7382680,
        0,
        -53669771,
        0,
        18197953,
        0,
        -21773146,
        0,
    ],
    bases=[[10**8, 56739255], [10**8, 97122037], [1, 1], [1, 1]],
)

COUNTER = dict(
    psi=[-7, 0, 0, -7, -3, 0, 0, -3, -3, 0, 0, 2, 6, 1, -1, -6],
    bases=[[1, 1]] * 4,
)


def integers(spec):
    """Amplitude squared numerators. Setting 0 is Z. Setting 1 has rows (c,s), (-s,c)."""
    state = np.array(spec["psi"], dtype=object)
    settings = [
        [np.eye(2, dtype=object), np.array([[c, t], [-t, c]], dtype=object)]
        for c, t in spec["bases"]
    ]
    scales = [c * c + t * t for c, t in spec["bases"]]
    den = sum(x * x for x in state) * prod(scales)
    q = np.empty((2,) * 8, dtype=object)
    for k in b.bits(4):
        amp = reduce(np.kron, [d[j] for d, j in zip(settings, k)]) @ state
        q[k] = (amp**2 * prod(m for j, m in zip(k, scales) if not j)).reshape((2,) * 4)
    return q, den


def quantum(spec):
    q, den = integers(spec)
    return np.array([exact.E(fmpq(x, den)) for x in q.flat], dtype=object).reshape(
        q.shape
    )


def orbit_max(spec):
    q, den = integers(spec)
    m = s.MAP.reshape(256, 81).astype(object)
    num = (q.ravel() * 16) @ m
    norm = (m * m).sum(axis=0)
    if any(num % norm):
        raise ValueError("nonintegral moment numerator")
    nums = s.orbit().astype(int).astype(object) @ (num // norm)
    top = int(nums.argmax())
    return fmpq(nums[top], den), top


def cluster_floor(q):
    total = exact.E(0)
    for word, c in zip(s.WORDS, s.lc_score().astype(int)):
        if c:
            t = q[tuple(int(k == 2) for k in word)]
            for k in b.bits(4):
                total += t[k] * (int(c) * (-1) ** sum(o for i, o in zip(word, k) if i))
    return (total - 6) * fmpq(1, 8)


def four(q):
    """Propose an optimal basis with each remaining contrast at most a third."""
    basis = b.best(q.astype(float), return_basis=True, quiet=[1, 3])
    return exact.validate(q, basis)


def completion(r, v):
    """A conditional-local completion for two independently scaled cluster blocks."""
    k = max(0.0, r + v - 1)
    ell = min(0.5, k)
    p = np.empty((2,) * 8)
    for key in b.bits(8):
        x, y, z, w = key[:4]
        a, u, c, d = [(-1) ** j for j in key[4:]]
        sign = (-1) ** y
        if not (x and w):
            mb = r * (a if x == 0 else sign * a * d)
            mc = (d if w == 0 else a * d) * v if z == w else 0
            bc = k * (a * d if x == w else d if w else sign * a) if z == w else 0
        else:
            mb = mc = 0
            bc = ell * (d if z else sign * a)
        p[key] = (1 + u * mb + c * mc + u * c * bc) / 16
    return p


def threshold(q, *, cluster=False, columns=None):
    """Clear the visibility denominator before doing algebra in the radical basis."""
    limit = 6 if cluster else 7
    score = 6 + 8 * cluster_floor(q) if cluster else b.score(q)
    if (score - limit).sign() <= 0:
        raise ValueError("the pure point must violate the inequality")
    extra = (score - limit) * fmpq(1, 16)
    t = np.array([v * limit + extra for v in q.flat], dtype=object).reshape(q.shape)
    if columns is None:
        columns = b.best(t.astype(float) / float(score), return_basis=True)["columns"]
    basis = dict(columns=columns, faces=list(range(64)))
    return exact.reconstruct(t, basis, exact.E(0), mass=score)


def cluster_max():
    """Enumerate Bancal forms on the six nonzero kept cluster moments."""
    c = s.lc_score().astype(int)
    locks = s.orbit() @ (c == 2).astype(int)
    chsh = s.orbit() @ (c * (abs(c) == 1))
    candidates = set(zip(locks.tolist(), chsh.tolist()))
    if (4, 4) not in candidates or any(
        (2 * (4 - a) + (4 - d) * exact.R).sign() < 0 for a, d in candidates
    ):
        raise ValueError("unexpected maximum on the ideal cluster")
    return 4 + 2 * exact.R


def verify():
    """Reconstruct the archived witnesses without an optimizer."""
    bundle = json.loads(Path(__file__).with_name("attainment.json").read_text())
    issued = json.loads(Path(__file__).with_name("sharp.json").read_text())
    printed = exact.state()
    if exact.validate(printed, issued["basis"]) != issued:
        raise ValueError("the issued certificate changed")
    result = {}
    for key, q in (
        ("printed", printed),
        ("high", quantum(HIGH)),
        ("zx", quantum(COUNTER)),
    ):
        item = bundle[key]
        threshold_cols = item["threshold"]
        if not isinstance(threshold_cols, list):
            raise ValueError("missing threshold columns")
        boundary = threshold(q, cluster=key == "zx", columns=threshold_cols)
        if boundary["tight"] != 32:
            raise ValueError("threshold signal")
        if key == "zx":
            cost = cluster_floor(q)
            top, index = orbit_max(COUNTER)
            score = 6 + 8 * cost
            if len(s.orbit()) != 8192 or 203 * top != 1431 or 203 * score != 1367:
                raise ValueError("counterexample scores changed")
            if not item["minimum"].get("hide_pair"):
                raise ValueError("missing counterexample pair constraint")
            row = dict(
                max_bancal=str(top),
                substitution=s.substitution(s.orbit()[index]),
                pair_hidden=float(cost),
            )
        else:
            cost = exact.floor(q)
            score = b.score(q)
            if item["minimum"].get("quiet") != [1, 3] or not item["hidden"].get(
                "hide_pair"
            ):
                raise ValueError("missing secondary constraints")
            hidden = exact.reconstruct(q, item["hidden"], 2 * cost)
            row = dict(pair_hidden=float(2 * cost), hidden_columns=hidden["support"])
        proof = exact.reconstruct(q, item["minimum"], cost)
        if key != "zx" and proof["tight"] != 4:
            raise ValueError("expected exactly four maximizing contrasts")
        row.update(
            score=float(score),
            minimum=float(cost),
            coefficients=proof["radical_coefficients"],
            columns=proof["support"],
            threshold_columns=boundary["support"],
        )
        result[key] = row
    result["cluster_max_bancal"] = float(cluster_max())
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
