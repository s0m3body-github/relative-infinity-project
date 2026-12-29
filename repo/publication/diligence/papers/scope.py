"""Bancal score orbit and an independent 64-corner completion program."""

from functools import lru_cache, reduce
from itertools import product
import numpy as np
from . import bancal as b

# 81 moments, one of {identity, spin 0, spin 1} at each station.
ONE = np.array([[1, 1, 0], [1, -1, 0], [1, 0, 1], [1, 0, -1]])
MAP = reduce(np.kron, [ONE] * 4).reshape((2,) * 8 + (81,))
MAP = MAP.transpose(0, 2, 4, 6, 1, 3, 5, 7, 8)
F = MAP / 16
S = b.score(MAP) // 16
WORDS = np.array(list(product(range(3), repeat=4)))
FLIPS = np.array(list(b.bits(8))).reshape(-1, 4, 2)


def probabilities(v):
    return F @ v


def moments(q):
    # The columns of the unscaled map are orthogonal.
    m = MAP.reshape(256, -1)
    return 16 * (q.ravel() @ m) / (m * m).sum(axis=0)


def relabellings():
    """Permute within the early and late pairs, then relabel inputs and outcomes."""
    signs = np.pad(FLIPS, ((0, 0), (0, 0), (1, 0)))
    multipliers = (-1) ** signs[:, np.arange(4), WORDS].sum(axis=2)
    for ad, bc in b.bits(2):
        axes = [3 if ad else 0, 2 if bc else 1, 1 if bc else 2, 0 if ad else 3]
        for swaps in b.bits(4):
            w = WORDS[:, axes]
            w = np.where((w > 0) & np.array(swaps), 3 - w, w)
            yield axes, swaps, multipliers * S.reshape((3,) * 4)[tuple(w.T)]


@lru_cache(None)
def orbit():
    blocks = [scores for _, _, scores in relabellings()]
    return np.unique(np.vstack(blocks).astype(np.int8), axis=0)


def substitution(score):
    """Images of A0,A1,...,D1 in the original expression."""
    for axes, swaps, rows in relabellings():
        hits = np.flatnonzero((rows == score).all(axis=1))
        if hits.size:
            flip = FLIPS[hits[0]]
            return [
                "-" * int(flip[j, t]) + "ABCD"[j] + str(t)
                for j, k in zip(axes, swaps)
                for t in (k, 1 - k)
            ]
    raise ValueError("outside the Bancal orbit")


def scores(q):
    return orbit() @ moments(q)


def extension(q):
    """Build a signed no-signalling table from consistent ABD and ACD marginals."""
    if q.shape != (2,) * 8 or not np.isfinite(q).all():
        raise ValueError("expected finite xyzwabcd data")
    abd = q.sum(axis=6, keepdims=True)
    acd = q.sum(axis=5, keepdims=True)
    ad = abd.sum(axis=5, keepdims=True)
    t = abd / 2 + acd / 2 - ad / 4
    if (
        min(abd.min(), acd.min()) < -1e-10
        or np.abs(ad.sum(axis=(4, 7)) - 1).max() > 1e-10
        or any(
            np.abs(np.diff(t.sum(axis=i + 4), axis=i)).max() > 1e-10 for i in range(4)
        )
    ):
        raise ValueError("invalid or signalling kept marginals")
    return t


@lru_cache(None)
def constraints():
    # A (h,delta) <= G moments, h = P(a,0,0,d | x,y,z,w).
    h = np.eye(65)[:64].reshape((2,) * 6 + (65,))
    rows = []
    for x, w, a, d in b.bits(4):
        t = F[x, :, :, w, a, :, :, d]
        m = t[0, 0].sum(axis=(0, 1))
        block = h[x, w, a, d]
        for y, z in b.bits(2):
            u = t[y, 0, 0, :].sum(axis=0)
            v = t[0, z, :, 0].sum(axis=0)
            k = block[y, z]
            ch = block.sum(axis=(0, 1)) - 2 * block[1 - y, 1 - z]
            rows.extend(
                [
                    (-k, m * 0),
                    (-k, m - u - v),
                    (k, u),
                    (k, v),
                    (ch, u + v),
                    (-ch, m - u - v),
                ]
            )
    for i in (0, 1):  # omit A or D and sum over its outcome
        diff = -np.diff(h.sum(axis=i + 2), axis=i).take(0, axis=i)
        for other, y, z in b.bits(3):
            for signs in product((-2, 2), repeat=2):
                row = np.array(signs) @ diff[other, :, y, z]
                row[-1] = -1
                rows.append((row, m * 0))
    a, g = map(np.array, zip(*rows))
    return a, g


def solve(q):
    """Minimize the largest triple variation using positivity and all eight CH bounds."""
    from scipy.optimize import linprog

    a, g = constraints()
    rhs = g @ moments(extension(q))
    cost = np.eye(65)[-1]
    r = linprog(
        cost,
        a,
        rhs,
        bounds=(None, None),
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if not r.success:
        raise ArithmeticError(r.message)
    dual = r.ineqlin.marginals
    if (
        max(
            (a @ r.x - rhs).max(),
            dual.max(),
            abs(a.T @ dual - cost).max(),
            abs(dual @ rhs - r.fun),
        )
        > 1e-8
    ):
        raise ArithmeticError("primal or dual residual")
    return r.fun, dual @ g


def exposed(score, angles):
    """Top eigenstate for a moment functional with real projective qubit settings."""
    z = np.diag([1.0, -1.0])
    x = np.fliplr(np.eye(2))
    dev = [np.array([np.eye(2), z, np.cos(a) * z + np.sin(a) * x]) for a in angles]
    op = np.einsum(
        "ijkl,iab,jcd,kef,lgh->acegbdfh", score.reshape((3,) * 4), *dev, optimize=True
    ).reshape(16, 16)
    e, states = np.linalg.eigh(op)
    psi = states[:, -1]
    obs = [
        np.array([np.eye(2) + z, np.eye(2) - z, np.eye(2) + m[2], np.eye(2) - m[2]]) / 2
        for m in dev
    ]
    q = np.einsum(
        "aceg,bdfh,iab,jcd,kef,lgh->ijkl",
        psi.reshape((2,) * 4),
        psi.reshape((2,) * 4),
        *obs,
        optimize=True
    )
    return q.reshape((2,) * 8).transpose(0, 2, 4, 6, 1, 3, 5, 7), psi, e[-1]


def cluster():
    """Ideal linear cluster with the measurements of Li et al. (2026), Eq. 5."""
    psi = np.array([(-1) ** (a * k + k * c + c * d) / 4 for a, k, c, d in b.bits(4)])
    x = np.fliplr(np.eye(2))
    z = np.diag([1.0, -1.0])
    dev = [(x, z), ((z + x) / np.sqrt(2), (z - x) / np.sqrt(2)), (z, x), (x, z)]
    q = np.empty((2,) * 8)
    for k in b.bits(8):
        eff = [(np.eye(2) + (-1) ** o * d[t]) / 2 for d, t, o in zip(dev, k[:4], k[4:])]
        q[k] = psi @ reduce(np.kron, eff) @ psi
    return q


def lc_score():
    v = np.zeros((3,) * 4)
    for key in [(1, 1, 0, 0), (1, 2, 0, 0), (2, 1, 0, 1)]:
        v[key] = 1
    v[2, 2, 0, 1] = -1
    v[0, 0, 1, 1] = v[1, 0, 2, 2] = 2
    return v.ravel()
