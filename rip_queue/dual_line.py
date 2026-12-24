"""Two orthogonal open modes attached to finite flight paths in atomic units."""

from itertools import product

import numpy as np

from . import echo_store as es

PAIRS = [
    (es.Shape(i, 0, 1, a), es.Shape(j, 0, 0, b))
    for i, j, a, b in product(range(6), range(6), range(5), range(5))
]


def junction(angle, sign):
    """Reciprocal end reflection. A positive angle moves power between lines."""
    if np.any(abs(np.asarray(sign)) != 1):
        raise ValueError("Invalid reflection")
    c, s = np.cos(angle) * sign, np.sin(angle) * sign
    return np.stack((np.stack((c, s), -1), np.stack((s, -c), -1)), -2)


def trace(incident, r, delays, m):
    """One delay in each direction per branch. No incident energy from the far ends."""
    if len(delays) != 2 or min(delays) < 1 or np.any((r < 0) | (r > 1)):
        raise ValueError("Invalid line")
    np.testing.assert_allclose(m.T @ m, np.eye(2), atol=1e-14)
    t = np.sqrt(1 - r * r)
    out = np.zeros_like(incident, dtype=complex)
    stored = np.zeros(len(out))
    a, b = ([np.zeros(d, complex) for d in delays] for _ in range(2))
    for k, x in enumerate(incident):
        z = -m @ [v[k % len(v)] for v in a]
        y = np.array([v[k % len(v)] for v in b])
        out[k] = r * x + t * y
        for line, value in zip(a + b, np.r_[t * x - r * y, z], strict=True):
            line[k % len(line)] = value
        stored[k] = sum(np.vdot(v, v).real for v in a + b)
    return out, stored


def response(r, z):
    """R - T Z (I-R Z)^-1 T, including the direct term. Last axes index modes."""
    x, y = np.moveaxis(r, -1, 0)
    a, b, d = z[..., 0, 0], z[..., 0, 1], z[..., 1, 1]
    det = a * d - b * b
    den = (1 - x * a) * (1 - y * d) - x * y * b * b
    dark = (b == 0) & (((x == 1) & (a == 1)) | ((y == 1) & (d == 1)))
    den = np.where(((x == 1) & (y == 1)) | dark, 1.0, den)
    c = -np.sqrt((1 - x * x) * (1 - y * y)) * b / den
    h = x - (1 - x * x) * (a - y * det) / den
    k = y - (1 - y * y) * (d - x * det) / den
    if np.any(dark):
        h = np.where(dark, es.factor(a, x), h)
        k = np.where(dark, es.factor(d, y), k)
    return np.stack((np.stack((h, c), -1), np.stack((c, k), -1)), -2)


def erased(r, m, power):
    """Total incoherent return power for independent dephasing at each passage."""
    # Sum T^2 B (I-R^2 B)^-1 T^2 with B the stochastic transition at the far end.
    p, q = np.moveaxis(1 - r * r, -1, 0)
    h = m[..., 0, 1] ** 2
    d = (1 - h) * p * q + h * (p + q - p * q)
    cross = np.divide(p * q * h, d, where=d > 0, out=np.zeros_like(d))
    x, y = np.moveaxis(power, -1, 0)
    return np.stack(
        (
            np.maximum(p - cross, 0) * x + cross * y,
            cross * x + np.maximum(q - cross, 0) * y,
        ),
        -1,
    )


def channels(w, pair, j):
    """Keep the original equal-radius port and remove its overlap from the other."""
    u = w["outgoing"] @ np.stack([es.port(shape, j) for shape in pair], axis=-1)
    first, second = np.moveaxis(u, -1, 0)

    def normalize(v):
        g = np.sum(abs(v) ** 2, axis=-1)
        good = g > 1e-20
        return v / np.sqrt(np.where(good, g, 1.0))[:, None] * good[:, None], np.where(
            good, g / 8, 0.0
        )

    a, x = normalize(first)
    b, y = normalize(second - a * np.sum(a.conj() * second, axis=1)[:, None])
    v = np.stack((a, b), axis=-1)
    g = np.stack((x, y), axis=-1)
    dot = np.sum(v.conj() * w["start"][:, :, None], axis=1)
    if (
        np.max(abs(np.sum(a.conj() * b, axis=1))) > 1e-9
        or np.max(abs(dot + v[:, 0])) > 1e-8
    ):
        raise ArithmeticError("Inconsistent reciprocal basis")
    return v, g, dot
