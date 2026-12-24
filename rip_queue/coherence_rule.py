"""Finite energy sharing during a hydrogen encounter, in atomic units."""

from functools import lru_cache
import numpy as np
from quantum.electron_current.collision_light.response.distorted_return import (
    encounter_spectrum as spec,
)
from . import transit_rule as tr

C = tr.C
rp = tr.rp
# Hypothetical half-widths. No fitted detector width or orbital spacing.
BALMER = spec.SCALES["balmer-alpha"][1] / tr.gp.ds.es.HARTREE
LYMAN = spec.SCALES["lyman-alpha"][1] / tr.gp.ds.es.HARTREE
SCALES = {"slow": BALMER / (2 * np.pi), "balmer": BALMER / 2, "lyman": LYMAN / 2}


def band(eps, kinetic, scale):
    if np.any(np.asarray(scale) < 0) or not np.isfinite(scale).all():
        raise ValueError("Invalid spread")
    return np.maximum(0.0, np.minimum(np.minimum(eps, kinetic), scale))


def momentum(k):
    return np.sqrt(k * (2 + k / C**2))


def shift(k, width, z):
    if np.any(np.abs(z) > 1) or np.any(width < 0) or np.any(width > k):
        raise ValueError("Unavailable energy")
    # Rationalize the momentum difference at narrow widths.
    h = -z * width
    den = momentum(k + h) + momentum(k)
    return h * (2 + (2 * k + h) / C**2) / np.where(den > 0, den, 1.0)


@lru_cache(maxsize=12)
def nodes(order):
    if order == "pair":
        return np.array([-1.0, 1.0]), np.array([0.5, 0.5])
    if not isinstance(order, int) or order < 2:
        raise ValueError(order)
    x, w = np.polynomial.legendre.leggauss(order)
    return x, w / w.sum()


def fresh(phase, w):
    t = np.einsum("i,i...->...", w, np.exp(1j * phase))
    return np.minimum(abs(t), 1.0), np.angle(t)


def evaluate(d, shape, laws, rates, x, weights, scales, order, spin=False):
    """Average intensities after the full coherent solve, or release on every leg."""
    p = rp.Profile(d, shape)
    if not np.all(rp.RESOLVED[laws]):
        raise ValueError("Need individually resolved momenta")
    a, phase, u = p.inputs(laws, rates)
    L = shape.radius * np.where(rp.ARC[laws], np.pi, 1.0)[:, None, None, None]
    mom = p.wave[1] / shape.radius
    eps, _ = tr.orbital(d, p)
    kinetic = mom * mom / (1 + np.sqrt(1 + (mom / C) ** 2))
    widths = band(eps, kinetic, np.asarray(scales)[:, None, None, None])
    z, w = nodes(order)
    dp = shift(kinetic, widths, z[:, None, None, None, None])
    parts = []
    worst = 0.0

    def detect(delta, loss):
        nonlocal worst
        err = abs((abs(p.b + delta) ** 2 + loss).sum(axis=-1) - 1.0).max()
        if not err < 1e-8:
            raise ArithmeticError("Unbalanced open exits")
        worst = max(worst, err)
        y = tr.detector(
            d, p, delta.reshape(-1, *p.b.shape), loss.reshape(-1, *p.b.shape), spin
        )
        return y.reshape(*delta.shape[:-3], *y.shape[1:])

    for off in x:
        base = phase + off * L * mom
        v = dp[:, :, None] * L * (1 + off)
        q, t = fresh(v, w)
        reset = detect(*tr.solve(p.b, a, base + t, u, q))
        frozen = 0.0
        for first in range(0, len(w), 4):
            pick = slice(first, first + 4)
            delta = rp.return_delta(p.b, a, base + v[pick], u)
            vals = detect(delta, np.zeros_like(delta.real))
            frozen += np.einsum("i,i...->...", w[pick], vals)
        parts.append(np.stack((frozen, reset), axis=1))
    value = np.einsum("fx,xskl...->skfl...", weights, np.stack(parts), optimize=True)
    return (
        value.reshape(len(scales) * 2, len(weights), len(laws), *value.shape[4:]),
        worst,
    )
