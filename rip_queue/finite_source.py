"""Finite radial support in the real reaction matrix of a returning source."""

from copy import copy
from functools import lru_cache, partial
import numpy as np
from scipy.special import roots_legendre
from . import packet_study as st, two_source as ts

es = ts.es
pr = st.pr
WIDTHS = {"full": 1.0, "slow": 1.0 / es.C}


@lru_cache(maxsize=32)
def nodes(order):
    return roots_legendre(order)


def density(x, d, neighbor):
    def f(t):
        return np.maximum(0.0, 1 - t * t) ** 2

    return (f(x + d) + neighbor * f(x - d)) ** 2


@lru_cache(maxsize=48)
def geometry(i, neighbor):
    d = float(es.R[i + 1] - es.R[i]) / 2 if neighbor else 0.0
    cuts = np.unique([a + b for a in (-d, d) for b in (-1.0, 1.0)])
    v, w = nodes(8)
    norm = sum(
        (b - a) / 2 * (w @ density((a + b + (b - a) * v) / 2, d, neighbor))
        for a, b in zip(cuts, cuts[1:])
    )
    return cuts, d, norm


def impedance(shape, p, arc, sign, width, order=16):
    return integral(
        shape.i, shape.neighbor, float(p), int(arc), int(sign), float(width), order
    )


@lru_cache(maxsize=65536)
def integral(i, neighbor, p, arc, sign, width, order):
    """PV of cotangent. Pair opposite offsets around every pole before integrating."""
    if (
        p <= 0
        or not 0 <= width <= 1
        or order < 5
        or sign not in (0, 1)
        or arc not in (0, 1)
    ):
        raise ValueError("Invalid radial return")
    shape = es.Shape(i, neighbor, 0, 0)
    k = p * (np.pi if arc else 1.0)
    phase = k * shape.radius + sign * np.pi / 2
    if not width:
        return 1 / np.tan(phase)
    cuts, d, norm = geometry(i, neighbor)
    step = k * width
    lo, hi = (phase + step * cuts[[0, -1]]) / np.pi
    val = 0.0
    v, w = nodes(order)
    for m in range(int(np.ceil(lo - 0.5)), int(np.floor(hi + 0.5)) + 1):
        # Integrate in radial coordinates. The weight vanishes outside support.
        center = (m * np.pi - phase) / step
        limit = np.pi / (2 * step)
        edges = np.unique(np.clip(np.r_[0.0, abs(cuts - center), limit], 0.0, limit))
        # A knot just outside the pole leaves a short 1/t shoulder.
        if len(edges) > 2:
            extra = []
            for left, right in zip(edges[1:], edges[2:]):
                while 3 * left < right:
                    left *= 3
                    extra.append(left)
            edges = np.sort(np.r_[edges, extra])
        for a, b in zip(edges, edges[1:]):
            if center + a > cuts[-1] and center - a < cuts[0]:
                continue
            t = (a + b + (b - a) * v) / 2
            diff = density(center + t, d, neighbor) - density(center - t, d, neighbor)
            val += (b - a) / 2 * (w @ (diff / np.tan(step * t)))
    return val / norm


def laws(kind):
    if kind not in ("two", "supply"):
        raise ValueError(kind)
    return ts.LAWS if kind == "two" else pr.LAWS


def scatter(waves, kind, width, i, law, rate, order=32):
    """Solve the full complex scattering problem for each incident wave."""
    if rate < 0:
        raise ValueError("Negative strength")
    two = kind == "two"
    if two:
        exc, arc, x, y, spin = laws(kind)[law]
        shape = ts.PAIRS[i][0]
    else:
        group, arc, x, mode, spin = laws(kind)[law]
        shape = es.SHAPES[i]
    delta, release = {}, {}
    for j, w in waves.items():
        p = ts.momenta(w)
        q = [impedance(shape, p[0], arc, x, width, order)]
        if two:
            q.append(impedance(shape, p[exc], arc, y, width, order))
            o = w["outgoing"] @ ts.sources(i, j)
        else:
            o = (w["outgoing"] @ es.port(shape, j))[..., None]
            momenta, angle, groups = pr.channels(w, j)
            phase = shape.radius * (np.pi if arc else 1.0) * momenta + x * np.pi / 2
        b = w["start"]
        d = np.zeros_like(b)
        for s in (0, 1):
            if not pr.SPIN[spin, s]:
                continue
            v = o[s]
            power = (abs(v) ** 2).sum(axis=0)
            coef = np.where(
                power > 1.0e-20, rate * np.asarray(q) / (16 + rate * power), 0.0
            )
            A = (v * coef) @ v.conj().T
            left = np.eye(len(v)) + 1j * A
            z = 2 * np.linalg.solve(left, b[s]) - b[s]
            if not two:
                z[1:] = pr.direct(
                    z[1:], v[1:, 0], angle, phase, groups[group], mode, rate
                )
            d[s] = z - b[s]
        if max(abs((abs(b + d) ** 2 - abs(b) ** 2).sum(axis=1))) > 1.0e-8:
            raise ArithmeticError("Unbalanced scattering")
        delta[j] = d[None]
        release[j] = np.zeros_like(d.real)
    return delta, release


class Two(ts.Bank):
    def __init__(self, waves, shape_ids, width, order):
        super().__init__(waves, shape_ids)
        self.q = np.array(
            [
                [
                    [
                        [
                            impedance(ts.PAIRS[k][0], p, a, s, width, order)
                            for s in (0, 1)
                        ]
                        for a in (0, 1)
                    ]
                    for p in self.p
                ]
                for k in self.ids
            ]
        )

    def coefficients(self, ids, laws, rates):
        exc, arc, x, y, spin = ts.LAWS[laws].T
        q = np.stack((self.q[ids, 0, arc, x], self.q[ids, exc, arc, y]), axis=-1)
        power = self.power[ids]
        g = rates[:, None, None, None] * power
        f = np.where(power > 1.0e-20, g / (16 + g), 0.0) * q[:, None, None, :]
        m = f / (f - 1j)
        rhs = -2 * m * self.dot[ids]
        c = self.cross[ids]
        left = m[..., 0] * c
        right = m[..., 1] * c.conj()
        det = 1 - left * right
        if np.min(abs(det)) < 1.0e-10:
            raise ArithmeticError("Near-singular coupled modes")
        z = np.stack(
            (rhs[..., 0] - left * rhs[..., 1], rhs[..., 1] - right * rhs[..., 0]),
            axis=-1,
        )
        return z * (pr.SPIN[spin, :, None] / det)[..., None]


class Supply(st.donor.Coupled):
    def __init__(self, waves, shape_ids, width, order):
        super().__init__(waves, shape_ids)
        p = ts.momenta(next(iter(waves.values())))[0]
        self.q = np.array(
            [
                [
                    [impedance(es.SHAPES[k], p, a, s, width, order) for s in (0, 1)]
                    for a in (0, 1)
                ]
                for k in self.ids
            ]
        )

    def change(self, shapes, laws, rates, keep=None):
        shapes, laws, rates = map(np.asarray, (shapes, laws, rates))
        kernel = st.pc.Bank.change
        out = kernel(self, shapes, laws, rates, keep)
        if keep is None:
            keep = self.all
        arc, sign, spin = pr.LAWS[laws][:, [1, 2, 4]].T
        g = rates[:, None, None] * self.power[shapes]
        f = g / (16 + g) * self.q[shapes, arc, sign, None, None]
        coef = -2 * f / (f - 1j) * self.dot[shapes] * pr.SPIN[spin, :, None]
        self.ground = coef * self.o[shapes]
        alt = copy(self)
        j = np.searchsorted(self.offsets[1:], keep, side="right")
        for k in np.unique(shapes):
            ids = np.flatnonzero(shapes == k)
            alt.b = self.raw[k]
            z = kernel(alt, shapes[ids], laws[ids], rates[ids], keep)
            out[ids] += coef[ids][:, :, j] * (z + alt.b[:, keep])
        return out


def bank(kind, width, order=16):
    laws(kind)
    return partial(Two if kind == "two" else Supply, width=width, order=order)
