"""Hydrogen count detector for two returning modes and equal-deposit controls."""

import json
from itertools import product

import numpy as np

from . import dual_line as dl
from . import echo_trials as et

es = dl.es
sw = es.sw
WEIGHT = et.search.WEIGHTS
ANGLES = np.array([0.0, np.pi / 4, -np.pi / 4, np.pi / 2, np.pi / 8, -np.pi / 8])
LAWS = list(product(range(len(es.LOOPS)), range(len(ANGLES)), range(3)))
LOOP, MIX, SPIN = np.array(LAWS).T
MASK = np.array(es.SPINS)[SPIN]
IDS = np.arange(len(LAWS))
HOT = [96, 68, 105, 15, 8, 66, 99, 65, 67]
GATE = [15, 8, 66, 96, 99, 19, 22, 25]


def rows():
    return json.loads(sw.RECORD.read_bytes())["interior"]["measurements"]


def basis(packets, pair):
    values = [dl.channels(w, pair, j) for j, w in packets.items()]
    modes, g, x = zip(*values, strict=True)
    return dict(zip(packets, modes, strict=True)), np.array(g), np.array(x)


def flight(pair, energy):
    geom, slow, sign = np.array(es.LOOPS)[LOOP].T
    phases = np.stack(
        [es.phase(energy, v.radius, slow, geom) / 2 for v in pair], axis=-1
    )
    d = np.exp(1j * phases)
    z = d[:, :, None] * d[:, None, :]
    m = dl.junction(ANGLES[MIX], sign)
    return m, z * m, z * dl.junction(np.zeros_like(sign), sign)


class Profile:
    def __init__(self, detector, pair):
        self.detector = detector
        self.modes, self.g, self.x = basis(detector.packets, pair)
        self.m, self.z, self.disconnected = flight(pair, detector.e)
        self.lin = np.zeros_like(self.x)
        self.quad = np.zeros((*self.x.shape, 2), complex)
        terms = []
        for h, (j, v) in enumerate(self.modes.items()):
            terms.append(
                sum(col[..., None] * v[:, k] for k, col in detector.mapping[j])
            )
            for k, c, weight in detector.integral[j]:
                self.lin[h] += 2 * (weight * c.conj())[:, None] * v[:, k]
                self.quad[h] += (
                    weight[:, None, None] * v[:, k, :, None] * v[:, k, None, :].conj()
                )
        self.u = np.array(terms)
        self.power = abs(self.u) ** 2
        self.cross = self.u[:, :, 2] * self.u[:, :, 1].conj()
        self.max_defect = 0.0

    def prompt(self, ids, rate):
        return 1 / (1 + rate[:, None, None, None] * self.g * MASK[ids, None, :, None])

    def change(self, ids, rate, mode="on"):
        r = self.prompt(ids, rate)
        if mode == "erase":
            var = dl.erased(r, self.m[ids, None, None], abs(self.x) ** 2)
            v = (r - 1) * self.x
        elif mode in ("on", "off"):
            z = self.z if mode == "on" else self.disconnected
            mat = dl.response(r, z[ids, None, None])
            v = (
                mat[..., 0] * self.x[..., 0, None] + mat[..., 1] * self.x[..., 1, None]
            ) - self.x
            var = None
        else:
            raise ValueError(mode)
        defect = np.max(
            abs(
                (
                    abs(self.x + v) ** 2
                    - abs(self.x) ** 2
                    + (0 if var is None else var)
                ).sum(axis=-1)
            )
        )
        if not defect < 1e-8:
            raise ArithmeticError(f"Unbalanced modes {defect}")
        self.max_defect = max(self.max_defect, defect)
        return v, var

    def expand(self, v):
        return {
            j: (m @ v[h, :, :, None])[..., 0][None]
            for h, (j, m) in enumerate(self.modes.items())
        }

    def counts(self, v, var=None):
        d = self.detector.d
        b = self.detector.beam

        def add(arg, mat):
            n = len(arg)
            out = np.stack(
                [
                    arg[:, :, s, :].reshape(n, -1)
                    @ mat[:, :, :, s, :]
                    .transpose(0, 3, 1, 2)
                    .reshape(-1, mat.shape[1] * 3)
                    for s in (0, 1)
                ],
                axis=-1,
            )
            return out.reshape(n, mat.shape[1], 3, 2)

        a = d.base[:, 1:] + add(v, self.u)
        powers = abs(a) ** 2
        if var is not None:
            powers += add(var, self.power)
        s, p0, p1 = np.moveaxis((powers @ WEIGHT) * d.speed[:, 1:], 2, 0)
        p = p0 + 2 * p1
        if not b:
            y = (s + p)[:, self.detector.ix]
            return np.stack((y, np.ones_like(y)), axis=-1)
        coherence = a[:, :, 2] * a[:, :, 1].conj()
        terms = (v * self.lin).real.sum(axis=(1, 2, 3))
        terms += np.einsum(
            "njsi,jsil,njsl->n", v, self.quad, v.conj(), optimize=True
        ).real
        if var is not None:
            coherence += np.einsum("njsi,jasi->nas", var, self.cross, optimize=True)
            terms += (var * self.quad.diagonal(axis1=-2, axis2=-1).real).sum(
                axis=(1, 2, 3)
            )
        q = b.initial["two_p"] + terms
        c = (coherence @ WEIGHT) * d.speed[:, 3]
        align = 2 * p0 - p
        light = 25.72 * p + 2.808 * align
        k = 3 * (25.72 - 0.936)
        one = np.ones_like(s)
        nums = [
            s + p,
            s,
            p,
            s,
            p0,
            c.real,
            c.imag,
            9 * align + 3 * p,
            -2 * k / 6.295 * c.real,
            14 * k / 18.59 * c.imag,
        ]
        dens = [one, one, one, p, p, p, p, light, light, light]

        def select(parts, shapes, total):
            panel = np.stack(parts, axis=2)[:, d.ix[0], d.ix[1]]
            return np.column_stack((panel, shapes, total))

        counts = np.stack(
            [
                select(nums, p[:, b.ix], q),
                select(
                    dens, np.broadcast_to(q[:, None], (len(v), len(b.ix))), one[:, 0]
                ),
            ],
            axis=-1,
        )
        if not np.all(np.isfinite(counts)) or np.min(counts[:, :, 1]) <= 0:
            raise ArithmeticError("Invalid counts")
        return counts

    def predict(self, ids, rate, mode="on"):
        a = self.counts(*self.change(ids, rate, mode))
        return a[:, :, 0] / a[:, :, 1]


def fit(p, training):
    if p.detector.e != 100 or any(
        r["channel"] != "excitation" or r.get("bars") != 2 for r in training[:25]
    ):
        raise ValueError("100 eV training only")

    def loss(rate):
        ids = np.repeat(IDS, rate.shape[1])
        y = p.predict(ids, rate.ravel())
        return np.mean((2 * et.signed(training[:25], y)) ** 2, axis=1).reshape(
            rate.shape
        )

    grid = et.GRID
    scores = np.column_stack(
        [loss(np.broadcast_to(g, (len(IDS), len(g)))) for g in np.array_split(grid, 16)]
    )
    i = scores.argmin(axis=1)
    rate = grid[i]
    best = scores[IDS, i]
    left, right = grid[np.maximum(i - 1, 0)], grid[np.minimum(i + 1, len(grid) - 1)]
    for _ in range(12):
        a, b = (left + rate) / 2, (right + rate) / 2
        sa, sb = loss(np.column_stack((a, b))).T
        l = (sa < best) & (sa <= sb)
        h = (sb < best) & (sb < sa)
        left, right = (
            np.where(l, left, np.where(h, rate, a)),
            np.where(h, right, np.where(l, rate, b)),
        )
        rate = np.where(l, a, np.where(h, b, rate))
        best = np.minimum(best, np.minimum(sa, sb))
    return np.sqrt(best), rate
