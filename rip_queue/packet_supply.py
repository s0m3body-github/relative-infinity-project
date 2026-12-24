"""Lossless transfer on a real interior source before the outer excited packet."""

from copy import copy
import numpy as np
from . import packet_batch as pc, packet_return as pr


def projector(o, phase, rate):
    """Apply the one resonant phase to the full emitted mode, including 1s."""
    power = np.vdot(o, o).real
    result = np.eye(len(o), dtype=complex)
    if rate == 0 or power <= 1.0e-20:
        return result
    load = rate * power / 8
    a = load / (2 + load)
    f = a * np.cos(phase)
    shift = -2 * f / (f - 1j * np.sin(phase))
    return result + shift * np.outer(o, o.conj()) / power


def scatter(packets, shape_id, law, rate):
    group, arc, sign, mode, spin = pr.LAWS[law]
    shape = pr.es.SHAPES[shape_id]
    length = shape.radius * (np.pi if arc else 1.0)
    delta, release = {}, {}
    for j, w in packets.items():
        p, angle, groups = pr.channels(w, j)
        raw = w["outgoing"] @ pr.es.port(shape, j)
        b = w["start"]
        d = np.zeros_like(b)
        kinetic = w["energy"] / pr.es.HARTREE
        phase = (
            np.sqrt(kinetic * (2 + kinetic / pr.es.C**2)) * length + sign * np.pi / 2
        )
        for s in range(2):
            if pr.SPIN[spin, s]:
                new = projector(raw[s], phase, rate) @ b[s]
                new[1:] = pr.direct(
                    new[1:],
                    raw[s, 1:],
                    angle,
                    p * length + sign * np.pi / 2,
                    groups[group],
                    mode,
                    rate,
                )
                d[s] = new - b[s]
        if np.max(abs((abs(b + d) ** 2 - abs(b) ** 2).sum(axis=1))) > 1e-8:
            raise ArithmeticError("Unbalanced wave")
        delta[j] = d[None]
        release[j] = np.zeros_like(d.real)
    return delta, release


class Coupled(pc.Bank):
    def __init__(self, waves, shape_ids):
        super().__init__(waves, shape_ids)
        e = float(next(iter(waves.values()))["energy"]) / pr.es.HARTREE
        length = np.array([pr.es.SHAPES[i].radius for i in self.ids])
        self.base_phase = length * np.sqrt(e * (2 + e / pr.es.C**2))
        src = np.stack([w["start"][:, 0] for w in waves.values()], axis=-1)
        self.initial = src
        ground = []
        for j, w in waves.items():
            ports = np.stack([pr.es.port(pr.es.SHAPES[i], j) for i in self.ids], axis=1)
            ground.append((w["outgoing"][:, 0, :] @ ports).T)
        self.o = np.stack(ground, axis=-1)
        self.power = abs(self.o) ** 2 + np.add.reduceat(
            abs(self.raw) ** 2, self.offsets[:-1], axis=2
        )
        dot = self.o.conj() * src + np.add.reduceat(
            self.raw.conj() * self.b, self.offsets[:-1], axis=2
        )
        self.reciprocity = np.max(abs(dot + self.o))
        if self.reciprocity > 1.0e-8:
            raise ArithmeticError("Inconsistent incoming real source")
        self.mask = self.power > 1.0e-20
        self.dot = dot / np.where(self.mask, self.power, 1.0)

    def change(self, shapes, laws, rates, keep=None):
        # U(b + lambda o) - b = (U-I)b + lambda [(U-I)o + o].
        shapes = np.asarray(shapes)
        laws = np.asarray(laws)
        rates = np.asarray(rates)
        out = super().change(shapes, laws, rates, keep)
        if keep is None:
            keep = self.all
        arc, sign, spin = pr.LAWS[laws][:, [1, 2, 4]].T
        ph = (self.base_phase[shapes] * np.where(arc, np.pi, 1.0) + sign * np.pi / 2)[
            :, None, None
        ]
        g = rates[:, None, None] * self.power[shapes] / 8
        f = g / (2 + g) * np.cos(ph)
        act = self.mask[shapes] & (g > 0) & (pr.SPIN[spin, :, None] != 0)
        coef = np.where(
            act,
            -2 * f / np.where(act, f - 1j * np.sin(ph), 1.0) * self.dot[shapes],
            0.0,
        )
        self.ground = coef * self.o[shapes]
        # The identical kernel is reused with an independent input column.
        alt = copy(self)
        j = np.searchsorted(self.offsets[1:], keep, side="right")
        for k in np.unique(shapes):
            ids = np.flatnonzero(shapes == k)
            alt.b = self.raw[k]
            z = pc.Bank.change(alt, shapes[ids], laws[ids], rates[ids], keep)
            out[ids] += coef[ids][:, :, j] * (z + alt.b[:, keep])
        return out
