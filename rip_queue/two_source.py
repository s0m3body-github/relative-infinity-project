"""Simultaneous radial and angular sources with a reciprocal reactive return."""

from itertools import product
from functools import lru_cache
import numpy as np
from . import packet_study as st

es = st.pr.es
PAIRS = [
    (es.Shape(i, adj, u, 0), es.Shape(i, adj, v, angle), turn)
    for (i, adj), u, v, angle, turn in product(
        [(i, adj) for adj in (0, 1, -1) for i in range(len(es.R) - abs(adj))],
        range(4),
        range(4),
        (1, 4),
        (0, 1, -1),
    )
]
LAWS = np.array(list(product(range(2), range(2), range(2), range(2), range(3))))


@lru_cache(maxsize=16384)
def sources(pair, j):
    r, a, turn = PAIRS[pair]
    c, s = np.cos(turn * np.pi / 4), np.sin(turn * np.pi / 4)
    return np.stack((es.port(r, j), es.port(a, j)), axis=1) @ np.array(
        [[c, -s], [s, c]]
    )


def momenta(w):
    levels = w["orbitals"][w["visible"], 2]
    en = float(w["energy"]) / es.HARTREE
    k = np.array([en, en - (levels[2] - levels[0])])
    if min(k) <= 0:
        raise ValueError("The 2p channel must be open")
    return np.sqrt(k * (2 + k / es.C**2))


def direct(b, o, phi, rate):
    """Dense Cayley solve, with resonant directions eliminated exactly."""
    if rate < 0:
        raise ValueError("Negative strength")
    if not rate:
        return b.copy()
    p = (abs(o) ** 2).sum(axis=0)
    active = p > 1.0e-20
    resonant = active & (np.sin(phi) == 0)
    u = np.eye(len(o), dtype=complex)
    if resonant.any():
        q, sv, _ = np.linalg.svd(o[:, resonant], full_matrices=False)
        q = q[:, sv > np.finfo(float).eps * len(o) * sv[0]]
        u -= q @ q.conj().T
    regular = active & ~resonant
    t = phi[regular]
    alpha = rate / (16 + rate * p[regular]) * np.cos(t) / np.sin(t)
    v = u @ o[:, regular]
    k = (v * alpha) @ v.conj().T
    return 2 * np.linalg.solve(np.eye(len(o)) + 1j * k, u @ b) - b


def scatter(packets, pair, law, rate):
    excited, arc, x, y, spin = LAWS[law]
    length = PAIRS[pair][0].radius * (np.pi if arc else 1.0)
    delta, release = {}, {}
    for j, w in packets.items():
        p = momenta(w)
        phi = length * p[[0, excited]] + np.pi / 2 * np.array([x, y])
        o = w["outgoing"] @ sources(pair, j)
        b = w["start"]
        d = np.zeros_like(b)
        for s in (0, 1):
            if st.pr.SPIN[spin, s]:
                d[s] = direct(b[s], o[s], phi, rate) - b[s]
        if max(abs((abs(b + d) ** 2 - abs(b) ** 2).sum(axis=-1))) > 1.0e-8:
            raise ArithmeticError("Unbalanced wave")
        delta[j] = d[None]
        release[j] = np.zeros_like(d.real)
    return delta, release


class Bank:
    """Eliminate all but two normalized launch coefficients per sector."""

    def __init__(self, waves, shape_ids):
        self.ids = list(shape_ids)
        self.waves = waves
        self.offsets = np.r_[
            0, np.cumsum([len(w["labels"]) - 1 for w in waves.values()])
        ]
        self.starts = dict(zip(waves, self.offsets[:-1], strict=True))
        self.b = np.concatenate([w["start"][:, 1:] for w in waves.values()], axis=-1)
        self.initial = np.stack([w["start"][:, 0] for w in waves.values()], axis=-1)
        self.modes = np.empty((len(self.ids), *self.b.shape, 2), complex)
        shape = (len(self.ids), 2, len(waves), 2)
        self.port0 = np.empty(shape, complex)
        self.power = np.empty(shape)
        self.dot = np.empty(shape, complex)
        self.cross = np.empty(shape[:-1], complex)
        self.reciprocity = 0.0
        self.p = momenta(next(iter(waves.values())))
        self.length = np.array([PAIRS[i][0].radius for i in self.ids])
        self.block = np.repeat(np.arange(len(waves)), np.diff(self.offsets))
        for r, (j, w) in enumerate(waves.items()):
            if not np.allclose(momenta(w), self.p, atol=1.0e-12, rtol=0.0):
                raise ValueError("Different thresholds")
            v = np.column_stack([sources(i, j) for i in self.ids])
            o = (
                (w["outgoing"] @ v)
                .reshape(2, len(w["labels"]), len(self.ids), 2)
                .transpose(2, 0, 1, 3)
            )
            power = (abs(o) ** 2).sum(axis=2)
            norm = np.sqrt(np.where(power > 1.0e-20, power, 1.0))
            raw = (o.conj() * w["start"][None, :, :, None]).sum(axis=2)
            self.reciprocity = max(
                self.reciprocity,
                abs(raw + o[:, :, 0]).max(),
                abs((o[..., 0].conj() * o[..., 1]).sum(axis=2).imag).max(),
            )
            self.dot[:, :, r] = raw / norm
            self.power[:, :, r] = power
            o = o / norm[:, :, None, :]
            self.cross[:, :, r] = (o[..., 0].conj() * o[..., 1]).sum(axis=2)
            self.port0[:, :, r] = o[:, :, 0]
            self.modes[:, :, self.offsets[r] : self.offsets[r + 1]] = o[:, :, 1:]
        if self.reciprocity > 1.0e-8:
            raise ArithmeticError("Nonreciprocal source")

    def index(self, j, k):
        if k <= 0:
            raise ValueError("Elastic channel has separate readout")
        return int(self.starts[j] + k - 1)

    def coefficients(self, ids, laws, rates):
        exc, arc, x, y, spin = LAWS[laws].T
        length = self.length[ids] * np.where(arc, np.pi, 1.0)
        phi = np.column_stack(
            (length * self.p[0] + x * np.pi / 2, length * self.p[exc] + y * np.pi / 2)
        )
        if np.any(np.sin(phi) == 0):
            raise ArithmeticError("Use direct for exact resonance")
        power = self.power[ids]
        g = rates[:, None, None, None] * power / 8
        a = np.where(power > 1.0e-20, g / (2 + g), 0.0)
        re = a * np.cos(phi)[:, None, None, :]
        m = re / (re - 1j * np.sin(phi)[:, None, None, :])
        rhs = -2 * m * self.dot[ids]
        c = self.cross[ids]
        left = m[..., 0] * c
        right = m[..., 1] * c.conj()
        det = 1 - left * right
        if np.min(abs(det)) < 1.0e-10:
            raise ArithmeticError("Near-singular coupled modes")
        result = np.stack(
            (rhs[..., 0] - left * rhs[..., 1], rhs[..., 1] - right * rhs[..., 0]),
            axis=-1,
        )
        return result * (st.pr.SPIN[spin, :, None] / det)[..., None]

    def change(self, ids, laws, rates, keep=None):
        ids, laws, rates = map(np.asarray, (ids, laws, rates))
        if np.any(rates < 0) or not np.isfinite(rates).all():
            raise ValueError("Invalid strength")
        c = self.coefficients(ids, laws, rates)
        self.ground = np.einsum("isja,isja->isj", c, self.port0[ids])
        if keep is None:
            keep = np.arange(len(self.block))
        block = self.block[keep]
        result = np.empty((len(ids), 2, len(keep)), complex)
        for i in np.unique(ids):
            sel = np.flatnonzero(ids == i)
            o = self.modes[i][:, keep]
            result[sel] = np.einsum("iska,ska->isk", c[sel][:, :, block], o)
        return result
