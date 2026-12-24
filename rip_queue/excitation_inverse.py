"""Inverse diagnostic for the 54.4 eV incident column. No microscopic law is fitted."""

from copy import deepcopy
import csv
from functools import lru_cache
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from quantum.electron_current.collision_light import readout
from . import radial_supply as supply
from . import radial_phase as rp
from .exit_phase import PhaseFit
from .return_bounds import angular_columns

TABLE = Path(
    "quantum/electron_current/collision_light/response/material_channels/data/williams1981_ratios.csv"
)
ENERGY = 54.4


def shapes():
    with TABLE.open() as stream:
        values = [tuple(map(float, r)) for r in list(csv.reader(stream))[1:]]
    kept = [(int(a), h, w, k) for a, _, _, _, h, w, k, _ in values if abs(h - k) <= w]
    angles, h, w, k = zip(*kept)
    return list(angles), np.array(h), np.array(w), np.array(k)


class Beam:
    """Coordinates are complex changes times the square root of the cross-section weight."""

    def __init__(self, run, rows, last):
        self.run = run
        self.det = b = PhaseFit(run, rows, 0, last, "spin")
        cols, names = angular_columns(ENERGY, b.angles, b.speed, range(last + 1))
        self.dim = 2 * len(names)
        angles, h, hw, _ = shapes()
        self.ix = [b.angles.index(a) for a in angles]
        self.mask = np.r_[b.mask, np.ones(len(h) + 1, bool)]
        self.obs = np.r_[b.obs, h, 2.79]
        self.above = np.r_[b.above, hw, 0.24]
        self.below = np.r_[b.below, hw, 0.24]
        proj = supply.project(run, 224)
        self.initial, _ = supply.counts(run, proj)
        blocks = run["partials"]["54.4"]
        raw = {
            (int(j), a, l, spin): complex(*v)
            for j, d in blocks.items()
            for a, l, s, t, _ in d["columns"]
            for spin, v in enumerate((s, t))
        }
        first = {
            (int(j), a, l): v
            for j, d in blocks.items()
            for a, l, _, _, v in d["columns"]
        }
        shift = {
            (int(j), a, l): complex(r, i) - 1j * first[int(j), a, l]
            for j, values in proj["projected"].items()
            for a, l, r, i in values
        }
        self.start = np.array([raw[k] for k in names])
        self.completed = self.start + np.array([shift[k[:3]] for k in names])
        self.j, a, _, spin = np.array(names).T
        self.p = a == 2
        self.block = 2 * self.j + spin
        self.elastic = np.array(
            [1 + raw[j, 0, j, s] for j in range(last + 1) for s in (0, 1)]
        )
        self.el = abs(self.elastic) ** 2
        self.other = 1 - self.el - np.bincount(self.block, abs(self.start) ** 2)
        if min(self.other) < 0:
            raise ValueError("Negative unobserved flux")
        self.blockweight = (
            np.pi
            * readout.HARTREE_EV
            / (2 * ENERGY)
            * np.kron(2 * np.arange(last + 1) + 1, readout.SPIN_WEIGHTS)
        )
        self.sqrtw = np.sqrt(self.blockweight[self.block])
        mat = cols / self.sqrtw
        self.da = np.concatenate((mat, 1j * mat), axis=-1)
        self.map = self.da.reshape(-1, self.dim)
        self.incidence = np.eye(len(self.el))[self.block].T

    def change(self, x):
        u, v = np.split(x, 2)
        return (u + 1j * v) / self.sqrtw

    def readings(self, x):
        b = self.det
        a = b.base + (self.map @ x).reshape(b.base.shape)
        y, jac = b.detector(a, self.da)
        z = self.completed * self.sqrtw
        u, v = np.split(x, 2)
        q = self.initial["two_p"] + self.p @ (
            2 * (u * z.real + v * z.imag) + u * u + v * v
        )
        dq = 2 * np.r_[self.p * (z.real + u), self.p * (z.imag + v)]
        # Evaluate normalized 2p independently of the absolute 2p mask.
        mag = a[self.ix, 2:]
        w = (
            b.speed[self.ix, 2:, None]
            * np.array([1, 2])[None, :, None]
            * readout.SPIN_WEIGHTS
        )
        h = (abs(mag) ** 2 * w).sum((1, 2)) / q
        dh = (
            2 * np.einsum("ijk,ijkl->il", mag.conj() * w, self.da[self.ix, 2:]).real
            - h[:, None] * dq
        ) / q
        return np.r_[y, h, q], np.vstack((jac, dh, dq))

    def delta(self, x):
        d = self.change(x)
        return np.bincount(self.block, 2 * (d * self.start.conj()).real + abs(d) ** 2)

    def capacity(self, donor):
        return {"elastic": self.el, "other": self.other}[donor]

    def residual(self, x, donor, scale):
        y, jac = self.readings(x)
        widths = np.where(y > self.obs, self.above, self.below)
        err = (y - self.obs) / widths
        used = self.mask.copy()
        if scale == "free":
            used[-1] = False
        elif scale != "williams":
            raise ValueError(scale)
        active = (abs(err) > 0.995) & used
        e = err[active] - 0.995 * np.sign(err[active])
        g = jac[active] / widths[active, None]
        # Keep a margin in every paying spin/J block. No clipping in the audit.
        cap = self.capacity(donor)
        debt = self.delta(x) - cap + np.minimum(0.02 * cap, 1e-6)
        chosen = debt > 0
        if chosen.any():
            z = (self.start + self.change(x)) / self.sqrtw
            slope = 2 * self.incidence[chosen]
            e = np.r_[e, 1e4 * debt[chosen]]
            g = np.vstack((g, 1e4 * np.hstack((slope * z.real, slope * z.imag))))
        return e, g, err[used]

    def restore(self, x, donor):
        """Check each spin and J, leaving the paying vector's direction unchanged."""
        debit = self.delta(x)
        cap = self.capacity(donor)
        left = cap - debit
        if not np.isfinite(left).all() or min(left) < 0 or min(cap) <= 0:
            raise ValueError("Insufficient supply")
        wave = deepcopy(self.run)
        blocks = wave["partials"]["54.4"]
        new = dict(zip(self.det.names, self.start + self.change(x), strict=True))
        amp = self.elastic * np.sqrt(left / cap) if donor == "elastic" else self.elastic
        for j in range(len(cap) // 2):
            for col in blocks[str(j)]["columns"]:
                a, l = col[:2]
                for spin in (0, 1):
                    if a == 0 and donor == "other":
                        continue
                    v = new[j, a, l, spin] if a else amp[2 * j + spin] - 1
                    col[2 + spin] = [v.real, v.imag]
        hidden = left if donor == "other" else self.other
        norm = (
            abs(amp) ** 2
            + hidden
            + np.bincount(self.block, abs(np.array(list(new.values()))) ** 2)
        )
        return wave, dict(
            remaining_min=float(min(left)),
            defect=float(max(abs(norm - 1))),
            visible_distance_sq=float(
                sum(abs((self.start - np.array(list(new.values()))) * self.sqrtw) ** 2)
            ),
            donor_distance_sq=float(
                self.blockweight @ ((np.sqrt(left) - np.sqrt(cap)) ** 2)
            ),
            net_cost=float(self.blockweight @ debit),
            gross_cost=float(self.blockweight @ np.maximum(0, debit)),
            max_depletion=float(max(debit / cap)),
            cost_by_block=(self.blockweight * debit).tolist(),
        )


@lru_cache(maxsize=24)
def beam(path, atom, last):
    d = rp.source(path)[atom + "-54.4"]
    return Beam(d["run"], d["rows"], last)


def fit(job, limits=None):
    path, atoms, donor, scale, last, mode, seed, steps = job
    beams = [beam(path, a, last) for a in atoms.split("+")]
    if limits is not None:
        from copy import copy

        if donor != "other":
            raise ValueError("Explicit budgets are for nonelastic channels")
        beams = [copy(b) for b in beams]
        for b, limit in zip(beams, limits, strict=True):
            if (
                min(limit) <= 0
                or max(limit - b.other) > 1e-9
                or limit.shape != b.other.shape
            ):
                raise ValueError("Invalid subset of the unfixed channels")
            b.other = limit
    b = beams[0]
    spin = b.block % 2
    keep = {
        "both": b.j >= 0,
        "singlet": spin == 0,
        "triplet": spin == 1,
        "above2": b.j > 2,
        "p": b.p,
    }[mode]
    active = np.tile(keep, 2)
    x = np.zeros(b.dim)
    if seed:
        x[active] = np.random.default_rng(998 + seed).normal(0, 0.01, active.sum())
    prior = 0.05 * np.eye(active.sum())

    @lru_cache(maxsize=1)
    def loss(args):
        x[active] = args
        residuals = [b.residual(x, donor, scale) for b in beams]
        # Keep the LM row count constant as inequality constraints activate.
        err = np.concatenate([r[0] for r in residuals])
        jac = np.vstack([r[1][:, active] for r in residuals])
        extra = sum(b.mask.sum() + len(b.el) for b in beams) - len(err)
        return (
            np.r_[err, prior @ args, np.zeros(extra)],
            np.vstack((jac, prior, np.zeros((extra, len(args))))),
        )

    result = least_squares(
        lambda v: loss(tuple(v))[0],
        x[active],
        jac=lambda v: loss(tuple(v))[1],
        method="lm",
        max_nfev=steps,
    )
    x[active] = result.x
    worst = max(max(abs(b.residual(x, donor, scale)[2])) for b in beams)
    remaining = min(min(b.capacity(donor) - b.delta(x)) for b in beams)
    return dict(
        atoms=atoms,
        donor=donor,
        scale=scale,
        last=last,
        mode=mode,
        seed=seed,
        nfev=result.nfev,
        worst=float(worst),
        remaining=float(remaining),
        norm_sq=float(x @ x),
        x=x.tolist(),
    )


def jobs(path, shard, repeats, steps):
    for last, mode, donor, scale, atoms, seed in product(
        (4, 6, 8, 10, 12, 16, 20, 24),
        ("both", "singlet", "triplet", "above2", "p"),
        ("other", "elastic"),
        ("williams", "free"),
        ("34", "36", "g2", "34+36", "34+36+g2"),
        range(shard, repeats, 2),
    ):
        yield path, atoms, donor, scale, last, mode, seed, steps


if __name__ == "__main__":
    rp.launch(__doc__, jobs, fit)
