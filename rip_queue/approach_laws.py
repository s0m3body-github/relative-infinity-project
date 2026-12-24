"""One fixed pair interaction in all incident beams, from 100 eV training only."""

from functools import lru_cache
import numpy as np
from scipy.optimize import minimize_scalar
from quantum.electron_current.collision_light import angular, readout
from . import (
    approach,
    radial_phase as rp,
    excitation_donors as donors,
    excitation_inverse as inv,
)
from .return_bounds import angular_columns

SECTORS = range(3, 13)
RULES = tuple(
    f"{r}-{a}"
    for r in ("difference", "core", "equal", "gradient")
    for a in ("scalar", "dipole", "opposite")
)


@lru_cache(maxsize=None)
def kernel(j, rule):
    """Fixed packet couplings in Hartree per unit strength. No fit to the outgoing wave."""
    geometry, kind = rule.split("-")
    u = np.eye(len(approach.CENTERS))
    core = np.hstack([u, 0 * u])
    equal = np.hstack([0 * u, u])
    if geometry == "gradient":
        p = np.diff(equal, axis=0) / np.sqrt(2)
        weight = 2 / (np.array(approach.CENTERS[:-1]) + approach.CENTERS[1:])
    else:
        p = {"core": core, "equal": equal, "difference": (core - equal) / np.sqrt(2)}[
            geometry
        ]
        weight = 1 / np.array(approach.CENTERS)
    radial = (p.T * weight) @ p
    channels = [(0, j), (1, j - 1), (1, j + 1)]
    if kind == "dipole":
        branch = np.array(
            [[angular.coulomb(*a, *b, j, 1) for b in channels] for a in channels]
        )
    elif kind in ("scalar", "opposite"):
        branch = np.eye(3)
    else:
        raise ValueError(rule)
    k = np.kron(radial, branch)
    return np.stack([k, -k if kind == "opposite" else k])


def response(packet, k, strengths):
    """Woodbury update. Retain the incoming source and every open exit."""
    f = np.array(strengths)[:, None, None, None]
    lhs = np.eye(k.shape[1]) + f * (k @ packet["green"])
    rhs = f * (k @ packet["incident"][..., None])
    v = np.linalg.solve(lhs, rhs)
    return -(packet["outgoing"] @ v)[..., 0]


def loss_function(obs, below, above):
    def loss(readings):
        delta = readings[..., :25] - obs[:25]
        return ((delta / np.where(delta >= 0, above[:25], below[:25])) ** 2).mean(
            axis=-1
        )

    return loss


def load(folder, n, e):
    packets = {}
    for j in SECTORS:
        with np.load(folder / approach.name(n, e, j), allow_pickle=False) as data:
            w = dict(data)
        if (w["n"], w["energy"], w["j"]) != (n, e, j):
            raise ValueError("Mislabeled wave block")
        packets[j] = w
    return packets


def changes(packets, rule, strengths):
    out = {}
    worst = 0.0
    for j, w in packets.items():
        z = response(w, kernel(j, rule), strengths)
        flux = np.sum(abs(w["start"] + z) ** 2, axis=-1)
        if not np.all(abs(flux - 1) < 1e-7):
            raise ArithmeticError("Nonconserving solution")
        worst = max(worst, float(np.max(abs(flux - 1))))
        out[j] = z
    return out, worst


class Detector:
    def __init__(self, n, e, packets):
        self.packets = packets
        key = f"{n}-{e:g}"
        self.n, self.e = n, e
        self.beam = inv.beam(donors.INPUT, str(n), 12) if e == 54.4 else None
        self.det = d = self.beam.det if self.beam else rp.basis(donors.INPUT, key, 12)
        self.run = rp.source(donors.INPUT)[key]["run"]
        columns, names = angular_columns(e, d.angles, d.speed, SECTORS)
        ground = [i for i, (_, a, _, _) in enumerate(names) if a == 1]
        elastic = np.zeros_like(columns[..., ground])
        elastic[:, 0] = columns[:, 1][:, :, ground] * np.sqrt(d.speed[:, 1, None, None])
        self.columns = np.concatenate((columns, elastic), axis=-1)
        self.names = names + [(names[i][0], 0, *names[i][2:]) for i in ground]
        self.indices = {}
        self.base_defect = 0.0
        for j, w in packets.items():
            idx = {tuple(pair): i for i, pair in enumerate(w["labels"])}
            source = self.run["partials"][str(float(e))][str(j)]
            for a, l, s, t, _ in source["columns"]:
                k = idx[w["visible"][a], l]
                for spin, value in enumerate((s, t)):
                    self.indices[j, a, l, spin] = k
                    diff = w["start"][spin, k] - (complex(*value) + int(a == 0))
                    self.base_defect = max(self.base_defect, float(abs(diff)))
        if self.base_defect > 1e-8:
            raise ArithmeticError(
                f"Different zero-coupling wave {key}: {self.base_defect}"
            )

    def amplitudes(self, delta):
        z = np.stack(
            [delta[key[0]][:, key[-1], self.indices[key]] for key in self.names], axis=1
        )
        return self.det.base + np.einsum(
            "ijks,bs->bijk", self.columns, z, optimize=True
        )

    def training(self, rule, strengths):
        if self.e != 100 or any(
            r["channel"] != "excitation" or r["bars"] != 2 for r in self.det.rows[:25]
        ):
            raise ValueError("Expected the original 25 excitation readings")
        delta, _ = changes(self.packets, rule, strengths)
        amp = self.amplitudes(delta)
        intensity = (abs(amp) ** 2 @ readout.SPIN_WEIGHTS) * self.det.speed
        y = intensity[:, :, 1] + intensity[:, :, 2] + 2 * intensity[:, :, 3]
        return y[:, self.det.ix[0][:25]]

    def predict(self, delta):
        d = self.det
        a = self.amplitudes(delta)[0]
        y = d.detector(a, np.zeros((*a.shape, 1), complex))[0]
        if self.beam:
            b = self.beam
            x = (
                np.array(
                    [
                        (
                            delta[k[0]][0, k[-1], self.indices[k]]
                            if k[0] in SECTORS
                            else 0j
                        )
                        for k in d.names
                    ]
                )
                * b.sqrtw
            )
            full = b.readings(np.r_[x.real, x.imag])[0]
            np.testing.assert_allclose(full[: len(y)], y, atol=1e-10, rtol=0)
            return full
        return y


def calibrate(detector, rule):
    d = detector.det
    loss = loss_function(d.obs, d.below / 2, d.above / 2)

    def evaluate(x):
        return loss(detector.training(rule, x))

    grid = np.linspace(-1, 1, 129)
    scores = evaluate(grid)
    candidates = [(scores[i], grid[i]) for i in (0, 64, 128)]
    for i in range(1, len(grid) - 1):
        if scores[i - 1] >= scores[i] < scores[i + 1]:
            sol = minimize_scalar(
                lambda t: evaluate([t])[0],
                method="bounded",
                bounds=(grid[i - 1], grid[i + 1]),
                options={"xatol": 1e-10},
            )
            candidates.extend([(scores[i], grid[i]), (sol.fun, sol.x)])
    mse, strength = min(candidates)
    return dict(
        strength=float(strength),
        rms_bars=float(np.sqrt(mse)),
        bare_rms_bars=float(np.sqrt(scores[64])),
    )
