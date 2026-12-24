"""Spin-singlet exchange among open excited channels in the region occupied by hydrogen."""

from dataclasses import dataclass
from math import cos, pi, radians, sqrt
import numpy as np
from scipy.special import spherical_jn
from ... import generate, readout
from ..spectral_target import reduce
from .physics import angular_factor, spin_density


@dataclass
class Sector:
    labels: list
    vectors: np.ndarray
    eigen: np.ndarray
    incident: np.ndarray
    singlet: np.ndarray
    ground: np.ndarray

    def change(self, strength, scale):
        return self.vectors @ (
            np.expm1(1j * pi * strength * self.eigen / scale) * self.singlet
        )


def sectors(data, direct):
    energy = float(direct["energy"])
    states = generate.TARGET
    cut = generate.GREEN.ncut
    radius = generate.GRID.r[:cut]
    weights = {}
    out = {}
    singlet_factor = sqrt(spin_density(0, 1.0))
    for key, row in data["partials"][str(energy)].items():
        J = int(key)
        ground, *opened = row["open"]
        labels = [tuple(c[:2]) for c in opened]
        columns = []
        for a, j in labels:
            if (a, j) not in weights:
                k = sqrt(
                    2
                    * (
                        states[0].energy
                        + energy / readout.HARTREE_EV
                        - states[a].energy
                    )
                )
                weights[a, j] = (
                    states[a].wave[:cut] * sqrt(k) * spherical_jn(j, k * radius)
                )
            columns.append(
                singlet_factor * angular_factor(states[a].l, j, J) * weights[a, j]
            )
        basis = np.asarray(columns)
        eigen, vectors = np.linalg.eigh(basis @ basis.T)
        if eigen[0] < -1e-12:
            raise ArithmeticError("The coincident pair density lost positivity")
        eigen = np.maximum(0, eigen)
        before = np.array([[complex(*p) for p in c[2:4]] for c in opened])
        out[J] = Sector(
            labels,
            vectors,
            eigen,
            before,
            vectors.T @ before[:, 0],
            np.array([complex(*z) for z in ground[2:4]]),
        )
    return out


def outgoing(ss, direct, strength, scale):
    blocks = {}
    defect = 0.0
    for J, sec in ss.items():
        updated = sec.incident.copy()
        updated[:, 0] += sec.change(strength, scale)
        norm = abs(sec.ground) ** 2 + np.sum(abs(updated) ** 2, axis=0)
        defect = max(defect, float(np.max(abs(norm - 1))))
        lookup = dict(zip(sec.labels, updated, strict=True))
        blocks[J] = [
            (a, j, lookup[a, j], first) for a, j, first in direct["born"][str(J)]
        ]
    return blocks, defect


class Detector:
    """A Taylor expansion in the one contact strength with an absolute amplitude remainder."""

    def __init__(self, data, direct, low, ss, angles, scale):
        self.angles = list(angles)
        energy = direct["energy"]
        values = [readout.amplitudes(low, energy, a)[1:] for a in self.angles]
        self.base = np.array([[spins for _, spins in row] for row in values])
        self.weights = np.array(
            [v[0] * (2 if i == 2 else 1) for i, v in enumerate(values[0])]
        )
        ki = direct["ki"]
        cosines = [cos(radians(a)) for a in self.angles]
        poles = []
        coeffs = []
        for J, s in ss.items():
            poles.extend(pi * s.eigen / scale)
            angular = np.zeros((len(angles), 3, len(s.labels)), complex)
            for h, (a, j) in enumerate(s.labels):
                if a not in data["visible"][1:]:
                    continue
                label = data["visible"].index(a)
                l = data["orbitals"][a][0]
                k = direct["k"][str(a)]
                for m in range(l + 1):
                    coef = (
                        sqrt(pi * (2 * J + 1))
                        / (1j * sqrt(ki * k))
                        * 1j ** (J - j)
                        * readout.cg(l, m, j, -m, J)
                    )
                    angular[:, label - 1 + m, h] = [
                        coef * readout.harmonic(j, -m, x) for x in cosines
                    ]
            coeffs.append((angular @ s.vectors) * s.singlet)
        poles = np.array(poles)
        coefficients = np.concatenate(coeffs, axis=2)
        absolute = np.abs(coefficients)
        self.slope = absolute @ abs(poles)
        self.coefficients = []
        power = np.ones_like(poles, dtype=complex)
        for n in range(1, 151):
            power *= 1j * poles / n
            bound = absolute @ abs(power)
            if np.max(bound) < 1e-13:
                self.remainder = bound + 2e-12
                break
            self.coefficients.append(coefficients @ power)
        else:
            raise ArithmeticError("A converged phase expansion is required")
        self.coefficients = np.array(self.coefficients)

    def change(self, strengths):
        g = np.atleast_1d(strengths)[:, None, None]
        if not np.all(np.isfinite(g) & (np.abs(g) <= 1)):
            raise ValueError("The contact expansion covers strengths between -1 and 1")
        total = np.zeros((len(g), len(self.angles), 3), complex)
        for c in self.coefficients[::-1]:
            total = (total + c) * g
        return total

    def roots(self, strengths):
        f = self.base[None, :, :, 0] + self.change(strengths)
        intensities = self.weights * (
            0.25 * abs(f) ** 2 + 0.75 * abs(self.base[:, :, 1]) ** 2
        )
        return np.sqrt(
            np.stack(
                (
                    intensities[:, :, 0],
                    intensities[:, :, 1:].sum(axis=2),
                    intensities.sum(axis=2),
                ),
                axis=2,
            )
        )

    def error(self, half_cell):
        if half_cell < 0:
            raise ValueError("A strength interval needs a nonnegative half-width")
        delta = np.sqrt(self.weights * 0.25) * (self.slope * half_cell + self.remainder)
        return np.stack(
            (
                delta[:, 0],
                np.linalg.norm(delta[:, 1:], axis=1),
                np.linalg.norm(delta, axis=1),
            ),
            axis=1,
        )


def prepare(states, energy, work, angles, scale=None):
    cfg, direct, data = reduce.load(states, 40, float(energy), work)
    ss = sectors(data, direct)
    top = max(float(s.eigen[-1]) for s in ss.values())
    if scale is None:
        if (states, energy) != (34, 100):
            raise ValueError("The scale belongs to the primary 100 eV target")
        scale = top
    blocks, _ = outgoing(ss, direct, 0, scale)
    low = reduce.low_columns(data, direct, cfg, blocks)
    return Detector(data, direct, low, ss, angles, scale), ss, direct, low, scale, top
