"""Finite shell of electron separation, with the two assignments of identical particles."""

from math import factorial, pi, sqrt
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss
from scipy.special import lpmv, spherical_jn
from ... import generate, readout
from ..pair_contact import model as contact
from ..spectral_target import reduce
from . import geometry

WORK = Path("build/hydrogen-separated-pair")
DATA = Path(__file__).parent / "data"
PRIOR = Path("build/hydrogen-pair-contact/collision")
PRIMARY = (8, 6)
FINE = (12, 10)


def source(n, energy):
    if energy == 16.5:
        return PRIOR
    if n == 36 and energy not in (19.6, 54.4):
        return WORK / "collision"
    return reduce.WORK


def shell_nodes(grid, distance, order, axis_order, limit=40.0):
    if distance < 0 or min(order, axis_order) < 1:
        raise ValueError(
            "Positive quadrature orders and a nonnegative separation are required"
        )
    if distance == 0:
        region = grid.r <= limit
        r = grid.r[region]
        return r, r, np.ones_like(r), 4 * pi * r * r * grid.w[region]
    radial, wr = leggauss(order)
    angular, wa = leggauss(axis_order)
    faces = np.arange(0, limit + grid.step, grid.step)
    first = []
    second = []
    weight = []
    # r is the smaller radius, s=r+d*v. The triangle inequality gives the lower endpoint.
    for v, wv in zip((angular + 1) / 2, wa / 2, strict=True):
        shift = distance * v
        low = (distance - shift) / 2
        cuts = np.unique(np.clip(np.r_[low, faces, faces - shift, limit], low, limit))
        centre = (cuts[1:] + cuts[:-1]) / 2
        half = np.diff(cuts) / 2
        r = (centre[:, None] + half[:, None] * radial).ravel()
        s = r + shift
        first.append(r)
        second.append(s)
        weight.append(4 * pi * r * s * wv * (half[:, None] * wr).ravel())
    r, s, w = map(np.concatenate, (first, second, weight))
    cosines = 1 - (distance**2 - (s - r) ** 2) / (2 * r * s)
    if np.max(abs(cosines)) > 1 + 1e-12:
        raise ArithmeticError("Two sampled points violate the triangle inequality")
    return r, s, np.clip(cosines, -1, 1), w


def interpolate(grid, states, r):
    degree = grid.order
    nodes = np.r_[0.0, grid.r[:degree]] * (2 / grid.step) - 1
    bary = 1 / Legendre.basis(degree)(nodes)
    cell = np.minimum((r / grid.step).astype(int), (len(grid.r) // degree) - 1)
    x = 2 * (r / grid.step - cell) - 1
    offset = x[:, None] - nodes
    close = abs(offset) < 1e-13
    blend = bary / np.where(close, 1.0, offset)
    exact = np.any(close, axis=1)
    blend[exact] = close[exact]
    blend /= blend.sum(axis=1)[:, None]
    places = cell[:, None] * degree + np.arange(degree + 1)
    return np.array(
        [
            np.sum(blend * np.r_[0.0, o.wave / np.sqrt(grid.w)][places], axis=1) / r
            for o in states
        ]
    )


class Kernel:
    def __init__(self, states, energy, distance, orders):
        grid = generate.GRID
        self.r, self.s, self.cosine, self.w = shell_nodes(grid, distance, *orders)
        self.atom = states
        self.orbitals = [interpolate(grid, states, x) for x in (self.r, self.s)]
        self.k = [
            sqrt(
                max(0, 2 * (states[0].energy + energy / readout.HARTREE_EV - o.energy))
            )
            for o in states
        ]
        self.harmonics = {}
        self.products = {}

    def harmonic(self, l, m):
        key = l, m
        if key not in self.harmonics:
            norm = sqrt((2 * l + 1) * factorial(l - m) / (4 * pi * factorial(l + m)))
            self.harmonics[key] = norm * lpmv(m, l, self.cosine)
        return self.harmonics[key]

    def product(self, a, j, reverse):
        key = a, j, reverse
        if key not in self.products:
            radius = self.r if reverse else self.s
            k = self.k[a]
            self.products[key] = (
                self.orbitals[int(reverse)][a]
                * sqrt(k)
                * spherical_jn(j, k * radius)
                * np.sqrt(self.w)
            )
        return self.products[key]

    def matrices(self, J, labels):
        # For a general orientation only the projectile along the body z axis has m=0.
        # The rotation-averaged exchanged norm equals the direct norm at exchanged radii.
        lmax = max(self.atom[a].l for a, j in labels)
        direct = np.zeros((len(labels), len(labels)))
        cross = np.zeros_like(direct)
        first = np.array([self.product(a, j, False) for a, j in labels])
        second = np.array([self.product(a, j, True) for a, j in labels])
        for m in range(min(lmax, J) + 1):
            factors = np.zeros((len(labels), len(self.r)))
            swapped = np.zeros_like(factors)
            for i, (a, j) in enumerate(labels):
                l = self.atom[a].l
                if m <= l:
                    factors[i] = geometry.body_coefficient(
                        l, j, J, m, False
                    ) * self.harmonic(l, m)
                if m <= j:
                    swapped[i] = geometry.body_coefficient(
                        l, j, J, m, True
                    ) * self.harmonic(j, m)
            f, b = factors * first, factors * second
            weight = (1 if m == 0 else 2) / (2 * J + 1)
            direct += weight * (f @ f.T + b @ b.T) * 0.5
            interference = f @ (swapped * second).T
            cross += weight * (interference + interference.T) * 0.5
        return direct + cross, direct - cross


def eigensystems(data, direct, distance, orders, n, *, cache_dir=WORK, kernel_factory=Kernel):
    energy = direct["energy"]
    file = (
        cache_dir / f"kernel-{n}-{energy:g}-d{distance:g}-r{orders[0]}-a{orders[1]}.npz"
    )
    opened = np.load(file, allow_pickle=False) if file.exists() else None
    kernel = (
        None
        if opened is not None
        else kernel_factory(generate.TARGET, energy, distance, orders)
    )
    computed = {}
    result = [{}, {}]
    try:
        for key, row in data["partials"][str(float(energy))].items():
            J = int(key)
            ground, *excited = row["open"]
            labels = [tuple(c[:2]) for c in excited]
            before = np.array([[complex(*z) for z in c[2:4]] for c in excited])
            matrices = () if opened is not None else kernel.matrices(J, labels)
            for spin in (0, 1):
                prefix = f"J{J}S{spin}"
                if opened is not None:
                    eigen, vectors = opened[prefix + "D"], opened[prefix + "V"]
                else:
                    eigen, vectors = np.linalg.eigh(matrices[spin])
                    if eigen[0] < -2e-12:
                        raise ArithmeticError(
                            f"Indefinite pair density at J={J}: {eigen[0]}"
                        )
                    eigen = np.maximum(0, eigen)
                    computed[prefix + "D"] = eigen
                    computed[prefix + "V"] = vectors
                result[spin][J] = contact.Sector(
                    labels,
                    vectors,
                    eigen,
                    before,
                    vectors.conj().T @ before[:, spin],
                    np.array([complex(*z) for z in ground[2:4]]),
                )
    finally:
        if opened is not None:
            opened.close()
    if computed:
        cache_dir.mkdir(parents=True, exist_ok=True)
        import os

        temporary = file.with_suffix(f".{os.getpid()}.npz")
        np.savez_compressed(temporary, **computed)
        temporary.replace(file)
    return result


def outgoing(ss, direct, strength, scale, *, spins=(0, 1)):
    blocks = {}
    defect = 0.0
    for J, sec in ss[0].items():
        updated = sec.incident.copy()
        for spin in spins:
            updated[:, spin] += ss[spin][J].change(strength, scale)
        norm = abs(sec.ground) ** 2 + np.sum(abs(updated) ** 2, axis=0)
        defect = max(defect, float(np.max(abs(norm - 1))))
        lookup = dict(zip(sec.labels, updated, strict=True))
        blocks[J] = [
            (a, j, lookup[a, j], first) for a, j, first in direct["born"][str(J)]
        ]
    return blocks, defect


class Detector:
    def __init__(self, data, direct, low, ss, angles, scale):
        self.spin = [contact.Detector(data, direct, low, s, angles, scale) for s in ss]
        self.weights = self.spin[0].weights

    def roots(self, strengths):
        increments = np.stack([d.change(strengths) for d in self.spin], axis=-1)
        amplitude = self.spin[0].base + increments
        counts = self.weights * (abs(amplitude) ** 2 @ np.array([0.25, 0.75]))
        return np.sqrt(
            np.stack(
                (counts[:, :, 0], counts[:, :, 1:].sum(axis=2), counts.sum(axis=2)),
                axis=2,
            )
        )

    def error(self, half_cell):
        deltas = [
            np.sqrt(w * self.weights) * (d.slope * half_cell + d.remainder)
            for d, w in zip(self.spin, (0.25, 0.75), strict=True)
        ]
        total = np.hypot(*deltas)
        return np.stack(
            (
                total[:, 0],
                np.linalg.norm(total[:, 1:], axis=1),
                np.linalg.norm(total, axis=1),
            ),
            axis=1,
        )


def prepare(n, energy, angles, distance, orders, scale):
    cfg, direct, data = reduce.load(n, 40, float(energy), source(n, energy))
    ss = eigensystems(data, direct, distance, orders, n)
    blocks, _ = outgoing(ss, direct, 0.0, scale)
    low = reduce.low_columns(data, direct, cfg, blocks)
    return Detector(data, direct, low, ss, angles, scale), ss, direct, low, data, cfg
