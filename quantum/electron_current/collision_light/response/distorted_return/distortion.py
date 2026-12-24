"""A finite radial scattering problem for the electron in its neutral exit channel."""

from math import sqrt
import numpy as np
from numpy.polynomial.legendre import Legendre
from scipy import linalg, sparse
from scipy.special import spherical_jn
from ... import generate, radial
from ..separated_pair import material as shell
from .radial_wave import outgoing_derivative


def interpolator(grid, points):
    """Map weighted reduced waves to the physical wave u(r)/r on interior points."""
    degree = grid.order
    nodes = np.r_[0.0, grid.r[:degree]] * (2 / grid.step) - 1
    bary = 1 / Legendre.basis(degree)(nodes)
    cell = np.minimum((points / grid.step).astype(int), len(grid.r) // degree - 1)
    delta = 2 * (points / grid.step - cell)[:, None] - 1 - nodes
    close = abs(delta) < 1e-13
    blend = bary / np.where(close, 1.0, delta)
    exact = np.any(close, axis=1)
    blend[exact] = close[exact]
    blend /= blend.sum(axis=1)[:, None]
    places = cell[:, None] * degree + np.arange(degree + 1) - 1
    valid = places >= 0
    values = blend / points[:, None] / np.sqrt(grid.w[np.maximum(places, 0)])
    rows = np.broadcast_to(np.arange(len(points))[:, None], places.shape)
    return sparse.csr_matrix(
        (values[valid], (rows[valid], places[valid])), shape=(len(points), len(grid.r))
    )


class Propagator:
    def __init__(self, grid):
        self.grid = grid
        j = grid.order
        n = len(grid.r)
        self.bands = np.zeros((2 * j + 1, n), complex)
        for offset in range(-j, j + 1):
            start = max(0, offset)
            diag = grid.kinetic.diagonal(offset)
            self.bands[j - offset, start : start + len(diag)] = diag

    def solve(self, k, j, potential):
        g = self.grid
        r = g.r
        free = sqrt(k) * r * spherical_jn(j, k * r) * np.sqrt(g.w)
        bands = self.bands.copy()
        bands[g.order] += j * (j + 1) / (2 * r * r) + potential - k * k / 2
        bands[g.order, -1] -= outgoing_derivative(j, k, r[-1]) / (2 * g.w[-1])
        scattered = linalg.solve_banded(
            (g.order, g.order),
            bands,
            -potential * free,
            overwrite_ab=True,
            check_finite=False,
        )
        total = free + scattered
        smatrix = 1 - 4j * ((free * potential) @ total)
        return scattered, smatrix


class Kernel(shell.Kernel):
    def __init__(self, states, energy, distance, orders, field, radial_mesh, phased):
        super().__init__(states, energy, distance, orders)
        self.phased = phased
        self.grid = radial.mesh(*radial_mesh)
        self.solver = Propagator(self.grid)
        self.project = [interpolator(self.grid, x) for x in (self.r, self.s)]
        self.field = field
        self.waves = {}
        self.phases = {}
        self.checks = dict(
            maximum_unitarity_error=0.0, maximum_imaginary_standing_wave=0.0
        )
        points = self.grid.r
        if field == "channel":
            inside = points <= generate.GRID.r[-1]
            interp = interpolator(generate.GRID, points[inside])
            target = []
            for o in states:
                u = np.zeros_like(points)
                u[inside] = (interp @ o.wave) * points[inside] * np.sqrt(self.grid.w[inside])
                u /= np.linalg.norm(u)
                target.append(radial.Orbital(o.l, o.index, o.energy, u, None))
            po = radial.Coulomb(self.grid, target)
            self.potentials = self.channel_potentials(po)
        elif field == "ground":
            self.potentials = [-(1 + 1 / points) * np.exp(-2 * points)] * len(states)
        elif field == "free":
            self.potentials = [np.zeros_like(points)] * len(states)
        else:
            raise ValueError(field)

    def channel_potentials(self, poisson):
        return [poisson.field(a, a, 0) - 1 / self.grid.r for a in range(len(self.atom))]

    def wave(self, a, j):
        key = (a, j)
        if key not in self.waves:
            k = self.k[a]
            scattered, smatrix = self.solver.solve(k, j, self.potentials[a])
            phase = np.exp(0.5j * np.angle(smatrix))
            values = []
            err = 0.0
            for x, operator in zip((self.r, self.s), self.project, strict=True):
                wave = (
                    sqrt(k) * spherical_jn(j, k * x) + operator @ scattered
                ) * phase.conjugate()
                err = max(err, float(np.max(abs(wave.imag))))
                values.append(wave.real)
            self.phases[key] = phase
            self.waves[key] = values
            self.checks["maximum_unitarity_error"] = max(
                self.checks["maximum_unitarity_error"], abs(abs(smatrix) - 1)
            )
            self.checks["maximum_imaginary_standing_wave"] = max(
                self.checks["maximum_imaginary_standing_wave"], err
            )
        return self.waves[key]

    def product(self, a, j, reverse):
        key = (a, j, reverse)
        if key not in self.products:
            self.products[key] = (
                self.orbitals[int(reverse)][a]
                * self.wave(a, j)[int(not reverse)]
                * np.sqrt(self.w)
            )
        return self.products[key]

    def matrices(self, J, labels):
        matrices = super().matrices(J, labels)
        if not self.phased:
            return matrices
        p = np.array([self.phases[key] for key in labels])
        return tuple(p[:, None] * v * p.conjugate()[None, :] for v in matrices)
