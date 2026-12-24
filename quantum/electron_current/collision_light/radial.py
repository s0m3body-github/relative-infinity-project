"""Lobatto finite elements for a hydrogen target and its collision partner in atomic units."""

from dataclasses import dataclass
from functools import cached_property
import numpy as np
from numpy.polynomial.legendre import Legendre
from scipy import linalg, sparse
from scipy.special import eval_genlaguerre
from quantum.electron_current.radiation.impact import HARTREE_EV


@dataclass
class Mesh:
    r: np.ndarray
    w: np.ndarray
    gradient: sparse.csr_matrix
    step: float
    order: int

    @cached_property
    def kinetic(self):
        scale = sparse.diags(1 / np.sqrt(self.w))
        return (scale @ self.gradient @ scale * 0.5).tocsr()

    def h(self, l):
        return self.kinetic + sparse.diags(l * (l + 1) / (2 * self.r**2) - 1 / self.r)


def mesh(radius, element_size, order):
    ne = round(radius / element_size)
    if ne < 1 or order < 3 or abs(ne * element_size - radius) > 1e-8:
        raise ValueError("Use whole finite elements and polynomial order at least 3")
    poly = Legendre.basis(order)
    x = np.r_[-1.0, poly.deriv().roots(), 1.0]
    y = poly(x)
    w = 2 / (order * (order + 1) * y * y)
    # Lagrange shape derivatives at quadrature nodes.
    diff = x[:, None] - x[None, :]
    np.fill_diagonal(diff, 1.0)
    D = (y[:, None] / y[None, :]) / diff
    np.fill_diagonal(D, 0.0)
    D[np.diag_indices(order + 1)] = -D.sum(1)
    one = 2 / element_size * (D.T * w) @ D
    r = np.zeros(ne * order + 1)
    weights = r.copy()
    rows = []
    cols = []
    vals = []
    for e in range(ne):
        indices = np.arange(order + 1) + e * order
        r[indices] = (e + (x + 1) * 0.5) * element_size
        weights[indices] += element_size * w / 2
        rows.extend(np.repeat(indices, order + 1))
        cols.extend(np.tile(indices, order + 1))
        vals.extend(one.ravel())
    matrix = sparse.coo_matrix((vals, (rows, cols)), shape=(len(r), len(r))).tocsr()
    return Mesh(r[1:], weights[1:], matrix[1:, 1:], element_size, order)


@dataclass
class Orbital:
    l: int
    index: int
    energy: float
    wave: np.ndarray
    hwave: np.ndarray


def target(grid, counts, radius, scale, *, bound_shell=2, bound_radius=None, scalar_response=False):
    """Seed a finite Laguerre space with isolated levels, then retain all eigenstates."""
    if (
        len(counts) < 2
        or counts[0] < 2
        or counts[1] < 1
        or radius > grid.r[-1]
        or scale <= 0
    ):
        raise ValueError("Require 1s, 2s and 2p and a positive radial scale")
    r = grid.r
    taper = np.clip((radius - r) / 4, 0, 1)
    taper = taper**3 * (10 - 15 * taper + 6 * taper * taper)
    if bound_shell not in (2, 3):
        raise ValueError("The collision target supports two or three seeded shells")
    bound_taper = taper
    if bound_radius is not None and bound_radius != radius:
        if not 4 < bound_radius <= grid.r[-1]:
            raise ValueError("The bound orbitals must fit inside the collision mesh")
        x = np.clip((bound_radius-r)/4, 0, 1)
        bound_taper = x**3 * (10 - 15*x + 6*x*x)
    result = []
    for l, size in enumerate(counts):
        if not size:
            continue
        seeds = (
            [np.exp(-r), (1 - r / 2) * np.exp(-r / 2)]
            if l == 0
            else [np.exp(-r / 2)] if l == 1 else []
        )
        if bound_shell == 3 and l < 3:
            seeds.append(np.exp(-r/3)*eval_genlaguerre(2-l,2*l+1,2*r/3))
        if len(seeds) > size:
            raise ValueError("Each requested shell needs a target function")
        bound_count = len(seeds)
        if scalar_response and l == 0:
            if size != bound_count + 2:
                raise ValueError("The scalar density and its static response need two further s orbitals")
            seeds.extend(((r**2-3)*np.exp(-r), (r**2+r**3/3-5.5)*np.exp(-r)))
        # For s at scale=1 the constant Laguerre envelope already occurs as 1s.
        start = 1 if l == 0 and scale == 1 else 0
        for n in range(start, start + size - len(seeds)):
            seeds.append(
                np.exp(-scale * r) * eval_genlaguerre(n, 2 * l + 2, 2 * scale * r)
            )
        seed_matrix = (
            np.column_stack(seeds) * (r ** (l + 1) * taper * np.sqrt(grid.w))[:, None]
        )
        if bound_taper is not taper and bound_count:
            seed_matrix[:, :bound_count] = np.column_stack(seeds[:bound_count]) * (
                r**(l+1) * bound_taper * np.sqrt(grid.w)
            )[:, None]
        basis, R = np.linalg.qr(seed_matrix, mode="reduced")
        if min(abs(np.diag(R))) < 1e-12:
            raise ValueError("Linearly dependent target functions")
        h = grid.h(l)
        k = basis.T @ (h @ basis)
        eigen, coeff = linalg.eigh(k)
        waves = basis @ coeff
        for i, E in enumerate(eigen):
            u = waves[:, i].copy()
            if u[0] < 0:
                u *= -1
            result.append(Orbital(l, i, float(E), u, h @ u))
    return result


class Coulomb:
    """Multipole Poisson Green matrices evaluated on the target support."""

    def __init__(self, grid, orbitals):
        self.grid = grid
        self.orbitals = orbitals
        self.ncut = max(np.flatnonzero(abs(o.wave) > 1e-14)[-1] + 1 for o in orbitals)
        # h acting on a compact target also reaches the adjacent finite element.
        self.ncut = min(len(grid.r), self.ncut + grid.order + 1)
        self.kernels = {}
        self.fields = {}

    def kernel(self, k):
        if k not in self.kernels:
            g = self.grid
            r = g.r
            w = g.w
            n = len(r)
            cut = self.ncut
            diag = w * k * (k + 1) / r**2
            diag[-1] += k / r[-1]
            A = (g.gradient + sparse.diags(diag)).tocsr()
            band = np.zeros((g.order + 1, n))
            for d in range(g.order + 1):
                band[d, : n - d] = A.diagonal(-d)
            rhs = np.zeros((n, cut))
            rhs[:cut] = np.eye(cut)
            inv = linalg.solveh_banded(band, rhs, lower=True, check_finite=False)
            self.kernels[k] = (2 * k + 1) * inv / (r[:, None] * r[:cut])
        return self.kernels[k]

    def field(self, a, b, k):
        key = (min(a, b), max(a, b), k)
        if key not in self.fields:
            self.fields[key] = (
                self.kernel(k)
                @ (self.orbitals[a].wave * self.orbitals[b].wave)[: self.ncut]
            )
        return self.fields[key]
